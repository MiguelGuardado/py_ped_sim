import networkx as nx
import subprocess
import argparse
import os
import sys
import glob
import numpy as np
import pandas as pd
import time
from concurrent.futures import ThreadPoolExecutor
from run_single_family_broadening import (find_founders, load_family, write_family,
                                          join_families, NoSubstituteError)

"""
run_full_family_broadening.py takes in a main family or simulates a main family.
It then iterates through each non-root founder and simulates a family with a
similar number of generations, attaching it onto that founder.

If a main family is supplied (-mf), the root-founder generation must be omitted
from the -y flag.

Parallelism: the satellite families are independent, so they are simulated
concurrently; the joins that follow stay sequential because each one builds on the
joint family produced by the previous join. Joins run in memory (join_families from
run_single_family_broadening.py), so the growing pedigree is never re-read from disk;
the -o files are written once per round as a checkpoint and again at the end. Concurrency is chosen automatically
(no flag): it uses the CPUs actually available to this process (affinity-aware,
so it respects an HPC scheduler's allocation). Override with the PED_SIM_JOBS or
SLURM_CPUS_PER_TASK environment variable if you want to cap or force it (set to 1
for fully serial behavior).

Outputs:
  -o / --output_prefix            : the FINAL, fully broadened pedigree
                                    ({prefix}.nx + {prefix}_profiles.txt)
  -mo / --main_family_output_prefix : the simulated main family, written ONLY when
                                    no main family was supplied via -mf
  -k / --keep_families True|False : keep the satellite families that were attached,
                                    as {prefix}_satellite_founder<ID>.nx (+ _profiles.txt).
                                    Defaults to False, i.e. satellites are deleted.

ex: python run_ped_sim.py -t run_full_family_broadening -c ipumps_sibship_dist.txt -y 1850 1860 1870
    python run_full_family_broadening.py -c ipumps_sibship_dist.txt -y 1850 1860 1870
"""

# retry ceiling shared by every "simulate a family until it joins" loop
MAX_JOIN_TRIES = 10

# Pass 1 gives every main-family founder two parents, but a satellite only carries
# ONE full ancestral line: at every generation above the substitute, the person who
# married into the satellite has no parents. So after pass 1 a founder has 2
# parents but only 2 of 4 grandparents with parents, 4 of 8 great-grandparents, ...
#
# Completion rounds fix this: each round attaches a satellite to every parentless,
# real-Gen ANCESTOR of the main family (a person with main-family descendants), and
# repeats until none are left. Every join moves at least one generation older and the
# years run out at the NA root generation, so this always terminates. Cost scales with
# the number of founders and their depth below the root generation, roughly
# 2^(k-1) joins for a founder k generations below it.
#
# Only ancestors are extended. People who married into a satellite's side branches
# (an aunt's spouse, a cousin's spouse) stay parentless by design: extending them too
# never converges (measured 44 -> 696 -> 7,606 individuals with 1,512 still outstanding).
# Set False to keep only the single broadening pass.
COMPLETE_ANCESTRY = True

SCRIPT_DIR = 'scripts'
SIM_PED = os.path.join(SCRIPT_DIR, 'sim_pedigree.py')
SIM_PED_V2 = os.path.join(SCRIPT_DIR, 'sim_pedigree_v2.py')

# record start time
start = time.time()


def str2bool(value):
    '''
    Parse a True/False command-line value.

    argparse's `type=bool` cannot be used for this: it just calls bool() on the
    string, and every non-empty string is truthy -- so `-k False` would come back
    as True. This converter compares the text instead. 'None' maps to False so the
    flag survives being forwarded as an f-string from run_ped_sim.py.
    '''
    if isinstance(value, bool):
        return value
    v = str(value).strip().lower()
    if v in ('true', 't', 'yes', 'y', '1'):
        return True
    if v in ('false', 'f', 'no', 'n', '0', 'none', ''):
        return False
    raise argparse.ArgumentTypeError(f"expected True or False, got '{value}'")


def load_args():
    parser = argparse.ArgumentParser()
    parser.add_argument('-y', '--years_to_sample', nargs='+', type=int)
    parser.add_argument('-c', '--census_filepath', type=str)
    parser.add_argument('-o', '--output_prefix', type=str, default='joint_family_output')
    parser.add_argument('-mo', '--main_family_output_prefix', type=str, default='main_family')
    parser.add_argument('-mf', '--main_family')
    parser.add_argument('-k', '--keep_families', type=str2bool, nargs='?',
                        const=True, default=False,
                        help='True/False: keep the simulated satellite families that were '
                             'attached to the main family (default False, i.e. delete them '
                             'after joining). Bare -k also means True.')
    parser.add_argument('-s', '--seed', type=int, default=None,
                        help='Random seed. With a seed, every satellite simulation and every '
                             'substitute choice gets its own seed derived from it, so the '
                             'whole broadening is reproducible run to run (default: random).')
    return parser.parse_args()


def run(args, **kwargs):
    '''
    Run a subprocess from an argument LIST with the current interpreter and no
    shell. Argument lists avoid shell quoting/globbing pitfalls and sys.executable
    (built into the command builders) ensures the child uses the same Python --
    both required for the code to behave the same on Linux, HPC, and Windows.
    '''
    return subprocess.run(args, **kwargs)


def sim_ped_cmd(years_args, census, out_prefix, seed=None):
    seed_args = [] if seed is None else ['-s', str(seed)]
    return [sys.executable, SIM_PED, *years_args, '-c', census, '-o', out_prefix, *seed_args]


def sim_ped_v2_cmd(years_args, census, out_prefix, seed=None):
    seed_args = [] if seed is None else ['-s', str(seed)]
    return [sys.executable, SIM_PED_V2, *years_args, '-c', census, '-o', out_prefix,
            *seed_args]


def derive_seed(seed, *keys):
    '''
    Derive an independent child seed from the user's --seed and integer keys (e.g. the
    satellite index and the attempt number). Each simulation gets its own seed that
    depends only on these keys -- not on thread scheduling -- so parallel runs are
    reproducible. Returns None when no seed was given (fully random behavior).
    '''
    if seed is None:
        return None
    return int(np.random.SeedSequence([seed, *keys]).generate_state(1)[0] % (2**31 - 1))


def substitute_rng(seed, fam_index, attempt):
    '''Random generator for choosing the substitute in one join attempt.'''
    if seed is None:
        return np.random.default_rng()
    return np.random.default_rng([seed, fam_index, attempt, 1])


def pick_n_jobs(n_tasks):
    '''
    Choose how many satellite simulations to run at once, with no user flag:

      1. an explicit PED_SIM_JOBS / SLURM_CPUS_PER_TASK env var, if set;
      2. otherwise the CPUs actually available to this process
         (os.sched_getaffinity respects an HPC scheduler's cgroup/cpuset
         allocation, so we don't oversubscribe a shared node);
      3. otherwise os.cpu_count() where affinity isn't available (macOS/Windows).

    Never exceeds the number of tasks, and is always at least 1.
    '''
    n = 0
    for var in ('PED_SIM_JOBS', 'SLURM_CPUS_PER_TASK'):
        val = os.environ.get(var)
        if val:
            try:
                n = int(val)
                break
            except ValueError:
                pass
    if n <= 0:
        try:
            n = len(os.sched_getaffinity(0))   # Linux / HPC: cores allocated to us
        except AttributeError:
            n = os.cpu_count() or 1            # macOS / Windows
    return max(1, min(n, n_tasks))


def fam_check_gen(profiles_path):
    '''
    Read a family profile file and return its number of generations
    (unique Gen values minus the root generation).
    '''
    df = pd.read_csv(profiles_path, sep='\t')
    return len(df['Gen'].unique()) - 1


def validate_years_in_census(census_path, years):
    '''
    sim_pedigree.py silently exits (writing no .nx) if any requested year is not
    in the census file. Catch that here so the run fails with a clear message
    instead of looping on satellite families that never get created.
    '''
    census_years = set(pd.read_csv(census_path, sep='\t')['Year'].astype(int))
    missing = [y for y in years if y not in census_years]
    if missing:
        sys.exit(
            f'ERROR: requested year(s) {missing} are not in the census file '
            f'{census_path}.\nAvailable years: {sorted(census_years)}'
        )


def validate_generations(profiles_path, years):
    '''
    run_single_family_broadening matches a founder to a satellite member by exact
    Gen value, and Gen IS the sample year (e.g. 1850), not a 0/1/2 index. Validate
    against EVERY generation present in the main family (all Gen values in its
    profiles, excluding the NA root generation) -- not just the generations that
    founders happen to occupy -- so a family generation like 1910 with no founders
    isn't silently dropped. Any family generation missing from -y is a fatal
    mismatch, so fail fast and say which.
    '''
    def _norm(v):
        # the NA root generation makes pandas read Gen as float (1850.0); normalize
        # every value to a plain integer-year string so comparisons are exact
        s = str(v).strip()
        if s in ('NA', 'nan', ''):
            return None
        try:
            return str(int(float(s)))
        except ValueError:
            return s

    prof = pd.read_csv(profiles_path, sep='\t')
    fam_gens = {g for g in (_norm(v) for v in prof['Gen']) if g is not None}
    year_set = {str(int(y)) for y in years}
    missing = sorted(fam_gens - year_set)
    if missing:
        sys.exit(
            f'ERROR: the main family has generation(s) {missing} not present in -y '
            f'{sorted(year_set)}.\nSet -y to every generation in the family '
            '(the Gen column of its _profiles.txt, excluding the NA root generation).'
        )


def simulate_main_family(years_args, census, out_prefix, n_years, seed=None):
    '''
    Simulate a main family until it has at least as many generations as the user
    requested, then return its networkx graph. Writes {out_prefix}.nx and
    {out_prefix}_profiles.txt (this is the -mo output).
    '''
    num_gen, attempt = 0, 0
    while num_gen < n_years:
        attempt += 1
        # keys well above any satellite index keep main-family seeds distinct
        run(sim_ped_v2_cmd(years_args, census, out_prefix,
                           derive_seed(seed, 10**9, attempt)))
        graph = nx.read_edgelist(f'{out_prefix}.nx', create_using=nx.DiGraph())
        num_gen = fam_check_gen(f'{out_prefix}_profiles.txt')
        print('main family created')
    return graph


def simulate_satellite(years_args, census, scratch_fam, seed=None):
    '''
    Simulate one satellite family into {scratch_fam}.nx / _profiles.txt and return it
    as a DiGraph with Sex/Gen attributes, or None if the simulation wrote nothing.
    '''
    run(sim_ped_cmd(years_args, census, scratch_fam, seed), capture_output=True)
    if not os.path.exists(f'{scratch_fam}.nx'):
        return None
    return load_family(f'{scratch_fam}.nx', f'{scratch_fam}_profiles.txt')


def presimulate(years_args, census, scratch_prefix, first_index, n, seed=None):
    '''Simulate n independent satellites in parallel; returns them in index order.'''
    with ThreadPoolExecutor(max_workers=pick_n_jobs(n)) as pool:
        # list() forces evaluation so any worker exception propagates here
        return list(pool.map(
            lambda k: simulate_satellite(years_args, census,
                                         f'{scratch_prefix}_fam{first_index + k}',
                                         derive_seed(seed, first_index + k, 1)),
            range(n)))


def _has_real_gen(G, node):
    '''True if node has a real generation (not NA, i.e. not a satellite root founder).'''
    return not pd.isna(G.nodes[node].get('Gen', float('nan')))


def frontier_ancestors(G, main_nodes):
    '''
    Return every parentless individual with a real generation who is an ANCESTOR of
    the original main family (or a main-family founder itself). These are the people
    whose missing parents leave a main-family member with fewer than 2^k ancestors
    k generations up.

    Restricting to ancestors is what keeps this bounded: people who married into a
    satellite's side branches are parentless too, but they have no main-family
    descendants and are deliberately left alone.

    Individuals whose generation is NA (a satellite's root founders) are skipped:
    they sit at the top of the pedigree, with no earlier generation to sample from.
    '''
    present = [n for n in main_nodes if n in G]
    ancestors = set(present)
    for n in present:
        ancestors |= nx.ancestors(G, n)
    return sorted((n for n in ancestors if G.in_degree(n) == 0 and _has_real_gen(G, n)),
                  key=int)


def check_ancestry_complete(G, main_nodes):
    '''
    Report whether every main-family member has complete ancestry: every ancestor
    with a real generation has exactly 2 parents, all the way up to the NA root
    generation. Also reports single-parent individuals and disconnected pieces,
    neither of which should exist. Prints a summary; returns True if complete.
    '''
    incomplete = []
    for n in main_nodes:
        if n not in G:
            continue
        level = {n}
        while level:
            real = [c for c in level if _has_real_gen(G, c)]
            if any(G.in_degree(c) != 2 for c in real):
                incomplete.append(n)
                break
            level = {p for c in real for p in G.predecessors(c)}
    single_parent = sum(1 for n in G if G.in_degree(n) == 1)
    pieces = nx.number_weakly_connected_components(G)
    print(f'Ancestry check: {G.number_of_nodes()} individuals, {pieces} connected '
          f'piece(s), {single_parent} with a single parent, '
          f'{len(incomplete)} main-family member(s) with incomplete ancestry')
    if incomplete:
        print(f'  incomplete: {sorted(incomplete, key=int)}')
    return not incomplete and single_parent == 0 and pieces == 1


def attach_satellite(G, satellite, years_args, census, scratch_prefix, fam_index,
                     out_prefix, founder, keep_families=False, seed=None):
    '''
    Attach a satellite family onto `founder` of the in-memory pedigree G (modified in
    place). The first attempt uses `satellite`, pre-simulated in parallel; whenever it
    has no descendant in the founder's generation a fresh one is simulated, up to
    MAX_JOIN_TRIES. Scratch files are removed (or kept with -k) on success.
    '''
    scratch_fam = f'{scratch_prefix}_fam{fam_index}'
    n_before = G.number_of_nodes()
    last_err = 'satellite simulation produced no family'
    for attempt in range(1, MAX_JOIN_TRIES + 1):
        if satellite is None or attempt > 1:
            satellite = simulate_satellite(years_args, census, scratch_fam,
                                           derive_seed(seed, fam_index, attempt))
        if satellite is not None:
            try:
                _, sub = join_families(G, satellite, founder,
                                       rng=substitute_rng(seed, fam_index, attempt))
            except NoSubstituteError as err:
                last_err = str(err)
            else:
                print(f'connection successful for fam{fam_index} at founder {founder} '
                      f'(substitute {sub}, +{G.number_of_nodes() - n_before} individuals)')
                if keep_families:
                    for path in retain_satellite(scratch_fam, out_prefix, founder):
                        print(f'  kept satellite family: {path}')
                else:
                    _safe_remove(f'{scratch_fam}.nx', f'{scratch_fam}_profiles.txt')
                return
        print(f'creating new fam (attempt {attempt}) for founder {founder}')
    sys.exit(
        f'ERROR: could not attach a family to founder {founder} after '
        f'{MAX_JOIN_TRIES} tries.\nLast error: {last_err}'
    )


def broaden_family(main_family, founders, years_args, census, scratch_prefix,
                   out_prefix, seed=None, keep_families=False,
                   complete_ancestry=COMPLETE_ANCESTRY, max_rounds=None):
    '''
    Broaden main_family in memory and return (G, n_attached).

      pass 1           : attach one satellite at every main-family founder
      completion rounds: (if complete_ancestry) attach a satellite at every parentless,
                         real-Gen ancestor of the main family, round after round, until
                         every main-family member has complete ancestry to the NA roots

    main_family is not modified; G starts as a copy of it. {out_prefix}.nx and
    {out_prefix}_profiles.txt are written after pass 1 and after every round as a
    checkpoint. Importable, so a notebook can run pass 1 alone (complete_ancestry=False).
    '''
    main_nodes = list(main_family.nodes())

    # ---- parallel phase: satellite families are independent, so simulate them at once
    n_founders = len(founders)
    print(f'Pre-simulating {n_founders} satellite families with '
          f'{pick_n_jobs(n_founders)} parallel worker(s)')
    satellites = presimulate(years_args, census, scratch_prefix, 0, n_founders, seed)

    # ---- sequential phase: joins are ordered (each builds on the previous joint
    # family), but they all happen in memory on one growing graph
    G = main_family.copy()
    for fam_index, (founder, sat) in enumerate(zip(founders, satellites)):
        attach_satellite(G, sat, years_args, census, scratch_prefix, fam_index,
                         out_prefix=out_prefix, founder=founder,
                         keep_families=keep_families, seed=seed)
    del satellites
    write_family(G, out_prefix)            # checkpoint: pass 1 done
    n_attached = n_founders

    # ---- completion rounds: extend every parentless ancestor of the main family
    # until all main-family members have complete ancestry back to the NA roots
    if complete_ancestry:
        # each round reaches at least one generation older; the cap is only a guard
        if max_rounds is None:
            max_rounds = len(years_args) + 1
        for rnd in range(1, max_rounds + 1):
            frontier = frontier_ancestors(G, main_nodes)
            if not frontier:
                break
            print(f'Completion round {rnd}: extending {len(frontier)} parentless '
                  f'ancestor(s) of the main family')
            satellites = presimulate(years_args, census, scratch_prefix,
                                     n_attached, len(frontier), seed)
            for k, (anc, sat) in enumerate(zip(frontier, satellites)):
                attach_satellite(G, sat, years_args, census, scratch_prefix,
                                 n_attached + k, out_prefix=out_prefix, founder=anc,
                                 keep_families=keep_families, seed=seed)
            del satellites
            n_attached += len(frontier)        # keep scratch names unique across rounds
            write_family(G, out_prefix)        # checkpoint after every round
        else:
            if frontier_ancestors(G, main_nodes):
                print(f'WARNING: ancestry still incomplete after {max_rounds} rounds')
    return G, n_attached


def _safe_remove(*paths):
    for p in paths:
        if os.path.exists(p):
            os.remove(p)


def retain_satellite(scratch_fam, out_prefix, founder):
    '''
    Promote a satellite family that was successfully joined out of the scratch
    namespace and into a stable, user-facing name (the -k / --keep_families path).

    Naming is by FOUNDER rather than by loop index: each founder is extended by
    exactly one satellite, in either pass, so the founder ID both is unique and
    records where the family was attached. Renaming also moves the files out of
    the {prefix}_scratch_fam* pattern, so the end-of-run cleanup leaves them alone.

    Only satellites that actually joined are kept -- families discarded during a
    retry were overwritten in place and never attached to anything.
    '''
    kept = []
    for suffix in ('.nx', '_profiles.txt'):
        src = f'{scratch_fam}{suffix}'
        if os.path.exists(src):
            dst = f'{out_prefix}_satellite_founder{founder}{suffix}'
            os.replace(src, dst)   # atomic, and works the same on Windows
            kept.append(dst)
    return kept


def cleanup(scratch_prefix, out_prefix=None, keep_families=False):
    '''
    Remove every scratch artifact; the -o and -mo outputs are left untouched.

    When keep_families is False we ALSO clear any {out_prefix}_satellite_founder*
    files. Those are only produced by a previous -k True run: retain_satellite()
    renames them out of the scratch namespace, so the scratch glob below can never
    match them and they would otherwise survive every later run with the same -o
    prefix. Without this, `-k False` appears not to delete the satellite families,
    when in fact it deleted its own and the user was looking at stale ones.
    '''
    leftovers = glob.glob(f'{scratch_prefix}_fam*') + ['relabled_fam.nx']
    _safe_remove(*leftovers)

    if not keep_families and out_prefix:
        stale = (glob.glob(f'{out_prefix}_satellite_founder*.nx')
                 + glob.glob(f'{out_prefix}_satellite_founder*_profiles.txt'))
        if stale:
            print(f'Removed {len(stale)} satellite file(s) left over from an '
                  f'earlier --keep_families run')
            _safe_remove(*stale)


if __name__ == '__main__':
    user_args = load_args()

    if user_args.output_prefix in (None, 'None'):
        user_args.output_prefix = 'joint_family_output'

    u_years = user_args.years_to_sample
    u_census = user_args.census_filepath
    u_main_family = user_args.main_family
    u_output = user_args.output_prefix
    u_mo = user_args.main_family_output_prefix
    u_keep = user_args.keep_families
    u_seed = user_args.seed

    # intermediates live under their own prefix so -o only ever names the final result
    scratch_prefix = f'{u_output}_scratch'

    # -y as a list of tokens, spliced into each subprocess argument list
    years_args = ['-y'] + [str(y) for y in u_years]

    # every satellite family is simulated from these years; bail early if any are invalid
    validate_years_in_census(u_census, u_years)

    supplied_main_family = u_main_family not in (None, 'None')

    if supplied_main_family:
        # normalize once: strip .nx so {prefix}.nx / {prefix}_profiles.txt are always correct
        main_family_filepath = u_main_family.replace('.nx', '')
        main_family = load_family(f'{main_family_filepath}.nx',
                                  f'{main_family_filepath}_profiles.txt')

        # generation-based check (matches the check used on the simulated path)
        if fam_check_gen(f'{main_family_filepath}_profiles.txt') < len(u_years):
            sys.exit('Number of generations in submitted family (-mf) does not match '
                     'number of generations requested (-y)')

        if user_args.main_family_output_prefix != 'main_family':
            print('note: -mo is ignored when a main family is supplied via -mf')
    else:
        main_family_filepath = u_mo
        simulate_main_family(years_args, u_census, u_mo, len(u_years), seed=u_seed)
        main_family = load_family(f'{u_mo}.nx', f'{u_mo}_profiles.txt')

    # every individual of the original main family; completion rounds extend their ancestors
    main_nodes = list(main_family.nodes())

    # non-root founders to broaden upon (assumes the first two founders are the roots)
    founders = find_founders(main_family)
    roots, founders = founders[:2], founders[2:]
    assert len(roots) == 2, 'expected exactly two root founders at the head of find_founders()'
    print('Founders to extend breadth upon: ', founders)

    # every generation in the family (all years, not just founders') must be requested
    validate_generations(f'{main_family_filepath}_profiles.txt', u_years)

    if u_seed is not None:
        print(f'Seed: {u_seed}')
    try:
        G, n_attached = broaden_family(main_family, founders, years_args, u_census,
                                       scratch_prefix, u_output, seed=u_seed,
                                       keep_families=u_keep)
        print(f'Satellites attached in total: {n_attached}')
        check_ancestry_complete(G, main_nodes)
        write_family(G, u_output)
    finally:
        cleanup(scratch_prefix, out_prefix=u_output, keep_families=u_keep)

    print(f'\nDone in {time.time() - start:.1f}s')
    print(f'Final pedigree : {u_output}.nx, {u_output}_profiles.txt')
    if not supplied_main_family:
        print(f'Main family    : {u_mo}.nx, {u_mo}_profiles.txt')
    if u_keep:
        kept = sorted(glob.glob(f'{u_output}_satellite_founder*.nx'))
        print(f'Satellites     : {len(kept)} kept as '
              f'{u_output}_satellite_founder<ID>.nx (+ _profiles.txt)')