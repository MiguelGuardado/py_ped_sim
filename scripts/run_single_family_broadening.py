import networkx as nx
import numpy as np
import argparse
import pandas as pd
import math
import sys
from networkx.relabel import convert_node_labels_to_integers
from networkx.algorithms.operators.binary import disjoint_union
from networkx.algorithms.traversal.depth_first_search import dfs_predecessors

'''
run_single_familly_broadening connects two families together at a single non-root founder
The founder can be specified. otherwise the founder is chosen at random

'''

# python run_single_family_broadening.py -n1 sym_family.nx -n2 sym_family.nx -pr1 sym_family_profiles.txt -pr2 sym_family_profiles.txt -o sym_joint
#example python run_single_family_broadening.py -n1 testfam_half.nx -n2 testfam_half.nx -pr1 test_fam_profilev2.txt -pr2 test_fam_profilev2.txt -s 3
# python run_single_family_broadening.py -n1 main_sim.nx -n2 fam0.nx -pr1 main_sim_profiles.txt -pr2 fam0_profiles.txt -o sym_joint -cf 9

def load_args():
    parser = argparse.ArgumentParser()
    parser.add_argument('-n1', '--family1', type=str)
    parser.add_argument('-n2', '--family2', type=str)
    parser.add_argument('-pr1', '--profiles1', type=str)
    parser.add_argument('-pr2', '--profiles2', type=str)
    parser.add_argument('-o', '--output_prefix', type=str)
    parser.add_argument('-cf', '--chosen_founder', type = str, default = 'empty')
    parser.add_argument('-cs', '--chosen_sub', type = str, default = 'empty')
    return parser.parse_args()
    
    
def replace_nodes(family1, family2,  node1, node2):
  '''
  Connect two pedigrees that already sit on the same graph (family1 = the composed
  graph, family2 = the relabeled satellite) by having node1 (the main-family founder)
  take the place of node2 (the satellite substitute).

    keep : node2's parents, who become node1's parents, plus every other satellite
           relative connected through them (node2's siblings, aunts/uncles, cousins...)
    drop : node2, ALL of node2's satellite descendants (not just its children), and
           every parent of those descendants (node2's spouse(s) and the descendants'
           spouses). node1 already has its own spouse and children in the main family.

  Removing only node2's children used to leave its grandchildren behind with a single
  parent, as fragments disconnected from the main family. As a final guard, anything
  no longer connected to node1 is removed, so the result is always one pedigree.
  '''
  n2_pred = list(family2.predecessors(node2))
  desc = nx.descendants(family2, node2)
  remove = {node2} | desc | {p for c in desc for p in family2.predecessors(c)}

  replacement = [(p, node1) for p in n2_pred]
  family1.add_edges_from(replacement)
  family1.remove_nodes_from(remove)

  # drop every piece that is not connected to the main family (node1's component)
  keep = nx.node_connected_component(family1.to_undirected(as_view=True), node1)
  stray = [n for n in family1.nodes() if n not in keep]
  family1.remove_nodes_from(stray)

  print('Connections: ', replacement)
  print(f'removed nodes: {len(remove)} from the substitute line, '
        f'{len(stray)} disconnected')

def find_founders(fam_pedigree):
    '''
    This function takes fam_pedigree as a networkx (.nx) file and returns a list of all individuals who
    are founders in the pedigree.
    '''
    founders = []
    for indiv in fam_pedigree.nodes():
        indiv_parents = list(fam_pedigree.predecessors(indiv))

        if len(indiv_parents) == 0:
            founders.append(indiv)

    return founders

def find_descendants(fam_pedigree):
    '''
    this fucntion takes fam_pedigree as a networkx (.nx) file and returns a list of all indivuals who 
    has at least 1 parent / not a founder.
    '''
    descendants = []
    for indiv in fam_pedigree.nodes():
        indiv_parents = list(fam_pedigree.predecessors(indiv))

        if len(indiv_parents) > 0:
            descendants.append(indiv)

    return descendants

def relabel_family(fam1, fam2):
    '''
    This fuction takes fam1 as a networkx (.nx) file, finda the indvidual with the highest id number
    and relables fam2 (.nx) ids by adding the highest id from fam1 to each individual in fam2
    '''
    mapping = {}
    last_indiv = np.max(list(map(int, fam1.nodes())))
    for node in fam2.nodes():
        mapping[node]= str(int(node) + (last_indiv))
    fam2_new = nx.relabel_nodes(fam2, mapping)
    
    return(fam2_new)

def set_attributes(family, attributes):
    '''
    This fucntion takes family as a networkx (.nx) file and attributes as a text file and assigns
    the attributes to the nodes bassed off of the attributes given to each individual
    '''
    sex_dict = dict(zip(attributes['ID'].astype(str).to_numpy(), attributes['Sex'].to_numpy()))
    gen_dict = dict(zip(attributes['ID'].astype(str).to_numpy(), attributes['Gen'].to_numpy()))
    nx.set_node_attributes(family, values=sex_dict, name="Sex")
    nx.set_node_attributes(family, values=gen_dict, name="Gen")


class NoSubstituteError(ValueError):
    '''The satellite has no descendant in the founder's generation to substitute.'''


def load_family(nx_path, profiles_path):
    '''Read a pedigree (.nx) and its profiles into a DiGraph with Sex/Gen node attributes.'''
    family = nx.read_edgelist(nx_path, create_using=nx.DiGraph())
    set_attributes(family, pd.read_csv(profiles_path, sep='\t'))
    return family


def write_family(family, output_prefix):
    '''Write {output_prefix}.nx and {output_prefix}_profiles.txt (ID, Sex, Gen).'''
    nx.write_edgelist(family, f'{output_prefix}.nx')
    rows = [(n, d.get('Sex'), d.get('Gen')) for n, d in family.nodes(data=True)]
    pd.DataFrame(rows, columns=['ID', 'Sex', 'Gen']).to_csv(
        f'{output_prefix}_profiles.txt', sep='\t', index=False)


def join_families(main_family, sub_family, chosen_founder, chosen_sub=None, rng=np.random):
    '''
    Attach sub_family (a satellite) onto chosen_founder of main_family, in memory.

    Both graphs must carry 'Sex' and 'Gen' node attributes (see load_family). The
    satellite is relabeled above main_family's highest ID, a substitute is chosen
    among its descendants in the founder's generation (at random unless chosen_sub
    is given), and replace_nodes makes the founder take the substitute's place.

    main_family is modified IN PLACE and also returned; sub_family is not modified.
    Returns (main_family, substitute_id). Raises NoSubstituteError when the satellite
    has no descendant in the founder's generation -- simulate a new satellite and retry.
    '''
    founder_gen = int(main_family.nodes[chosen_founder]['Gen'])
    new_sub_family = relabel_family(main_family, sub_family)
    descendants = find_descendants(new_sub_family)
    candidates = [n for n in descendants
                  if int(new_sub_family.nodes[n]['Gen']) == founder_gen]
    if chosen_sub is None:
        if not candidates:
            raise NoSubstituteError(
                f'satellite has no descendant in generation {founder_gen} '
                f'to substitute for founder {chosen_founder}')
        chosen_sub = str(rng.choice(candidates))
    elif chosen_sub not in descendants:
        # an explicit -cs (relabeled ID) only has to be a descendant, as before
        raise NoSubstituteError(
            f'individual {chosen_sub} is not a suitable substitute; options: {descendants}')

    main_family.add_nodes_from(new_sub_family.nodes(data=True))
    main_family.add_edges_from(new_sub_family.edges())
    replace_nodes(main_family, new_sub_family, chosen_founder, chosen_sub)
    return main_family, chosen_sub


if __name__== '__main__':
    user_args = load_args()

    # load both pedigrees with their Sex/Gen attributes
    main_family = load_family(user_args.family1, user_args.profiles1)
    sub_family = load_family(user_args.family2, user_args.profiles2)
    u_output = user_args.output_prefix

    chosen_founder = user_args.chosen_founder
    chosen_sub = None if user_args.chosen_sub == 'empty' else user_args.chosen_sub
    print('Chosen founder: ', chosen_founder,
          int(main_family.nodes[chosen_founder]['Gen']))

    # the join itself lives in join_families() so run_full_family_broadening.py can
    # call it in memory; this command-line path reads, joins once and writes
    try:
        new_fam, chosen_sub = join_families(main_family, sub_family, chosen_founder,
                                            chosen_sub=chosen_sub)
    except NoSubstituteError as err:
        # exit code 1 = "simulate a new satellite and retry", as before
        print(err)
        sys.exit(1)
    print('Substituted indiv: ', chosen_sub)

    write_family(new_fam, u_output)
