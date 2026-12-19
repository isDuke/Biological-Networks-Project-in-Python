#----------------------------------------------------------------------------#
#                              Gestion de projet :                           #
#             Group n°5 : Protein-Protein Interaction Network        #
#                                                                            #
# Coordinator : Emmanuelle Becker                                              #
# https://github.com/isDuke/Biological-Networks-Project-in-Python.git        #
#----------------------------------------------------------------------------#

## CHAPTER N°1 : INTERPRETING A PROTEIN-PROTEIN INTERACTION NETWORK

#----------------------------------------------------------------------------#
import os
import numpy as np

WORKING_DIR = os.path.abspath(".")

DATA_PATH = os.path.join(WORKING_DIR, "data/")
SCRIPT_PATH = os.path.join(WORKING_DIR, "scripts/")
TEST_PATH = os.path.join(WORKING_DIR, "tests/")

TEST_FILE = os.path.join(DATA_PATH, "toy_example.txt")
HUMAN_HIGH_QUALITY = os.path.join(DATA_PATH, "Human_HighQuality.txt")
#----------------------------------------------------------------------------#

# 1.2 - Data structure for storing the graph

#----------------------------------------------------------------------------#
## Dictionnary (1.2.1)

def read_interaction_file_dict(file_str: str) -> dict:
    """
    A function that reads a protein-protein interaction graph from a tabular 
    file and stores it in a dictionary.

    Argument:
    file_str (str) : a tabulated file

    Output: 
    A dictionary where the key is one protein and the value is another protein.
    """

    with open(file_str, "r", encoding="utf-8") as file_obj:
        count_int = int(next(file_obj)) # Skip the first line, which corresponds to the number of interactions
        interactions_dict = {}

        for line_str in file_obj:
            prot_a_str, prot_b_str = line_str.split()
            interactions_dict.setdefault(prot_b_str, []).append(prot_a_str)
            interactions_dict.setdefault(prot_a_str, []).append(prot_b_str)

    print(f"Number of interactions: {count_int} \nDictionary obtained: {interactions_dict}")
    return interactions_dict

#----------------------------------------------------------------------------#
## List (1.2.2)

def read_interaction_file_list(file_str: str) -> list:
    """
    Function that reads a protein-protein interaction graph from a tabular file 
    and stores it in a list.

    Argument:
    file_str (str): the tabular file

    Output:
    A list of tuples (protein_a, protein_b), one per interaction, in the order of the 
    file.
    """

    with open(file_str, "r", encoding="utf-8") as file_obj:
        count_int = int(file_obj.readline())
        interactions_list = [tuple(line_str.split()) for line_str in file_obj if line_str.strip()]

    print(f"Number of interactions: {count_int} \nList of tuples obtained: {interactions_list}")
    return interactions_list

#----------------------------------------------------------------------------#
## Adjacency Matrix (1.2.3)

def read_interaction_file_mat(file_str):
    """
    Reads a tab-separated file containing a protein interaction graph and represents it as an adjacency matrix.

    The file must contain:
    - the number of interactions on the first line;
    - one interaction per line in the following format:
      protein_1 protein_2.

    Argument: 
    file_str : str
        Path to the tab-separated file containing the interactions.

    Output: 
        A tuple containing:
        - mat_arr : numpy.ndarray
            The adjacency matrix of the graph.
        - prot_list : list
            The sorted list of proteins present in the graph.
    """
    with open(file_str) as file_obj:
        count_int = int(next(file_obj))
        split_list = [line_str.split() for line_str in file_obj if line_str.strip()]


    edge_list = [word_list[:2] for word_list in split_list]

    prot_list = sorted({prot_str for pair_list in edge_list for prot_str in pair_list})
    index_dict = {prot_str: i_int for i_int, prot_str in enumerate(prot_list)}

    mat_arr = np.zeros((len(prot_list), len(prot_list)), dtype=int)

    for prot_a_str, prot_b_str in edge_list:
        i_int, j_int = index_dict[prot_a_str], index_dict[prot_b_str]
        mat_arr[i_int, j_int] = mat_arr[j_int, i_int] = 1

    print(f"Number of interactions: {count_int}\n Resulting matrix:\n{mat_arr}")
    return mat_arr, prot_list

#----------------------------------------------------------------------------#
## Quadruplet (1.2.4)

def read_interaction_file(file_str: str) -> tuple:
    """
    Read an interaction file with the 3 reading functions.

    Argument:
    file_str (str) : path to the interaction file

    Output:
    A tuple (d_int, l_int, m_int, l_som): the adjacency dictionary, the
    list of interactions, the adjacency matrix and the ordered list of
    proteins (rows of the matrix).
    """
    d_int = read_interaction_file_dict(file_str)
    l_int = read_interaction_file_list(file_str)
    m_int, l_som = read_interaction_file_mat(file_str)
    return d_int, l_int, m_int, l_som

#----------------------------------------------------------------------------#
## Triplet (1.2.4)

def is_interaction_file(file_str):
    """
    Check that a file follows the interaction file format.

    Expected format: the first line is the number of interactions,
    then one interaction per line with exactly 2 columns
    (separated by tabs or spaces). Blank lines are ignored.

    Argument:
    file (str) -> 

    Ouput: 

    A boolean (True/False).
    """
    with open(file_str, "r") as file_obj:
        line_list = [line.strip() for line in file_obj if line.strip()]

    if not line_list:
        return False  # empty file
    
    if not line_list[0].isdigit():
        return False  # first line missing or not a number
    
    if int(line_list[0]) != len(line_list) - 1:
        return False  # first line is not the number of interactions
    
    for line_str in line_list[1:]:
        if len(line_str.split()) != 2:
            return False  # wrong number of columns
        
    return True

#----------------------------------------------------------------------------#

## CHAPTER N°2 : EXPLORING THE PROTEIN-PROTEIN INTERACTION GRAPH

#----------------------------------------------------------------------------#
# 2.1 - Exploration of the global graph

## Number of vertices (2.1.1)

def count_vertices(file_str: str) -> int:
    """
    Count the vertices (distinct proteins) of a graph. The dictionary is
    used: each protein is a key, so it is counted once.

    Argument:
    file_str (str) : path to the interaction file

    Output:
    The number of distinct proteins (int).
    """
    return len(read_interaction_file_dict(file_str))

## Number of edges (2.1.2)

def count_edges(file_str: str) -> int:
    """
    Count the edges (interactions) of a graph. The list is used: it has
    one element per line of the file, so redundant interactions and
    homodimers are counted as they are (clean_interactome removes them).

    Argument:
    file_str (str) : path to the interaction file

    Output:
    The number of interactions (int).
    """
    return len(read_interaction_file_list(file_str))

## Cleaning (2.1.3)

def write_interaction_file(edge_list: list, file_str: str) -> None:
    """
    Write a list of interactions in the format of the project: the
    number of interactions on the first line, then one per line.

    Arguments:
    edge_list (list) : list of tuples (protein_a, protein_b)
    file_str (str) : path of the file to create

    Output:
    None (the file is written on the disk).
    """
    with open(file_str, "w", encoding="utf-8") as file_obj:
        file_obj.write(f"{len(edge_list)}\n")
        for prot_a_str, prot_b_str in edge_list:
            file_obj.write(f"{prot_a_str}\t{prot_b_str}\n")


def clean_interactome(in_file_str: str, out_file_str: str) -> None:
    """
    Remove the redundant interactions (A-B written twice, or A-B and
    B-A) and the homodimers (A-A) of a file, and write the result in a
    new file. The first occurrence of each interaction is kept.

    Arguments:
    in_file_str (str) : path of the file to clean
    out_file_str (str) : path of the cleaned file

    Output:
    None (the cleaned file is written on the disk).
    """
    seen_set = set()
    clean_list = []
    for prot_a_str, prot_b_str in read_interaction_file_list(in_file_str):
        key_tup = tuple(sorted((prot_a_str, prot_b_str)))
        if prot_a_str != prot_b_str and key_tup not in seen_set:
            seen_set.add(key_tup)
            clean_list.append((prot_a_str, prot_b_str))
    write_interaction_file(clean_list, out_file_str)

#----------------------------------------------------------------------------#
# 2.2 - Work on the degree of the vertices

## Degree of a protein (2.2.1)

def get_degree(file_str: str, prot_str: str) -> int:
    """
    Give the degree of a protein, i.e. its number of neighbours.

    Arguments:
    file_str (str) : path to the interaction file
    prot_str (str) : name of the protein

    Output:
    The degree (int), 0 if the protein is not in the graph.
    """
    return len(read_interaction_file_dict(file_str).get(prot_str, []))

## Maximal degree (2.2.2)

def get_max_degree(file_str: str) -> tuple:
    """
    Find the protein with the highest degree. If several proteins share
    it, the first one met in the file is returned.

    Argument:
    file_str (str) : path to the interaction file

    Output:
    A tuple (name of the protein, its degree).
    """
    int_dict = read_interaction_file_dict(file_str)
    max_prot_str = max(int_dict, key=lambda prot_str: len(int_dict[prot_str]))
    return max_prot_str, len(int_dict[max_prot_str])

## Average degree (2.2.3)

def get_ave_degree(file_str: str) -> float:
    """
    Compute the average degree of the proteins of a graph.

    Argument:
    file_str (str) : path to the interaction file

    Output:
    The average degree (float), 0.0 if the graph is empty.
    """
    int_dict = read_interaction_file_dict(file_str)
    if not int_dict:
        return 0.0
    return sum(len(neigh_list) for neigh_list in int_dict.values()) \
        / len(int_dict)

## Number of proteins of a given degree (2.2.4)

def count_degree(file_str: str, deg_int: int) -> int:
    """
    Count the proteins whose degree is exactly deg_int.

    Arguments:
    file_str (str) : path to the interaction file
    deg_int (int) : the degree to look for

    Output:
    The number of proteins (int) having exactly deg_int neighbours.
    """
    int_dict = read_interaction_file_dict(file_str)
    return sum(1 for neigh_list in int_dict.values()
               if len(neigh_list) == deg_int)

## Histogram of the degrees (2.2.5)

def histogram_degree(file_str: str, dmin_int: int, dmax_int: int) -> dict:
    """
    Count, for each degree d between dmin and dmax (both included), the
    proteins of degree d, and print the result as a histogram of stars.
    The file is read only once.

    Arguments:
    file_str (str) : path to the interaction file
    dmin_int (int) : smallest degree shown
    dmax_int (int) : largest degree shown

    Output:
    A dictionary {degree: number of proteins}. The histogram is printed.
    """
    int_dict = read_interaction_file_dict(file_str)
    histo_dict = {deg_int: 0 for deg_int in range(dmin_int, dmax_int + 1)}
    for neigh_list in int_dict.values():
        if dmin_int <= len(neigh_list) <= dmax_int:
            histo_dict[len(neigh_list)] += 1
    for deg_int, count_int in histo_dict.items():
        print(deg_int, "*" * count_int)
    return histo_dict

#----------------------------------------------------------------------------#
# Main

if __name__ == "__main__" :
    print(read_interaction_file_dict(TEST_FILE))
    print(read_interaction_file_list(TEST_FILE))