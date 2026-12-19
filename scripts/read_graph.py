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
# Main

if __name__ == "__main__" :
    print(read_interaction_file_dict(TEST_FILE))
    print(read_interaction_file_list(TEST_FILE))