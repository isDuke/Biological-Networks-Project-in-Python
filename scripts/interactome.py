#----------------------------------------------------------------------------#
#                              Gestion de projet :                           #
#             Group n°5 : Protein-Protein Interaction Network                #
#                                                                            #
# Coordinator : Emmanuelle Becker                                            #
# https://github.com/isDuke/Biological-Networks-Project-in-Python.git        #
#----------------------------------------------------------------------------#

## CHAPTER N°3 : SPECIFICATION CHANGES, OBJECT-ORIENTED PYTHON

#----------------------------------------------------------------------------#
import numpy as np
#----------------------------------------------------------------------------#


class Interactome:

    #------------------------------------------------------------------------#
    ## Constructor (3.2.3)

    def __init__(self, file_str: str):
        """
        Build the interactome from an interaction file. Every attribute is
        filled through its setter.

        Argument:
        file_str (str): path to the interaction file

        Output:
        None. Raises ValueError if the file format is incorrect.
        """
        if not Interactome.is_interaction_file(file_str):
            raise ValueError(f"Incorrect interaction file format: {file_str}")

        self.int_dict = Interactome.read_interaction_file_dict(file_str)
        self.int_list = Interactome.read_interaction_file_list(file_str)
        int_mat, prot_list = Interactome.read_interaction_file_mat(file_str)
        self.int_mat = int_mat
        self.proteins = prot_list

    #------------------------------------------------------------------------#
    ## Getters and setters

    @property
    def int_list(self) -> list:
        """
        Getter of the list of interactions.

        Output:
        A copy of the list of tuples (protein_a, protein_b).
        """
        return list(self.__int_list)

    @int_list.setter
    def int_list(self, int_list: list) -> None:
        """
        Setter of the list of interactions.

        Argument:
        int_list (list): list of tuples (protein_a, protein_b)

        Output:
        None. Raises TypeError if the argument is not a list of pairs.
        """
        if not isinstance(int_list, list):
            raise TypeError("The interactions must be stored in a list")
        
        for edge_tuple in int_list:
            if not isinstance(edge_tuple, tuple) or len(edge_tuple) != 2:
                raise TypeError("Each interaction must be a tuple of 2 proteins")
            
        self.__int_list = list(int_list)

    @property
    def int_dict(self) -> dict:
        """
        Getter of the adjacency dictionary.

        Output:
        A copy of the dictionary {protein: list of neighbours}.
        """
        return {prot_str: list(neigh_list) for prot_str, neigh_list in self.__int_dict.items()}

    @int_dict.setter
    def int_dict(self, int_dict: dict) -> None:
        """
        Setter of the adjacency dictionary.

        Argument:
        int_dict (dict): dictionary {protein: list of neighbours}

        Output:
        None. Raises TypeError if the argument is not a dictionary of lists.
        """
        if not isinstance(int_dict, dict):
            raise TypeError("The adjacency structure must be a dictionary")
        
        for neigh_list in int_dict.values():
            if not isinstance(neigh_list, list):
                raise TypeError("The neighbours must be stored in a list")
            
        self.__int_dict = {prot_str: list(neigh_list) for prot_str, neigh_list in int_dict.items()}

    @property
    def int_mat(self) -> np.ndarray:
        """
        Getter of the adjacency matrix.

        Output:
        A copy of the adjacency matrix (numpy.ndarray).
        """
        return self.__int_mat.copy()

    @int_mat.setter
    def int_mat(self, int_mat: np.ndarray) -> None:
        """
        Setter of the adjacency matrix.

        Argument:
        int_mat (numpy.ndarray): square adjacency matrix

        Output:
        None. Raises TypeError if the argument is not a square matrix.
        """
        if not isinstance(int_mat, np.ndarray) or int_mat.ndim != 2:
            raise TypeError("The adjacency matrix must be a 2D numpy array")
        
        if int_mat.shape[0] != int_mat.shape[1]:
            raise TypeError("The adjacency matrix must be square")
        
        self.__int_mat = int_mat.copy()

    @property
    def proteins(self) -> list:
        """
        Getter of the sorted list of proteins.

        Output:
        A copy of the sorted list of proteins.
        """
        return list(self.__proteins)

    @proteins.setter
    def proteins(self, prot_list: list) -> None:
        """
        Setter of the sorted list of proteins.

        Argument:
        prot_list (list): sorted list of proteins

        Output:
        None. Raises TypeError if the argument is not a list.
        """
        if not isinstance(prot_list, list):
            raise TypeError("The proteins must be stored in a list")
        
        self.__proteins = list(prot_list)

    #------------------------------------------------------------------------#
    ## Chapter 1 : reading the file

    @staticmethod
    def read_interaction_file_dict(file : str) -> dict :
        """
        A function that reads a protein-protein interaction graph from a tabular
        file and stores it in a dictionary.

        Argument:
        file (str) : a tabulate file

        Output:
        A dictionary where the key is one protein and the value is another protein.
        """

        with open(file, "r", encoding='utf-8') as fh :
            interactions_count_int = int(next(fh)) # Skip the first line, which corresponds to the number of interactions
            interactions_dict = {}

            for line in fh:
                key, value = line.split()
                interactions_dict.setdefault(value, []).append(key)
                interactions_dict.setdefault(key, []).append(value)

        print(f"Number of interactions: {interactions_count_int} \nDictionary obtained: {interactions_dict}")
        return interactions_dict

    @staticmethod
    def read_interaction_file_list(file : str) -> list :
        """
        Function that reads a protein-protein interaction graph from a tabular file
        and stores it in a list.

        Argument:
        file (str): the tabular file

        Output:
        A list of tuples (protein_a, protein_b), one per interaction, in the order of the
        file.
        """

        with open(file, "r", encoding="utf-8") as fh :
            interactions_count = int(fh.readline())
            interactions_list = [tuple(line.split()) for line in fh if line.strip()]

        print(f"Number of interactions: {interactions_count} \nList of tupples obtained: {interactions_count}")
        return interactions_list

    @staticmethod
    def read_interaction_file_mat(file_name):
        """
        Reads a tab-separated file containing a protein interaction graph and represents it as an adjacency matrix.

        The file must contain:
        - the number of interactions on the first line;
        - a header line on the second line;
        - one interaction per line in the following format:
        protein_1 protein_2.

        Argument:
        file_name : str
            Path to the tab-separated file containing the interactions.

        Output:
            A tuple containing:
            - matrix : numpy.ndarray
                The adjacency matrix of the graph.
            - vertices : list
                The sorted list of proteins present in the graph.
        """
        with open(file_name) as file:
            interactions_count_int = int (next(file))
            lines = [line.split() for line in file if line.strip()]


        edges = [line[:2] for line in lines[1:]]

        vertices = sorted({vertex for edge in edges for vertex in edge})
        indices = {vertex: i for i, vertex in enumerate(vertices)}

        matrix = np.zeros((len(vertices), len(vertices)), dtype=int)

        for vertex_1, vertex_2 in edges:
            i, j = indices[vertex_1], indices[vertex_2]
            matrix[i, j] = matrix[j, i] = 1

        print(f"Number of interactions: {interactions_count_int}\n Resulting matrix:\n{matrix}")
        return matrix, vertices

    @staticmethod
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

    #------------------------------------------------------------------------#
    ## Chapter 2 : exploring the graph

    def count_vertices(self):
        """
        Count the number of vertices (distinct proteins) of the interactome.

        Output:
        An integer, the number of distinct proteins in the graph. A protein
        appearing in several interactions, or in a homodimer (A, A), is counted
        once.
        """
        return len(self.int_dict)

    def count_edges(self):
        """
        Count the number of interactions (edges) of the interactome.

        Output:
        An integer, the number of interactions read from the file.

        Note: the file is counted as it is. Redundant interactions such as
        (A, B) and (B, A) are counted twice, as are homodimers such as (A, A).
        Removing them is the job of clean_interactome (2.1.3).
        """
        return len(self.int_list)

    # TODO: clean_interactome (2.1.3)

    def get_degree(self, prot_str):
        """Return the degree of a protein (its number of neighbours).

        A protein that is not in the graph has a degree of 0.
        We are using the int_dict attribute (question 1.2.1).

        get_degree(str) -> int
        """
        int_dict = self.int_dict

        if prot_str not in int_dict:
            return 0
        
        return len(int_dict[prot_str])

    def get_max_degree(self):
        """Return the protein with the highest degree, and this degree.

        If several proteins share the highest degree, the first one
        found in the file is returned.
        We are using the int_dict attribute too (question 1.2.1).

        get_max_degree() -> tuple(str, int)
        """
        int_dict = self.int_dict
        max_prot_str = ""
        max_deg_int = 0

        for prot_str, neigh_lst in int_dict.items():
            if len(neigh_lst) > max_deg_int:
                max_prot_str = prot_str
                max_deg_int = len(neigh_lst)

        return max_prot_str, max_deg_int

    # TODO: get_ave_degree (2.2.3)

    def count_degree(self, deg_int):
        """
        A function that counts the number of proteins whose degree is exactly
        equal to a given value in a protein-protein interaction graph.

        Arguments:
        deg_int (int) : the degree to look for

        Output:
        An integer, the number of proteins having exactly deg neighbours.
        """
        graph_dict = self.int_dict
        count_int = 0

        for neighbors_list in graph_dict.values():
            if len(neighbors_list) == deg_int:
                count_int += 1

        return count_int

    def histogram_degree(self, dmin_int, dmax_int):
        """
        A function that computes, for every degree d between dmin and dmax,
        the number of proteins having degree d in a protein-protein interaction
        graph, and prints the result as a histogram of stars.

        Arguments:
        dmin_int (int) : the smallest degree to include
        dmax_int (int) : the largest degree to include

        Output:
        A dictionary where the key is a degree and the value is the number of
        proteins having that degree. The histogram is also printed on screen.
        """
        graph_dict = self.int_dict
        histo_dict = {}

        for deg_int in range(dmin_int, dmax_int + 1):
            histo_dict[deg_int] = 0

        for neighbors_set in graph_dict.values():
            deg_int = len(neighbors_set)
            if dmin_int <= deg_int <= dmax_int:
                histo_dict[deg_int] += 1

        for deg_int, count_int in histo_dict.items():
            print(deg_int, "*" * count_int)

        return histo_dict

    #------------------------------------------------------------------------#
    ## Density (3.3.1)

    def density(self) -> float:
        """
        Compute the density of the graph: D = 2|E| / (|V| * (|V| - 1)).

        Output:
        The density (float), 0.0 if the graph has fewer than 2 vertices.
        """
        vertex_int = self.count_vertices()
        if vertex_int < 2:
            return 0.0

        return 2 * self.count_edges() / (vertex_int * (vertex_int - 1))

    #------------------------------------------------------------------------#
    ## Clustering coefficient (3.3.2)

    def clustering(self, prot_str: str) -> float:
        """
        Compute the local clustering coefficient of a protein: the number of
        connected pairs of neighbours divided by the number of pairs of
        distinct neighbours.

        Argument:
        prot_str (str): name of the protein

        Output:
        The clustering coefficient (float), 0.0 if the degree is <= 1.
        Raises ValueError if the protein is not in the graph.
        """
        int_dict = self.int_dict  # one copy through the getter

        if prot_str not in int_dict:
            raise ValueError(f"Unknown protein: {prot_str}")

        neigh_set = set(int_dict[prot_str]) - {prot_str}
        degree_int = len(neigh_set)

        if degree_int <= 1:
            return 0.0

        link_int = sum(len(neigh_set & (set(int_dict[neigh_str])
                                        - {neigh_str}))
                       for neigh_str in neigh_set) // 2
        pair_int = degree_int * (degree_int - 1) // 2

        return link_int / pair_int
