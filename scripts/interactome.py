#----------------------------------------------------------------------------#
#                              Gestion de projet :                           #
#             Group n°5 : Protein-Protein Interaction Network                #
#                                                                            #
# Coordinator : Emmanuelle Becker                                            #
# https://github.com/isDuke/Biological-Networks-Project-in-Python.git        #
#----------------------------------------------------------------------------#

## CHAPTER N°3 : SPECIFICATION CHANGES, OBJECT-ORIENTED PYTHON

#----------------------------------------------------------------------------#
import random
from collections import deque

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

    @staticmethod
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

    @staticmethod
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
            line_list = [line_str.strip() for line_str in file_obj if line_str.strip()]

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

    @staticmethod
    def read_interaction_file(file_str: str) -> tuple:
        """
        Read an interaction file with the 3 reading methods (1.2.4).

        Argument:
        file_str (str) : path to the interaction file

        Output:
        A tuple (d_int, l_int, m_int, l_som): the adjacency dictionary, the
        list of interactions, the adjacency matrix and the ordered list of
        proteins (rows of the matrix).
        """
        d_int = Interactome.read_interaction_file_dict(file_str)
        l_int = Interactome.read_interaction_file_list(file_str)
        m_int, l_som = Interactome.read_interaction_file_mat(file_str)
        return d_int, l_int, m_int, l_som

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

    @staticmethod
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

    @staticmethod
    def clean_interactome(in_file_str: str, out_file_str: str) -> None:
        """
        Remove the redundant interactions (A-B written twice, or A-B and
        B-A) and the homodimers (A-A) of a file, and write the result in
        a new file (2.1.3). The first occurrence of each interaction is kept.

        Arguments:
        in_file_str (str) : path of the file to clean
        out_file_str (str) : path of the cleaned file

        Output:
        None (the cleaned file is written on the disk).
        """
        seen_set = set()
        clean_list = []
        for prot_a_str, prot_b_str in \
                Interactome.read_interaction_file_list(in_file_str):
            key_tup = tuple(sorted((prot_a_str, prot_b_str)))
            if prot_a_str != prot_b_str and key_tup not in seen_set:
                seen_set.add(key_tup)
                clean_list.append((prot_a_str, prot_b_str))
        Interactome.write_interaction_file(clean_list, out_file_str)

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

        for prot_str, neigh_list in int_dict.items():
            if len(neigh_list) > max_deg_int:
                max_prot_str = prot_str
                max_deg_int = len(neigh_list)

        return max_prot_str, max_deg_int

    def get_ave_degree(self) -> float:
        """
        Compute the average degree of the proteins of the interactome (2.2.3).

        Output:
        The average degree (float), 0.0 if the graph is empty.
        """
        vertex_int = self.count_vertices()
        if vertex_int == 0:
            return 0.0
        deg_sum_int = sum(len(neigh_list)
                          for neigh_list in self.int_dict.values())
        return deg_sum_int / vertex_int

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

        for neigh_list in graph_dict.values():
            deg_int = len(neigh_list)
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

    #------------------------------------------------------------------------#
    ## Chapter 4 : random graphs

    def _set_graph(self, prot_list: list, edge_list: list) -> None:
        """
        Replace the graph stored in the object by a new one. The 4
        attributes are rebuilt, through their setters, from a list of
        proteins and a list of interactions.

        Arguments:
        prot_list (list) : proteins of the graph, isolated ones included
        edge_list (list) : list of tuples (protein_a, protein_b)

        Output:
        None, the attributes int_list, int_dict, proteins and int_mat
        are replaced. The proteins are sorted, as in the constructor.
        """
        sort_list = sorted(prot_list)
        int_dict = {prot_str: [] for prot_str in sort_list}
        index_dict = {prot_str: i_int
                      for i_int, prot_str in enumerate(sort_list)}
        int_mat = np.zeros((len(sort_list), len(sort_list)), dtype=int)
        for prot_a_str, prot_b_str in edge_list:
            int_dict[prot_a_str].append(prot_b_str)
            int_dict[prot_b_str].append(prot_a_str)
            i_int, j_int = index_dict[prot_a_str], index_dict[prot_b_str]
            int_mat[i_int, j_int] = int_mat[j_int, i_int] = 1

        self.int_list = list(edge_list)
        self.int_dict = int_dict
        self.proteins = sort_list
        self.int_mat = int_mat

    #------------------------------------------------------------------------#
    ## Erdos-Renyi random graphs (4.1.1)

    def graph_er(self, p_float: float, n_int: int = 0) -> None:
        """
        Replace the graph by an Erdos-Renyi random graph G(n, p): each of
        the n(n-1)/2 pairs of distinct proteins interacts with probability p.

        Arguments:
        p_float (float) : probability of each interaction, 0 <= p <= 1
        n_int (int) : number of proteins; if n > 0, n new proteins
                      ("P0", "P1"...) are used, otherwise the proteins of
                      the current graph are kept

        Output:
        None, the 4 attributes are replaced.
        """
        if n_int > 0:
            prot_list = [f"P{i_int}" for i_int in range(n_int)]
        else:
            prot_list = self.proteins
        edge_list = []
        for i_int, prot_a_str in enumerate(prot_list):
            # j starts after i: each pair once, and no homodimer
            for prot_b_str in prot_list[i_int + 1:]:
                if random.random() < p_float:
                    edge_list.append((prot_a_str, prot_b_str))
        self._set_graph(prot_list, edge_list)

    #------------------------------------------------------------------------#
    ## Barabasi-Albert random graphs (4.2.1)

    @staticmethod
    def _draw_neighbours(pool_list: list, m_int: int) -> set:
        """
        Draw m distinct vertices in the pool. Each vertex appears once per
        incident edge in the pool, so a vertex is drawn with a probability
        proportional to its degree (preferential attachment).

        Arguments:
        pool_list (list) : list of vertices, one entry per incident edge
        m_int (int) : number of distinct vertices to draw

        Output:
        A set of m distinct vertices.
        """
        neigh_set = set()
        while len(neigh_set) < m_int:
            neigh_set.add(random.choice(pool_list))
        return neigh_set

    def graphba(self, m_int: int, n_int: int) -> None:
        """
        Replace the graph by a random Barabasi-Albert graph: a complete
        graph of m vertices, then each new vertex is linked to m distinct
        vertices chosen with a probability proportional to their degree.
        The final graph has m(m-1)/2 + m(n-m) edges.

        Arguments:
        m_int (int) : edges per new vertex (and size of the start), m >= 2
        n_int (int) : total number of vertices, n > m

        Output:
        None, the 4 attributes are replaced. ValueError if m < 2 or n <= m.
        """
        if m_int < 2 or n_int <= m_int:
            raise ValueError("m must be >= 2 and n must be > m")
        vertex_list = [f"P{i_int}" for i_int in range(n_int)]
        start_list = vertex_list[:m_int]
        edge_list = [(start_list[i_int], start_list[j_int])
                     for i_int in range(m_int)
                     for j_int in range(i_int + 1, m_int)]
        # each starting vertex has degree m - 1
        pool_list = [vertex_str for vertex_str in start_list
                     for _ in range(m_int - 1)]
        for new_str in vertex_list[m_int:]:
            for neigh_str in self._draw_neighbours(pool_list, m_int):
                edge_list.append((new_str, neigh_str))
                pool_list.append(neigh_str)
            pool_list.extend([new_str] * m_int)
        self._set_graph(vertex_list, edge_list)

    #------------------------------------------------------------------------#
    ## Chapter 5 : connected components
    # 5.1.1 - A connected component of an undirected graph is a maximal
    # connected subgraph: any two of its proteins are linked by a path, and
    # no other protein of the graph can be added to it. Each protein belongs
    # to exactly one component (an isolated protein is a component of size 1).

    @staticmethod
    def extract_component(int_dict: dict, start_str: str) -> list:
        """
        Breadth-first search (BFS) from one protein: return every protein
        that can be reached from it, i.e. its connected component.

        Arguments:
        int_dict (dict) : undirected graph {protein: list of neighbours}
        start_str (str) : protein the search starts from

        Output:
        The sorted list of the proteins of the component of start_str.
        """
        seen_set = {start_str}
        queue_deque = deque([start_str])
        while queue_deque:
            prot_str = queue_deque.popleft()
            for neigh_str in int_dict[prot_str]:
                if neigh_str not in seen_set:
                    seen_set.add(neigh_str)
                    queue_deque.append(neigh_str)
        return sorted(seen_set)

    @staticmethod
    def list_components(int_dict: dict) -> list:
        """
        Find all the connected components of a graph. Each protein not seen
        yet starts a new BFS, so every protein ends up in exactly one
        component. Components are sorted by decreasing size (ties broken by
        their first protein) and proteins are sorted inside each component.

        Argument:
        int_dict (dict) : undirected graph {protein: list of neighbours}

        Output:
        A list of components, each one being a sorted list of proteins.
        """
        seen_set = set()
        cc_list = []
        for prot_str in int_dict:
            if prot_str not in seen_set:
                comp_list = Interactome.extract_component(int_dict, prot_str)
                seen_set.update(comp_list)
                cc_list.append(comp_list)
        cc_list.sort(key=lambda comp_list: (-len(comp_list), comp_list[0]))
        return cc_list

    def count_CC(self) -> tuple:
        """
        Count the connected components of the interactome and give the
        size (number of proteins) of each one (5.1.2).

        Output:
        A tuple (number of components, list of sizes): size_list[i] is the
        size of the i-th component, components being sorted by decreasing
        size.
        """
        cc_list = Interactome.list_components(self.int_dict)
        size_list = [len(comp_list) for comp_list in cc_list]
        return len(cc_list), size_list

    def write_CC(self, out_file_str: str) -> None:
        """
        Write the connected components in a file (5.1.3), one line per
        component (by decreasing size): the size of the component first,
        then its proteins, all separated by tabs.

        Argument:
        out_file_str (str) : path of the file to create

        Output:
        None (the file is written on the disk).
        """
        cc_list = Interactome.list_components(self.int_dict)
        with open(out_file_str, "w", encoding="utf-8") as file_obj:
            for comp_list in cc_list:
                file_obj.write(f"{len(comp_list)}\t"
                               + "\t".join(comp_list) + "\n")

    def extract_CC(self, prot_str: str) -> list:
        """
        Return every protein of the connected component of prot_str (5.1.4).

        Argument:
        prot_str (str) : name of the protein

        Output:
        The sorted list of the proteins of its component.
        Raises ValueError if the protein is not in the graph.
        """
        int_dict = self.int_dict
        if prot_str not in int_dict:
            raise ValueError(f"Unknown protein: {prot_str}")
        return Interactome.extract_component(int_dict, prot_str)

    def compute_CC(self) -> list:
        """
        Give the number of the connected component of each protein (5.1.5).

        Output:
        A list lcc where lcc[i] is the component number (1 = largest) of
        the protein self.proteins[i].
        """
        num_dict = {}
        for num_int, comp_list in enumerate(
                Interactome.list_components(self.int_dict), start=1):
            for prot_str in comp_list:
                num_dict[prot_str] = num_int
        return [num_dict[prot_str] for prot_str in self.proteins]
