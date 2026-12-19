#----------------------------------------------------------------------------#
#                              Gestion de projet :                           #
#             Group n°5 : Protein-Protein Interaction Network                #
#                                                                            #
# Coordinator : Emmanuelle Becker                                            #
# https://github.com/isDuke/Biological-Networks-Project-in-Python.git        #
#----------------------------------------------------------------------------#

## CHAPTER N°4 : RANDOM GRAPHS

#----------------------------------------------------------------------------#
"""
Unit tests (pytest) for chapter 4: Erdos-Renyi (4.1) and Barabasi-Albert
(4.2) random graphs.

Run from the root of the project with:
    pytest -v tests/tests_random_graphs.py

graph_er and graphba use the random module, so each test fixes the seed
with random.seed: the graphs are the same at each run. The statistical
checks keep large margins, so they would also pass with almost any seed.
"""

import os
import random

import pytest

from interactome import Interactome

# the constructor needs a file: graph_er and graphba then replace its content
TOY_STR = os.path.join(os.path.dirname(os.path.abspath(__file__)),
                       "..", "data", "toy_example.txt")

M_INT = 3        # edges added by each new vertex
N_INT = 2000     # number of vertices of the big BA graph

#----------------------------------------------------------------------------#
## Helpers and fixtures

def make_er(p_float: float, n_int: int = 0, seed_int: int = 1) -> Interactome:
    """
    Build an Erdos-Renyi graph with a fixed random seed.

    Arguments:
    p_float (float) : probability of each interaction
    n_int (int) : number of proteins (0 keeps the 6 proteins of the toy file)
    seed_int (int) : seed of the random module

    Output:
    An Interactome object holding the graph.
    """
    random.seed(seed_int)
    er_obj = Interactome(TOY_STR)
    er_obj.graph_er(p_float, n_int)
    return er_obj


def make_ba(m_int: int, n_int: int, seed_int: int = 1) -> Interactome:
    """
    Build a Barabasi-Albert graph with a fixed random seed.

    Arguments:
    m_int (int) : edges added by each new vertex
    n_int (int) : number of vertices
    seed_int (int) : seed of the random module

    Output:
    An Interactome object holding the graph.
    """
    random.seed(seed_int)
    ba_obj = Interactome(TOY_STR)
    ba_obj.graphba(m_int, n_int)
    return ba_obj


def check_simple_graph(inter_obj: Interactome) -> None:
    """
    Check that the object holds a coherent simple graph: no homodimer, no
    duplicate edge, and the 4 attributes describe the same graph.

    Argument:
    inter_obj (Interactome) : the object to check

    Output:
    None, an assert fails at the first problem found.
    """
    key_list = [tuple(sorted(c)) for c in inter_obj.int_list]
    assert all(a_str != b_str for a_str, b_str in key_list)
    assert len(key_list) == len(set(key_list))
    assert inter_obj.proteins == sorted(inter_obj.int_dict)
    neigh_int = sum(len(v) for v in inter_obj.int_dict.values())
    assert neigh_int == 2 * len(key_list)
    assert inter_obj.int_mat.sum() == 2 * len(key_list)


@pytest.fixture(scope="module")
def big_obj() -> Interactome:
    """
    Fixture: one big Barabasi-Albert graph (m = 3, n = 2000), built once
    for all the tests of this file.

    Output:
    An Interactome object.
    """
    return make_ba(M_INT, N_INT)

#----------------------------------------------------------------------------#
## Erdos-Renyi graphs (4.1.1)

class TestGraphEr:
    """Tests for graph_er."""

    def test_proteins_kept(self):
        """Without n, the 6 proteins of the toy file are kept."""
        assert make_er(0.3).proteins == ["A", "B", "C", "D", "E", "F"]

    def test_p_zero(self):
        """p = 0: no interaction at all, every protein has degree 0."""
        er_obj = make_er(0)
        assert er_obj.count_edges() == 0
        assert er_obj.count_degree(0) == 6

    def test_p_one(self):
        """p = 1: complete graph, 6 * 5 / 2 = 15 interactions, degree 5."""
        er_obj = make_er(1)
        assert er_obj.count_edges() == 15
        assert er_obj.count_degree(5) == 6
        assert er_obj.density() == pytest.approx(1.0)

    def test_new_proteins(self):
        """With n = 50, the graph has 50 new proteins, isolated ones too."""
        er_obj = make_er(0.3, 50)
        assert er_obj.count_vertices() == 50
        assert len(er_obj.proteins) == 50
        assert er_obj.int_mat.shape == (50, 50)

    def test_simple_graph(self):
        """No homodimer, no duplicate, the 4 attributes agree."""
        check_simple_graph(make_er(0.5, 50))

    def test_edge_count(self):
        """
        100 proteins and p = 0.3: about 0.3 * 4950 = 1485 interactions,
        10 % more or less are accepted.
        """
        assert 1336 < make_er(0.3, 100).count_edges() < 1634

    def test_degree_distribution(self, capsys):
        """
        4.1.2: with p = 0.3 and n = 1000, the degrees are centred on
        0.3 * 999 ~ 300, so almost every protein is between 250 and 350.
        histogram_degree prints one star per protein of the range.
        """
        er_obj = make_er(0.3, 1000)
        histo_dict = er_obj.histogram_degree(250, 350)
        assert sum(histo_dict.values()) > 990
        assert er_obj.get_ave_degree() == pytest.approx(299.7, abs=5)
        assert capsys.readouterr().out.count("*") == sum(histo_dict.values())

#----------------------------------------------------------------------------#
## Barabasi-Albert graphs (4.2.1)

class TestGraphBa:
    """Tests for graphba: structure of the graph."""

    @pytest.mark.parametrize("m_int, n_int", [(2, 3), (3, 10), (5, 500)])
    def test_counts(self, m_int, n_int):
        """
        n vertices and m(m-1)/2 + m(n-m) edges; (3, 10) gives 24 edges.
        """
        ba_obj = make_ba(m_int, n_int)
        assert ba_obj.count_vertices() == n_int
        edges_int = m_int * (m_int - 1) // 2 + m_int * (n_int - m_int)
        assert ba_obj.count_edges() == edges_int

    def test_simple_graph(self, big_obj):
        """No homodimer, no duplicate, the 4 attributes agree."""
        check_simple_graph(big_obj)

    def test_reproducible(self):
        """The same seed gives the same graph."""
        assert make_ba(3, 100, 7).int_list == make_ba(3, 100, 7).int_list

    @pytest.mark.parametrize("m_int, n_int", [(1, 10), (3, 3)])
    def test_bad_parameters(self, m_int, n_int):
        """m < 2 or n <= m raise a ValueError."""
        with pytest.raises(ValueError):
            Interactome(TOY_STR).graphba(m_int, n_int)

#----------------------------------------------------------------------------#
## Degree distribution of a BA graph (4.2.2), with the methods of chapter 2

class TestBaDegreeDistribution:
    """The degree distribution of a big BA graph must be scale-free."""

    def test_decreasing(self, big_obj):
        """
        Most vertices have the smallest degree, and the number of vertices
        decreases when the degree grows.
        """
        assert big_obj.count_degree(M_INT) > N_INT / 3
        counts_list = [big_obj.count_degree(d_int) for d_int in (3, 5, 8, 15)]
        assert counts_list == sorted(counts_list, reverse=True)

    def test_histogram(self, big_obj, capsys):
        """
        histogram_degree prints one star per vertex: the total of stars is
        the number of vertices when all the degrees are shown.
        """
        _, max_int = big_obj.get_max_degree()
        histo_dict = big_obj.histogram_degree(1, max_int)
        assert sum(histo_dict.values()) == N_INT
        assert capsys.readouterr().out.count("*") == N_INT

#----------------------------------------------------------------------------#
# Main

if __name__ == "__main__":
    pytest.main(["-v", __file__])
