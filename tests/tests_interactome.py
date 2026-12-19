#----------------------------------------------------------------------------#
#                              Gestion de projet :                           #
#             Group n°5 : Protein-Protein Interaction Network                #
#                                                                            #
# Coordinator : Emmanuelle Becker                                            #
# https://github.com/isDuke/Biological-Networks-Project-in-Python.git        #
#----------------------------------------------------------------------------#

## CHAPTER N°3 : SPECIFICATION CHANGES, OBJECT-ORIENTED PYTHON

#----------------------------------------------------------------------------#
"""
Unit tests (pytest) for chapter 3: the Interactome class, its attributes,
density() and clustering(prot).

Run from the root of the project with:
    pytest -v tests/tests_interactome.py

Graph used: data/toy_example.txt (A-B A-C B-C B-D D-E D-F)
    6 proteins, 6 interactions, one triangle A-B-C
"""

import os

import numpy as np
import pytest

from interactome import Interactome

TOY_STR = os.path.join(os.path.dirname(os.path.abspath(__file__)),
                       "..", "data", "toy_example.txt")

# expected clustering coefficient of each protein of the toy graph
TOY_CLUST_DICT = {"A": 1.0, "B": 1 / 3, "C": 1.0,
                  "D": 0.0, "E": 0.0, "F": 0.0}

#----------------------------------------------------------------------------#
## Fixture

@pytest.fixture
def toy_obj() -> Interactome:
    """
    Fixture: the Interactome object built from the toy graph.

    Output:
    An Interactome object.
    """
    return Interactome(TOY_STR)

#----------------------------------------------------------------------------#
## Constructor and attributes (3.2.2 and 3.2.3)

class TestConstructor:
    """Tests for the constructor and the 4 attributes."""

    def test_attributes(self, toy_obj):
        """
        Check that the 4 attributes describe the same graph: 6 proteins,
        6 interactions, and a symmetric 6 x 6 matrix with 12 ones.
        """
        assert toy_obj.proteins == ["A", "B", "C", "D", "E", "F"]
        assert len(toy_obj.int_list) == 6
        assert set(toy_obj.int_dict) == set(toy_obj.proteins)
        mat_arr = toy_obj.int_mat
        assert mat_arr.shape == (6, 6)
        assert mat_arr.sum() == 12
        assert np.array_equal(mat_arr, mat_arr.T)

    def test_matrix_order(self, toy_obj):
        """
        Check that the cell (i, j) of the matrix is 1 exactly when
        proteins[i] and proteins[j] are neighbours in int_dict.
        """
        prot_list = toy_obj.proteins
        int_dict = toy_obj.int_dict
        mat_arr = toy_obj.int_mat
        for i_int, prot_str in enumerate(prot_list):
            for j_int, other_str in enumerate(prot_list):
                linked_bool = other_str in int_dict[prot_str]
                assert mat_arr[i_int, j_int] == int(linked_bool)

    def test_bad_file(self, tmp_path):
        """A file with a wrong format raises a ValueError."""
        bad_str = str(tmp_path / "bad.txt")
        with open(bad_str, "w", encoding="utf-8") as file_obj:
            file_obj.write("3\nA\tB\n")
        with pytest.raises(ValueError):
            Interactome(bad_str)

    def test_getter_copy(self, toy_obj):
        """
        The getters return copies: changing the returned dictionary does
        not change the object.
        """
        int_dict = toy_obj.int_dict
        int_dict["A"].append("Z")
        assert "Z" not in toy_obj.int_dict["A"]

    def test_setter_type(self, toy_obj):
        """The setters refuse a value of the wrong type."""
        with pytest.raises(TypeError):
            toy_obj.int_list = "A B"
        with pytest.raises(TypeError):
            toy_obj.int_mat = [[0, 1], [1, 0]]

#----------------------------------------------------------------------------#
## Density (3.3.1)

class TestDensity:
    """Tests for density()."""

    def test_toy(self, toy_obj):
        """6 edges and 6 vertices: D = 2 * 6 / (6 * 5) = 0.4."""
        assert toy_obj.density() == pytest.approx(0.4)

    def test_complete_graph(self, tmp_path):
        """A complete graph (triangle) has a density of 1."""
        path_str = str(tmp_path / "triangle.txt")
        with open(path_str, "w", encoding="utf-8") as file_obj:
            file_obj.write("3\nA\tB\nB\tC\nA\tC\n")
        assert Interactome(path_str).density() == pytest.approx(1.0)

#----------------------------------------------------------------------------#
## Clustering coefficient (3.3.2)

class TestClustering:
    """Tests for clustering(prot)."""

    @pytest.mark.parametrize("prot_str, clust_float", TOY_CLUST_DICT.items())
    def test_toy(self, toy_obj, prot_str, clust_float):
        """
        Check the coefficient of each protein: A and C are in the triangle,
        B has 1 linked pair out of 3, D has none, E and F have degree 1.
        """
        assert toy_obj.clustering(prot_str) == pytest.approx(clust_float)

    def test_unknown(self, toy_obj):
        """An unknown protein raises a ValueError."""
        with pytest.raises(ValueError):
            toy_obj.clustering("Z")

#----------------------------------------------------------------------------#
# Main

if __name__ == "__main__":
    pytest.main(["-v", __file__])
