#----------------------------------------------------------------------------#
#                              Gestion de projet :                           #
#             Group n°5 : Protein-Protein Interaction Network                #
#                                                                            #
# Coordinator : Emmanuelle Becker                                            #
# https://github.com/isDuke/Biological-Networks-Project-in-Python.git        #
#----------------------------------------------------------------------------#

## CHAPTER N°5 : CONNECTED COMPONENTS OF A PROTEIN-PROTEIN INTERACTION GRAPH

#----------------------------------------------------------------------------#
"""
Unit tests (pytest) for chapter 5: connected components (5.1.2 to 5.1.5).

Run from the root of the project with:
    pytest -v tests/tests_connected_components.py

No file of data/ is needed: each test writes its own graph in a temporary
folder given by pytest (tmp_path).

Graphs used:
    toy graph: the graph of toy_example.txt (A-B A-C B-C B-D D-E D-F),
            connected, so 1 component of 6 proteins
    split graph: 4 components {A, B, C}, {G, H, I}, {D, E} and {F}, with a
            redundant interaction (B-A) and a homodimer (F-F)
"""

import pytest

from interactome import Interactome

TOY_EDGES_LIST = [("A", "B"), ("A", "C"), ("B", "C"),
                  ("B", "D"), ("D", "E"), ("D", "F")]

SPLIT_EDGES_LIST = [("A", "B"), ("B", "C"), ("B", "A"), ("D", "E"),
                    ("F", "F"), ("G", "H"), ("H", "I"), ("I", "G")]

# components of the split graph, by decreasing size
SPLIT_CC_LIST = [["A", "B", "C"], ["G", "H", "I"], ["D", "E"], ["F"]]

# component number of each protein A to I (1 = largest component)
SPLIT_LCC_LIST = [1, 1, 1, 3, 3, 4, 2, 2, 2]

#----------------------------------------------------------------------------#
## Helper functions

def write_test_file(path_str: str, edges_list: list) -> None:
    """
    Write an interaction file in the format of the TP: the number of
    interactions on the first line, then one interaction per line.

    Arguments:
    path_str (str) : path of the file to create
    edges_list (list) : list of tuples (protein_a, protein_b)

    Output:
    None (the file is written on the disk).
    """
    with open(path_str, "w", encoding="utf-8") as file_obj:
        file_obj.write(f"{len(edges_list)}\n")
        for prot_a_str, prot_b_str in edges_list:
            file_obj.write(f"{prot_a_str}\t{prot_b_str}\n")


def read_cc_file(path_str: str) -> list:
    """
    Read a file written by write_CC without using read_graph.py.

    Argument:
    path_str (str) : path of the file written by write_CC

    Output:
    A list with one list of words (strings) per line of the file.
    """
    with open(path_str, "r", encoding="utf-8") as file_obj:
        return [line_str.split() for line_str in file_obj if line_str.strip()]

## Fixtures

@pytest.fixture
def toy_file_str(tmp_path) -> str:
    """
    Fixture that writes the toy graph in the temporary folder of the test.

    Argument:
    tmp_path (pathlib.Path) : temporary folder created by pytest

    Output:
    The path (str) of the toy graph file.
    """
    path_str = str(tmp_path / "toy.txt")
    write_test_file(path_str, TOY_EDGES_LIST)
    return path_str


@pytest.fixture
def split_file_str(tmp_path) -> str:
    """
    Fixture that writes the split graph in the temporary folder of the test.

    Argument:
    tmp_path (pathlib.Path) : temporary folder created by pytest

    Output:
    The path (str) of the split graph file.
    """
    path_str = str(tmp_path / "split.txt")
    write_test_file(path_str, SPLIT_EDGES_LIST)
    return path_str


@pytest.fixture
def cc_file_str(tmp_path, split_file_str) -> str:
    """
    Fixture that runs write_CC on the split graph.

    Arguments:
    tmp_path (pathlib.Path) : temporary folder created by pytest
    split_file_str (str) : path of the split graph (fixture)

    Output:
    The path (str) of the file written by write_CC.
    """
    path_str = str(tmp_path / "split_cc.txt")
    Interactome(split_file_str).write_CC(path_str)
    return path_str

#----------------------------------------------------------------------------#
## Shared helpers (extract_component and list_components)

class TestHelpers:
    """Tests for the BFS helpers used by count_CC and write_CC."""

    def test_extract_component(self, split_file_str):
        """
        Check that the BFS started from H finds the whole triangle G-H-I.

        Argument:
        split_file_str (str) : path of the split graph (fixture)

        Output:
        None, the assert fails if a protein is missing or added.
        """
        int_dict = Interactome(split_file_str).int_dict
        assert Interactome.extract_component(int_dict, "H") == ["G", "H", "I"]

    def test_list_components(self, split_file_str):
        """
        Check the 4 components of the split graph and their order
        (decreasing size, ties broken by the first protein).

        Argument:
        split_file_str (str) : path of the split graph (fixture)

        Output:
        None, the assert fails if a component or the order is wrong.
        """
        int_dict = Interactome(split_file_str).int_dict
        assert Interactome.list_components(int_dict) == SPLIT_CC_LIST

#----------------------------------------------------------------------------#
## count_CC (5.1.2)

class TestCountCC:
    """Tests for count_CC."""

    def test_connected_graph(self, toy_file_str):
        """
        Check that the toy graph, which is connected, has a single
        component of 6 proteins.

        Argument:
        toy_file_str (str) : path of the toy graph (fixture)

        Output:
        None, the assert fails if the result is not (1, [6]).
        """
        assert Interactome(toy_file_str).count_CC() == (1, [6])

    def test_number(self, split_file_str):
        """
        Check that the split graph has 4 components.

        Argument:
        split_file_str (str) : path of the split graph (fixture)

        Output:
        None, the assert fails if the number of components is not 4.
        """
        cc_int, _ = Interactome(split_file_str).count_CC()
        assert cc_int == 4

    def test_sizes(self, split_file_str):
        """
        Check the sizes of the components, by decreasing size. The redundant
        interaction B-A must not change the size of {A, B, C}, and the
        homodimer F-F must give a component of size 1.

        Argument:
        split_file_str (str) : path of the split graph (fixture)

        Output:
        None, the assert fails if a size is wrong.
        """
        _, size_list = Interactome(split_file_str).count_CC()
        assert size_list == [3, 3, 2, 1]

    def test_total(self, split_file_str):
        """
        Check that the sizes add up to the number of proteins of the graph:
        each protein belongs to exactly one component.

        Argument:
        split_file_str (str) : path of the split graph (fixture)

        Output:
        None, the assert fails if a protein is lost or counted twice.
        """
        cc_int, size_list = Interactome(split_file_str).count_CC()
        assert len(size_list) == cc_int
        assert sum(size_list) == Interactome(split_file_str).count_vertices()

#----------------------------------------------------------------------------#
## write_CC (5.1.3)

class TestWriteCC:
    """Tests for write_CC, run on the split graph."""

    def test_one_line_per_cc(self, cc_file_str):
        """
        Check that the file has one line per component (4 lines).

        Argument:
        cc_file_str (str) : path of the file written by write_CC (fixture)

        Output:
        None, the assert fails if the number of lines is not 4.
        """
        assert len(read_cc_file(cc_file_str)) == 4

    def test_size_first(self, cc_file_str):
        """
        Check that the first element of each line is the size of the
        component, i.e. the number of proteins written after it.

        Argument:
        cc_file_str (str) : path of the file written by write_CC (fixture)

        Output:
        None, the assert fails at the first line with a wrong size.
        """
        for word_list in read_cc_file(cc_file_str):
            assert int(word_list[0]) == len(word_list) - 1

    def test_content(self, cc_file_str):
        """
        Check that the proteins of each line are the expected component,
        in the expected order.

        Argument:
        cc_file_str (str) : path of the file written by write_CC (fixture)

        Output:
        None, the assert fails if a line does not match SPLIT_CC_LIST.
        """
        found_list = [word_list[1:] for word_list in read_cc_file(cc_file_str)]
        assert found_list == SPLIT_CC_LIST

    def test_same_as_count(self, split_file_str, cc_file_str):
        """
        Check that the sizes written in the file are the ones returned by
        count_CC.

        Arguments:
        split_file_str (str) : path of the split graph (fixture)
        cc_file_str (str) : path of the file written by write_CC (fixture)

        Output:
        None, the assert fails if the two results do not match.
        """
        _, size_list = Interactome(split_file_str).count_CC()
        written_list = [int(w_list[0]) for w_list in read_cc_file(cc_file_str)]
        assert written_list == size_list

#----------------------------------------------------------------------------#
## extract_CC (5.1.4)

class TestExtractCC:
    """Tests for extract_CC, run on the split graph."""

    @pytest.mark.parametrize("prot_str, comp_list",
                             [("H", ["G", "H", "I"]), ("A", ["A", "B", "C"]),
                              ("E", ["D", "E"]), ("F", ["F"])])
    def test_component(self, split_file_str, prot_str, comp_list):
        """
        Check the component of one protein of each component. F only
        interacts with itself (homodimer), so it is alone.

        Arguments:
        split_file_str (str) : path of the split graph (fixture)
        prot_str (str) : protein given to extract_CC
        comp_list (list) : expected component

        Output:
        None, the assert fails if the component is wrong.
        """
        split_obj = Interactome(split_file_str)
        assert split_obj.extract_CC(prot_str) == comp_list

    def test_unknown(self, split_file_str):
        """
        Check that an unknown protein raises a ValueError.

        Argument:
        split_file_str (str) : path of the split graph (fixture)

        Output:
        None, the test fails if no ValueError is raised.
        """
        with pytest.raises(ValueError):
            Interactome(split_file_str).extract_CC("Z")

#----------------------------------------------------------------------------#
## compute_CC (5.1.5)

class TestComputeCC:
    """Tests for compute_CC, run on the split graph."""

    def test_numbers(self, split_file_str):
        """
        Check the component number of each protein, in the order of the
        proteins attribute (A to I).

        Argument:
        split_file_str (str) : path of the split graph (fixture)

        Output:
        None, the assert fails if a number is wrong.
        """
        split_obj = Interactome(split_file_str)
        assert split_obj.proteins == list("ABCDEFGHI")
        assert split_obj.compute_CC() == SPLIT_LCC_LIST

    def test_same_as_count(self, split_file_str):
        """
        Check that compute_CC agrees with count_CC: one number per protein,
        as many distinct numbers as components, and each number used as
        many times as the size of its component.

        Argument:
        split_file_str (str) : path of the split graph (fixture)

        Output:
        None, the assert fails if the two results do not match.
        """
        split_obj = Interactome(split_file_str)
        lcc_list = split_obj.compute_CC()
        cc_int, size_list = split_obj.count_CC()
        assert len(lcc_list) == len(split_obj.proteins)
        assert len(set(lcc_list)) == cc_int
        assert [lcc_list.count(i_int + 1) for i_int in range(cc_int)] \
            == size_list

    def test_connected_graph(self, toy_file_str):
        """
        Check that every protein of the connected toy graph is in the
        component number 1.

        Argument:
        toy_file_str (str) : path of the toy graph (fixture)

        Output:
        None, the assert fails if a number is not 1.
        """
        assert Interactome(toy_file_str).compute_CC() == [1] * 6

#----------------------------------------------------------------------------#
# Main

if __name__ == "__main__":
    pytest.main(["-v", __file__])
