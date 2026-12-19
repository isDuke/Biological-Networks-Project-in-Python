#----------------------------------------------------------------------------#
#                              Gestion de projet :                           #
#             Group n°5 : Protein-Protein Interaction Network                #
#                                                                            #
# Coordinator : Emmanuelle Becker                                            #
# https://github.com/isDuke/Biological-Networks-Project-in-Python.git        #
#----------------------------------------------------------------------------#
"""
Configuration file read by pytest before the tests of this folder.

It adds the scripts/ folder to the import path, so that the tests can
import read_graph and interactome from any folder, for example with:
    pytest -v
run from the root of the project.
"""

import os
import sys

SCRIPT_DIR_STR = os.path.join(os.path.dirname(os.path.abspath(__file__)),
                              "..", "scripts")
sys.path.insert(0, os.path.abspath(SCRIPT_DIR_STR))
