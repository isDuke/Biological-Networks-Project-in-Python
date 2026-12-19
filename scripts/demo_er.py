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
Question 4.1.2: build an Erdos-Renyi graph with p = 0.3 and print the
distribution of the degrees.

Run from the root of the project with:
    python3 scripts/demo_er.py
"""

import os

from interactome import Interactome

TOY_STR = os.path.join(os.path.dirname(os.path.abspath(__file__)),
                       "..", "data", "toy_example.txt")

inter_obj = Interactome(TOY_STR)
inter_obj.graph_er(0.3, 1000)

print("Proteins:", inter_obj.count_vertices())
print("Interactions:", inter_obj.count_edges())
print("Expected mean degree: 0.3 * 999 =", round(0.3 * 999, 1))
print("Mean degree:", round(inter_obj.get_ave_degree(), 1))

inter_obj.histogram_degree(250, 350)
