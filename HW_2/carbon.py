import numpy 				as np
import pandas 				as pd
import matplotlib.pyplot 	as plt
import argparse
import sys

argument_parser = argparse.ArgumentParser(description='Read arguments to plot half-life equation')
argument_parser.add_argument('--plot', type=int, action='store',default=100)

total_time 		= 20000 	#. years
half_life 		= 5700 		#. years
initial_mass 	= 10e-12 	#. kg
N_A 			= 6.022e23 	#. Avogadro's number
C_atom_mass 	= 12.01 	#. g/mol