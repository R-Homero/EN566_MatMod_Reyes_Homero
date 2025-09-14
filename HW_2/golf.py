import numpy 				as np
import pandas 				as pd
import matplotlib.pyplot 	as plt
import argparse
import sys

argument_parser = argparse.ArgumentParser(description='Obtain angle to calculate trajectory')
argument_parser.add_argument('--plot', type=str, action='store',default='45')
args_selected 	= argument_parser.parse_args()

#? Read angle(s) 
if ',' in args_selected.plot:
	angles 	= [int(a_i) for a_i in args_selected.plot.split(',')]
elif ' ' in args_selected.plot:
	angles 	= [int(a_i) for a_i in args_selected.plot.split(' ')]
else:
	angles 	= [int(args_selected.plot)]

#? Constants 
g 			= 9.81 		#. m/s2
mass 		= 46 		#. grams
v_initial 	= 70 		#. m/s
air_density = 1.29 		#. kg/m3
a_frontal 	= 0.0014 	#. m2