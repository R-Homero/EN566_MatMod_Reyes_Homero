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
total_time 	= 200 		#. seconds
dt 			= 1 		#. seconds
cases 			= ['ideal', 'smooth drag', 'dimple drag', 'dimple drag and spin']
C_coefficient 	= {'ideal':0, 'smooth drag':0.5, 'dimple drag':{'14':0.5, '14.1':7}}

time = np.arange(0,total_time+dt,dt)