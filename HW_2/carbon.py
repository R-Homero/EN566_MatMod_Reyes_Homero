import numpy 				as np
import pandas 				as pd
import matplotlib.pyplot 	as plt
import argparse
import sys

argument_parser = argparse.ArgumentParser(description='Read arguments to plot half-life equation')
argument_parser.add_argument('--plot', type=int, action='store',default=100)
args_selected 	= argument_parser.parse_args()

total_time 		= 20000 	#. years
half_life 		= 5700 		#. years
initial_mass 	= 10e-12 	#. kg
N_A 			= 6.022e23 	#. Avogadro's number
C_atom_mass 	= 12.01 				#. g/mol
time_step 		= args_selected.plot 	#. years

N_0_particles 	= (initial_mass * 1e3 * N_A) / C_atom_mass
t_points 		= np.arange(0,total_time,1/time_step)

N_decay = []
for t_i in t_points:
	if t_i == 0:
		N_t = N_0_particles
	N_t_plus_dt = N_t - (0.693/half_life)*N_t*t_i
	N_decay.append(N_t_plus_dt)
	N_t = N_t_plus_dt
