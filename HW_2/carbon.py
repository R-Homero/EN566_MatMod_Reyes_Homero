import numpy 				as np
import pandas 				as pd
import matplotlib.pyplot 	as plt
import argparse
import sys

argument_parser 		= argparse.ArgumentParser(description='Read arguments to plot half-life equation')
argument_parser.add_argument('--plot', type=str, action='store',default='100')
args_selected 			= argument_parser.parse_args()

#? Check if the timestep is list or not
if ',' in args_selected.plot:
	timesteps_selected 	= [int(t_i) for t_i in args_selected.plot.split(',')]
elif ' ' in args_selected.plot:
	timesteps_selected 	= [int(t_i) for t_i in args_selected.plot.split(' ')]
else:
	timesteps_selected 	= [int(args_selected.plot)]

#? Constants
total_time 				= 20000 	#. years
half_life 				= 5700 		#. years
initial_mass 			= 10e-12 	#. kg
N_A 					= 6.022e23 	#. Avogadro's number
C_atom_mass 			= 12.01 	#. g/mol
N_0_particles 			= (initial_mass * 1e3 * N_A) / C_atom_mass
markers 				= ['^','s','D','p']

#? Analytical solution
a_points 				= np.linspace(0,total_time,total_time)
N_t_analytical 			= N_0_particles * np.exp(np.log(1/2)*a_points/half_life)
plt.plot(a_points,N_t_analytical,linestyle='dotted',color='k',label='Analytical',linewidth=1.5)

#? Euler method for parsed timestep(s) 
for indx,step in enumerate(timesteps_selected):
	t_points 			= np.arange(0,total_time+step,step)
	#? Euler method 
	N_decay 			= []
	for t_i in t_points:
		if t_i == 0:
			N_t 		= N_0_particles
		N_t_plus_dt 	= N_t + (np.log(1/2)/half_life)*N_t*step
		N_decay.append(N_t_plus_dt)
		N_t 			= N_t_plus_dt

	plt.plot(t_points,N_decay,label=step)

#? Half-life lines for format plot 
for t_half_i in range(1,4):
	plt.axvline(t_half_i*half_life,color='r',linestyle='dashed',linewidth=1)
	plt.text(t_half_i*half_life+100, N_0_particles, f'${t_half_i}$' +'$\mathrm{T}_{1/2}$', color='r', fontsize=12, ha='left', va='center')

#? Format plot 
plt.legend(title='Step (years)',frameon=True,edgecolor='black',loc=[1.05,0.7])
plt.xlabel('Time [years]',fontsize=15)
plt.ylabel('Decay [# of particles]',fontsize=15)
plt.title('$^{14}_{02}\mathrm{C}$ decay over time',fontsize=15)
plt.xlim(0,total_time)
plt.tick_params(axis='both', direction='inout', length=6,top=True, right=True)
plt.tight_layout()
plt.savefig('Carbon_decay.pdf')
plt.close()