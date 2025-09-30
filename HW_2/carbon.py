import numpy 				as np
import matplotlib.pyplot 	as plt
import argparse
import sys

def percentage_error(true_value, measured_value):
	return np.abs((measured_value-true_value) / true_value) * 100

argument_parser 		= argparse.ArgumentParser(description='Read arguments to plot half-life equation')
argument_parser.add_argument('--plot', type=str, action='store',default='100')
args_selected 			= argument_parser.parse_args()

#? Enable debug mode 
DEBUG = False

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
initial_mass 			= 1e-12 	#. kg
N_A 					= 6.022e23 	#. Avogadro's number
C_atom_mass 			= 14.003 	#. g/mol
N_0_particles 			= (initial_mass * 1e3 * N_A) / C_atom_mass
print(f'Initial number of particles: {N_0_particles:.5e} particles')
second_derivative_numeric = 0.5 * ( (np.log(1/2)/half_life)**2 ) * N_0_particles * np.exp(2*np.log(1/2)/half_life) * timesteps_selected[0]**2
print(f'Truncated error: {second_derivative_numeric:.5e}')
markers 				= ['^','s','D','p']

#? Analytical solution
a_points 				= np.arange(0,total_time+1,1)
N_t_analytical 			= N_0_particles * np.exp(np.log(1/2)*a_points/half_life)
A_analytical 			= -(np.log(1/2)/half_life) * N_t_analytical

concentration_2_halves = N_t_analytical[2*half_life]
print(f'Concentration at 2 half-lives: {concentration_2_halves:.5e} particles')
print(f'Expected error: {(second_derivative_numeric/concentration_2_halves)*100:.3f} %')

plt.figure(1)
plt.plot(a_points,N_t_analytical,linestyle='solid',color='k',label='Analytical',linewidth=1.5)
plt.figure(2)
plt.plot(a_points,A_analytical,linestyle='solid',color='k',label='Analytical',linewidth=1.5)

#? Euler method for parsed timestep(s)
decay_data = {} 
for indx,step in enumerate(timesteps_selected):
	t_points 			= np.arange(0,total_time+step,step)
	index_1_half_life 	= np.abs(t_points - half_life).argmin()
	index_2_half_life 	= np.abs(t_points - 2*half_life).argmin()
	index_3_half_life 	= np.abs(t_points - 3*half_life).argmin()
	if DEBUG:
		print(f'Timestep: {step} years')
		print(f'1 half-life index: {index_1_half_life}')
		print(f'2 half-life index: {index_2_half_life}')
		print(f'3 half-life index: {index_3_half_life}\n')
	#? Euler method 
	N_decay 			= []
	for t_i in t_points:
		if t_i == 0:
			N_t 		= N_0_particles
			N_decay.append(N_t)
		N_t_plus_dt 	= N_t + (np.log(1/2)/half_life)*N_t*step
		N_decay.append(N_t_plus_dt)
		N_t 			= N_t_plus_dt

	space = 50 if step < 100 else 10 if step < 500 else 1
	plt.figure(1)
	plt.plot(t_points[::space], np.array(N_decay[:-1])[::space], marker=markers[indx], markersize=6, linestyle='dotted', markeredgecolor='black',label=step)
	#? Radioactive decay to radiactive activity 
	N_difference = -np.ediff1d(N_decay)
	N_difference /= step
	N_decay = N_difference
	if DEBUG:
		print(f'Initial A: {N_decay[0]:.5f} particles')
		print(f'N @ 1 half-life: {N_decay[index_1_half_life]:.5f} particles')
		print(f'N @ 2 half-life: {N_decay[index_2_half_life]:.5f} particles')
		print(f'N @ 3 half-life: {N_decay[index_3_half_life]:.5f} particles\n')
		print(f'Exact A @ 1 half-life: {A_analytical[half_life]} particles')
		print(f'Exact A @ 1 half-life: {A_analytical[half_life]} particles')
		print(f'Exact A @ 2 half-life: {A_analytical[2*half_life]} particles')
		print(f'Exact A @ 3 half-life: {A_analytical[3*half_life]} particles\n')
		print(f'N_num - N_analytical @ 1 half-life: {100*np.abs(N_decay[index_1_half_life]-A_analytical[half_life])/A_analytical[half_life]:.5f} %')
		print(f'N_num - N_analytical @ 2 half-life: {100*np.abs(N_decay[index_2_half_life]-A_analytical[2*half_life])/A_analytical[2*half_life]:.5f} %')
		print(f'N_num - N_analytical @ 3 half-life: {100*np.abs(N_decay[index_3_half_life]-A_analytical[3*half_life])/A_analytical[3*half_life]:.5f} %\n')
	
	decay_data[step] = N_decay
	plt.figure(2)
	plt.plot(t_points[::space], N_difference[::space], marker=markers[indx], markersize=6, linestyle='dotted', markeredgecolor='black',label=step)

#? Half-life lines for format plot 
for key in decay_data.keys():
	data_decay_step = decay_data[key]
	print(f'Timestep: {key} years')
	for t_half_i in range(1,4):
		index_half_life 	= np.abs(np.array(t_points) - t_half_i*half_life).argmin()
		print(f'  Selected time index:     {index_half_life} (t = {t_points[index_half_life]} years)') if DEBUG else None
		print(f'  {t_half_i}*T_1/2:                 {t_half_i*half_life} years')
		print(f'  Analytical value:        {A_analytical[t_half_i*half_life]:.5f}') if DEBUG else None
		print(f'  Value calculated:        {data_decay_step[index_half_life]:.5f}') if DEBUG else None
		print(f'  Absolute Difference:     {abs(data_decay_step[index_half_life]-A_analytical[t_half_i*half_life]):.5f}') if DEBUG else None
		print(f'  % Difference at {t_half_i}*T_1/2: {percentage_error(measured_value=data_decay_step[index_half_life], true_value=A_analytical[t_half_i*half_life]):.5f}%')
		print('\n')
		#....................... 
		plt.figure(1)
		plt.axvline(t_half_i*half_life,color='r',linestyle='dashed',linewidth=1)
		plt.text(t_half_i*half_life+100, N_0_particles, f'${t_half_i}$' +'$\mathrm{T}_{1/2}$', color='r', fontsize=12, ha='left', va='center')
		#....................... 
		plt.figure(2)
		plt.axvline(t_half_i*half_life,color='r',linestyle='dashed',linewidth=1)
		plt.text(t_half_i*half_life+100, data_decay_step[0], f'${t_half_i}$' +'$\mathrm{T}_{1/2}$', color='r', fontsize=12, ha='left', va='center')
	print('-'*20)

#? Format plot 
plt.figure(1)
plt.legend(title='Step (years)',frameon=True,edgecolor='black',loc=[1.05,0.7])
plt.xlabel('Time [years]',fontsize=15)
plt.ylabel('Decay [# of particles]',fontsize=15)
plt.title('$^{14}_{02}\mathrm{C}$ decay over time',fontsize=15)
plt.xlim(0,total_time)
plt.tick_params(axis='both', direction='inout', length=6,top=True, right=True)
plt.tight_layout()
plt.savefig('Carbon_decay.pdf')
plt.close()
plt.figure(2)
plt.legend(title='Step (years)',frameon=True,edgecolor='black',loc=[1.05,0.7])
plt.xlabel('Time [years]',fontsize=15)
plt.ylabel('Activity',fontsize=15)
plt.title('$^{14}_{02}\mathrm{C}$ activity over time',fontsize=15)
plt.xlim(0,total_time)
plt.tick_params(axis='both', direction='inout', length=6,top=True, right=True)
plt.tight_layout()
plt.savefig('Carbon_activity.pdf')
plt.close()