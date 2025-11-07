# Ising numerical solver
# Author: Homero Reyes
# Date: 2025-10-30

import numpy as np
import matplotlib.pyplot as plt
import random
import time
import subprocess

DEBUG 	= True
GIF_FIG = False
PART 	= 1

#* Parameters
J	 		= 1.5 	#. Interaction strength
seed 		= 42	#. Random seed
eq_steps 	= 1000  #. Equilibration steps
mc_steps 	= 1000  #. Monte Carlo steps
temp_steps 	= 15	#. Temperature steps
temp_range 	= np.linspace(1,7,temp_steps)
Tc 			= 2*J / np.log(1 + np.sqrt(2))  #. Critical temperature
random.seed(seed)
if PART == 1:
	lattice_size = [50]
elif PART == 2:
	lattice_size = [5,10,20,30,40,50]

def create_grid(lattice_size):
	#. Spin up 	+1
	#. Spin down -1 
	grid = np.zeros((lattice_size,lattice_size), dtype=int)
	for x_i in range(lattice_size):
		for y_i in range(lattice_size):
			grid[x_i][y_i] = random.choice([-1, 1])
	return grid

def get_nearest_neighbors(x, y, lattice_size):
	#. Periodic boundary conditions
	xp1 		= 0 if x+1 == lattice_size else x+1
	xm1 		= lattice_size - 1 if x-1 < 0 else x-1
	yp1 		= 0 if y+1 == lattice_size else y+1
	ym1 		= lattice_size - 1 if y-1 < 0 else y-1
	neighbors 	= [(xp1, y), (xm1, y), (x, yp1), (x, ym1)]
	return neighbors

def get_hamiltonian(grid, J):
	lattice_size 	= grid.shape[0]
	H 				= 0
	for x in range(lattice_size):
		for y in range(lattice_size):
			S_i 	= grid[x][y]
			neighbors_site = get_nearest_neighbors(x, y, lattice_size)
			for n_i in neighbors_site:
				nx, ny = n_i
				S_j = grid[nx][ny]
				h_i = -J * S_i * S_j
				H += h_i
	H /= 4
	return H

def calculate_montecarlo_step(grid, J, T):
	lattice_size = grid.shape[0]
	for _ in range(lattice_size * lattice_size):
		x 	= random.randint(0, lattice_size - 1)
		y 	= random.randint(0, lattice_size - 1)
		S_i = grid[x][y]
		neighbors_site = get_nearest_neighbors(x, y, lattice_size)
		dE 	= 0
		for n_i in neighbors_site:
			nx, ny = n_i
			S_j = grid[nx][ny]
			dE += 2 * J * S_i * S_j
		if dE < 0:
			grid[x][y] *= -1
		else:
			prob = np.exp(-dE / T)
			if random.random() < prob:
				grid[x][y] *= -1
	return grid

def get_energy(grid, J):
	H 				= get_hamiltonian(grid, J)
	return H

def get_magnetization(grid):
	magnetization = np.sum(grid)
	return magnetization

def ising_model_solver(lattice_size, J, temp_range, eq_steps, mc_steps,figures=False):
	grid_initial 		= create_grid(lattice_size)
	initial_H 			= get_hamiltonian(grid_initial, J)
	magnetization_data 	= []
	energy_data 		= []
	specific_heat_data 	= []
	N_grid 				= lattice_size * lattice_size
	if figures:
		#. Plot initial configuration 
		plt.imshow(grid_initial, cmap='coolwarm', interpolation='nearest')
		plt.title(f'T={temp_range[-1]}, Step=0')
		plt.xlabel(' ')
		plt.ylabel(' ')
		plt.xticks([])
		plt.yticks([])
		plt.savefig('Spin_config_0.pdf')
	if DEBUG:
		print(f"Starting Ising Model solver\n") 
	for indx,t_i in enumerate(temp_range):
		print(f'Temperature: {t_i:.3f} ({indx+1} of {temp_steps})') if DEBUG else None
		magnet_system 	= 0
		energy_spin 	= 0
		energy_heat_c 	= 0
		grid 			= grid_initial.copy()
		for step in range(eq_steps):
			grid 		= calculate_montecarlo_step(grid, J, t_i)
		print(f'Equilibration done') if DEBUG else None
		for step in range(mc_steps):
			grid 		= calculate_montecarlo_step(grid, J, t_i)
			m_i 		= get_magnetization(grid)
			e_i 		= get_energy(grid, J)
			c_i 		= e_i**2
			magnet_system 	+= m_i
			energy_spin 	+= e_i
			energy_heat_c 	+= c_i
			if figures:
				if step % (mc_steps // 100) == 0:
					plt.imshow(grid, cmap='coolwarm', interpolation='nearest')
					plt.title(f'T={t_i:.2f}, Step={step}')
					plt.xlabel(' ')
					plt.ylabel(' ')
					plt.xticks([])
					plt.yticks([])
					plt.savefig(f'Spin_config_{step+1}.pdf')
					plt.cla()
					plt.clf()
					plt.close()
		magnet_average 	= magnet_system / (mc_steps * lattice_size * lattice_size)
		#. Specific heat capacity per spin
		energy_average 		= energy_spin / mc_steps 	#. <E>
		energy_mean_squared = energy_heat_c / mc_steps 	#. <E^2>
		# specific_heat 		= ( energy_mean_squared - (energy_average**2)/(lattice_size * lattice_size) ) / (t_i**2)
		energy_difference 	= (energy_mean_squared - energy_average**2)/N_grid #.divided by N_grid to get energy per spin
		specific_heat_check = energy_difference / (t_i**2)
		#. Save data 
		magnetization_data.append(magnet_average)
		energy_data.append(energy_average)
		specific_heat_data.append(specific_heat)
		if DEBUG:
			print(f'Monte Carlo steps done')
			print('-'*30)
	return magnetization_data, energy_data, specific_heat_data, grid

if DEBUG:
	print(f'\nRunning Part {PART}\n')
	print(f'Temp range:          [{temp_range[0]}, {temp_range[-1]}] with {temp_steps} steps')
	print(f'Equilibration steps: {eq_steps}')
	print(f'Monte Carlo steps:   {mc_steps}\n')
start_time 			= time.time()
for l_i in lattice_size:
	magnetization, energy, C_heat, grid_final = ising_model_solver(lattice_size = l_i,
															J 			= J,
															temp_range 	= temp_range,
															eq_steps 	= eq_steps,
															mc_steps 	= mc_steps,
															figures		= False)
total_time = time.time() - start_time
total_time_sec = total_time
total_time_min = int((total_time_sec % 3600) // 60)
total_time_sec = total_time_sec // 60
print(f'\nTotal wall time: {total_time_min:02}:{total_time_sec:05.2f} (min:sec)') if DEBUG else None
if PART ==1:
	np.save('Magnetization_data.npy', np.array(magnetization))
	slopes = np.diff(magnetization) / np.diff(temp_range)
	Tc_index = np.argmax(np.abs(slopes))
	print(f'Critical Temperature (theoretical): {Tc:.2f}')
	print(f'Critical Temperature (estimated):   {temp_range[Tc_index]:.2f}')
	#. Plot Magnetization vs Temperature
	plt.figure(1).set_figwidth(4.5)
	plt.plot(temp_range, magnetization, marker='^', linewidth=0.9, linestyle='dashed', mec='black', markersize=7, color='C1',zorder=3)
	plt.axvline(x=Tc, color='C0', linestyle='dashed', label=f'{Tc:.2f}',linewidth=1.3)
	plt.axvline(x=temp_range[Tc_index], color='g', linestyle='dashed', label=f'{temp_range[Tc_index]:.2f}',linewidth=1.3)
	plt.legend(title='T$_c$',frameon=False, fontsize=10)
	plt.xlim([temp_range[0]-0.1, temp_range[-1]+0.1])
	plt.ylim(min(magnetization)-0.04, 1.05)
	plt.tick_params(axis='both', direction='inout', length=6, right=True)
	plt.title('2D Ising model', fontsize=14)
	plt.xlabel('Temperature', fontsize=14)
	plt.ylabel('Magnetization', fontsize=14)
	plt.tight_layout()
	plt.savefig('Magnetization_vs_Temperature.pdf')
	plt.cla()
	plt.clf()
	plt.close()
	if GIF_FIG:
		print(f'\nIsing_model.gif')
		frame_time 		= 0.3  				#. seconds per frame
		frame_time_ms 	= frame_time * 100  #. seconds to milliseconds
		plot_suffix     = 'Spin_config_'
		gif_name 		= 'Ising_model'
		start_time_gif	= time.time()
		sorted_file 	= f"printf '%s\n' {plot_suffix}*.pdf | sort -V > sorted_figures.txt"
		string_gif 		= f'magick -density 200 -delay {frame_time_ms} -loop 0 @sorted_figures.txt -colors 256 {gif_name}.gif'
		print(f'Time per frame in GIF:         {frame_time} s')
		subprocess.run(sorted_file, shell=True)
		subprocess.run(string_gif, shell=True)
		print(f'GIF created in:                {time.time() - start_time_gif:.2f} s')
		print(f'Removing {plot_suffix}*.pdf and sorted_figures.txt')
		subprocess.run(f'rm *{plot_suffix}*.pdf sorted_figures.txt', shell=True)

if PART ==2:
	np.save('Energy_data.npy', np.array(energy))
	np.save('Specific_heat_data.npy', np.array(C_heat))
	c_max = max(C_heat)
	N = lattice_size[0]**2
	print(f'C_max:   {c_max:.4f}')
	print(f'N:       {N}')
	print(f'C_max/N: {c_max/N:.4f}')
	print(f'log(n): {np.log(N):.4f}')
	print(f'Difference: {(c_max/N)/np.log(N):.4f}')
	plt.figure(2).set_figwidth(4.5)
	plt.plot(temp_range, C_heat, marker='s', linewidth=0.9, linestyle='dashed', mec='black', markersize=7, color='C1',zorder=3)	
	plt.xlim([temp_range[0]-0.1, temp_range[-1]+0.1])
	plt.tick_params(axis='both', direction='inout', length=6, right=True)
	plt.title('$C$ vs Temperature', fontsize=14)
	plt.xlabel('Temperature', fontsize=14)
	plt.ylabel('Specific heat capacity', fontsize=14)
	plt.tight_layout()
	plt.savefig('Specific_heat_vs_Temperature.pdf')
	plt.cla()
	plt.clf()
	plt.close()