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
temp_steps 	= 30	#. Temperature steps
temp_range 	= np.linspace(1,7,temp_steps)
temp_range 	= np.linspace(1,7,10)
Tc 			= J / np.log(1 + np.sqrt(2))  #. Critical temperature
random.seed(seed)
if PART == 1:
	lattice_size = [50]
elif PART == 2:
	lattice_size = [5,10,20,30,40,50]
if DEBUG:
	print(f'\nRunning Part {PART}\n')
	print(f'Temp range:          [{temp_range[0]}, {temp_range[-1]}] with {temp_steps} steps')
	print(f'Equilibration steps: {eq_steps}')
	print(f'Monte Carlo steps:   {mc_steps}')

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

def get_energy_per_spin(grid, J):
	H 				= get_hamiltonian(grid, J)
	lattice_size 	= grid.shape[0]
	energy_per_spin = H / (lattice_size * lattice_size)
	return energy_per_spin

def get_magnetization(grid):
	magnetization = np.sum(grid)
	return magnetization

def ising_model_solver(lattice_size, J, temp_range, eq_steps, mc_steps,figures=False):
	grid_initial 		= create_grid(lattice_size)
	initial_H 			= get_hamiltonian(grid_initial, J)
	magnetization_data 	= []
	energy_data 		= []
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
		print(f'Temperature: {t_i:.3f} ({indx} of {temp_steps})') if DEBUG else None
		magnet_system 	= 0
		energy_spin 	= 0
		for step in range(eq_steps):
			grid 		= calculate_montecarlo_step(grid_initial, J, t_i)
		print(f'Equilibration done') if DEBUG else None
		for step in range(mc_steps):
			grid 		= calculate_montecarlo_step(grid, J, t_i)
			m_i 		= get_magnetization(grid)
			e_i 		= get_energy_per_spin(grid, J)
			magnet_system 	+= m_i
			energy_spin 	+= e_i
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
					exit()
		magnet_average 	= magnet_system / (mc_steps * lattice_size * lattice_size)
		energy_average 	= energy_spin / mc_steps
		magnetization_data.append(magnet_average)
		energy_data.append(energy_average)
		if DEBUG:
			print(f'Monte Carlo steps done')
			print('-'*30)
	return magnetization_data, energy_data, grid
