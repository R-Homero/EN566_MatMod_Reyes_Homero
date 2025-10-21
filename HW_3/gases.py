import numpy as np
import matplotlib.pyplot as plt
import random
import subprocess
import time
import 	argparse
#* Parameters ------
argparser 			= argparse.ArgumentParser(description='Oscillatory Motion')
argparser.add_argument('--part', type=str, default='1')
args 				= argparser.parse_args()
DEBUG 	= True
GIF_FIG = False
PART 	= args.part
def grid_plot(grid,name,overwrite_name='',title='Gas Distribution'):
	x_dimension, y_dimension, _ = grid.shape	
	x_values 	= grid[:,:,1].flatten()
	y_values 	= grid[:,:,2].flatten()
	type_values = grid[:,:,0].flatten()
	colors 		= ['b' if t == 1 else 'r' if t == 2 else 'white' for t in type_values]
	plt.figure(1)
	plt.scatter(x_values, y_values, color=colors, s=10)
	plt.xlim(-0.5, x_dimension-0.5)
	plt.ylim(-0.5, y_dimension-0.5)
	plt.xlabel('X-axis')
	plt.ylabel('Y-axis')
	plt.title(title)
	if overwrite_name != '':
		plt.savefig(f'{overwrite_name}{name}.pdf')
	else:
		plt.savefig(f'gass_diff_{name}.pdf')
	plt.cla()
	plt.clf()
	plt.close()

def neighbors(particle, grid):
	type_p = particle[0]
	grid_len_x, grid_len_y, _ = grid.shape
	if particle[2] == grid_len_y-1:
		#? Dummy x- and y-coordinates for boundary conditions
		#? what's important is that n_up[0] = 1 (occupied)
		n_up 		=  [int(40), int(particle[1]), int(particle[2])]
		n_down 		=  grid[int(particle[1]), int(particle[2]-1)]
	elif particle[2] == 0:
		#? Dummy x- and y-coordinates for boundary conditions
		n_up 		=  grid[int(particle[1]), (int(particle[2])+1)]
		n_down 		=  [int(50), int(particle[1]), int(particle[2])]
	else:
		n_up 		=  grid[int(particle[1]), (int(particle[2])+1)]
		n_down 		=  grid[int(particle[1]), (int(particle[2])-1)]
	if particle[1] == grid_len_x-1:
		#? Dummy x- and y-coordinates for boundary conditions
		n_right 	=  [int(30), int(particle[1]), int(particle[2])]
		n_left 		=  grid[(int(particle[1])-1), int(particle[2])]
	elif particle[1] == 0:
		#? Dummy x- and y-coordinates for boundary conditions
		n_right 	=  grid[(int(particle[1])+1), int(particle[2])]
		n_left 		=  [int(20), int(particle[1]), int(particle[2])]
	else:
		n_right 	=  grid[(int(particle[1])+1), int(particle[2])]
		n_left 		=  grid[(int(particle[1])-1), int(particle[2])]
	neighbors 	= [n_up, n_down, n_right, n_left]

	# if type_p == 1:
	# 	if particle[1] == grid_len_x-1:
	# 		#? Dummy x- and y-coordinates for boundary conditions
	# 		n_right 	=  [int(30), int(particle[1]), int(particle[2])]
		
	# 	else:
	# 		n_right 	=  grid[(int(particle[1])+1), int(particle[2])]
	# 	neighbors 	= [n_up, n_down, n_right]
	# elif type_p == 2:
	# 	if particle[1] == 0:
	# 		#? Dummy x- and y-coordinates for boundary conditions
	# 		n_left 		=  [int(20), int(particle[1]), int(particle[2])]
	# 	else:
	# 		n_left 		=  grid[(int(particle[1])-1), int(particle[2])]
	# 	neighbors 	= [n_up, n_down, n_left]
	empty_neighbors = any(n[0] == 0 for n in neighbors)
	neighbor_ocup 	= [n[0] for n in neighbors]
	
	return neighbors, empty_neighbors, neighbor_ocup

def gas_diffusion(grid,timesteps,figures,divisor,DEBUG,GIF_FIG,PART):
	if PART == '2':
		densities_A_total = np.zeros((timesteps//divisor,x_dimension))
		densities_B_total = np.zeros((timesteps//divisor,x_dimension))
		iters = 1 
	elif PART == '3':
		iters = 10
		densities_A_total = np.zeros((iters,timesteps//divisor,x_dimension))
		densities_B_total = np.zeros((iters,timesteps//divisor,x_dimension))
	
	for iter_i in range(iters):
		print(f'Iteration: {iter_i}') if DEBUG else None
		grid_iter = grid.copy()
		for t_i in range(timesteps):
			occupied_sites = grid_iter[np.where(grid_iter[:,:,0] != 0)]
			r_i 		= random.randint(0, len(occupied_sites)-1)
			particle 	= occupied_sites[r_i]
			particle_new = particle.copy()
			neighbors_p, empty_sites, ocup_sites = neighbors(particle, grid_iter)
			if empty_sites:
				r_direction = random.randint(1, 4)
				# r_direction = random.randint(1, 3)
				jump_dir = ocup_sites[r_direction - 1]
				if jump_dir != 0:
					continue
				else:
					if r_direction == 1:
						#? Move up 
						particle_new[2] += 1
					elif r_direction == 2:
						#? Move down 
						particle_new[2] -= 1
					elif r_direction == 3:
						#? Move right
						particle_new[1] += 1
					elif r_direction == 4:
						#? Move left
						particle_new[1] -= 1
						# #? Move right/left
						# if particle_new[0] == 1:
						# 	particle_new[1] += 1
						# elif particle_new[0] == 2:
						# 	particle_new[1] -= 1
					#* Update grid
					if grid_iter[int(particle_new[1]), int(particle_new[2]), 0] == 0:
						grid_iter[int(particle[1]), int(particle[2])] = [0,particle[1], particle[2]]
						grid_iter[int(particle_new[1]), int(particle_new[2])] = particle_new
			if figures:
				if t_i % 10000 == 0 and t_i < 300000:
					grid_plot(grid_iter,name=t_i+1,overwrite_name='diffusion_time_',title=f'Gas Diffusion at t={t_i+1}')
			if t_i % divisor == 0:
				density_type_A, density_type_B = [], []
				for x_i in range(x_dimension):
					n_a = np.sum(grid_iter[x_i,:,0] == 1) / y_dimension
					n_b = np.sum(grid_iter[x_i,:,0] == 2) / y_dimension
					density_type_A.append(n_a)
					density_type_B.append(n_b)
					if PART == '2':
						densities_A_total[int(t_i/divisor), x_i] = n_a
						densities_B_total[int(t_i/divisor), x_i] = n_b
					elif PART == '3':
						densities_A_total[iter_i, int(t_i/divisor), x_i] += n_a / iters
						densities_B_total[iter_i, int(t_i/divisor), x_i] += n_b / iters
			if t_i % 5000 == 0:
				print(f"Status: {t_i/timesteps*100:.2f}% completed.", end='\r') if DEBUG else None
				if f"{t_i/timesteps*100:.2f}" == '99.50':
					print(f"Status: 100.00% completed.") if DEBUG else None
				if GIF_FIG:
					grid_plot(grid_iter,name=t_i+1)
		if DEBUG:
			print('')
			print('-' * 25)
	return densities_A_total, densities_B_total

def density_plot(na, nb, timesteps, divisor_t, x_dimension,title='Linear population densities'):
	plt.figure(2)
	plt.subplot(1,2,1)
	for i in range(int(timesteps/divisor_t,)):
		plt.plot(range(x_dimension), na[i],linewidth=1)
	plt.xlabel('$n_A(x)$',fontsize=12)
	plt.ylabel('Density',fontsize=12)
	plt.xlim(0, x_dimension)
	plt.ylim(0, 1.02)
	plt.tick_params(axis='both', direction='inout', length=6,top=False, right=True,labelsize=12)
	#. ...........................
	plt.subplot(1,2,2)
	for i in range(int(timesteps/divisor_t,)):
		plt.plot(range(x_dimension), nb[i],linewidth=1,label=f'{i*divisor_t:.1e}')
	plt.xlabel('$n_B(x)$',fontsize=12)
	plt.ylabel('')
	plt.xlim(0, x_dimension)
	plt.ylim(0, 1.02)
	plt.tick_params(axis='both', direction='inout', length=6,top=False, right=True,labelsize=12)
	plt.yticks(color='none')
	plt.figure(2)
	plt.subplots_adjust(wspace=0.1, hspace=0)
	plt.figure(2).set_figwidth(6.5)
	plt.suptitle(title,fontsize=14)
	plt.legend(loc='upper right', title='Timestep', bbox_to_anchor=(1.75, 1),frameon=True, edgecolor='black', framealpha=1)
	plt.tight_layout()
	plt.savefig('gasses_density.pdf')
	plt.cla()
	plt.clf()
	plt.close()

x_dimension = 60
y_dimension = 40
timesteps 	= int(1e6)
seed 		= 12 #time.time()
grid 		= np.zeros((x_dimension, y_dimension,3))
divisor_t 	= 200000
random.seed(seed)
#? Initial grid definition 
start_total = time.time()
for x_i in range(x_dimension):
	for y_i in range(y_dimension):
		if x_i <= 20:
			grid[x_i,y_i] = [1,x_i,y_i]
		elif x_i >= 40:
			grid[x_i,y_i] = [2, x_i, y_i]
		else:
			grid[x_i,y_i] = [0,x_i,y_i]
grid_plot(grid,name='1')
if DEBUG:
	print(f"Seed:                          {seed}")
	print(f"Number of points in grid:      {x_dimension * y_dimension}")
	print(f"Number of particles:           {np.sum(grid[:,:,0] != 0)}")
	print(f"Number of timesteps:           {timesteps}\n")
#? Particle diffusion jumps 
if PART == '1':
	GIF_FIG = True
	na, nb = gas_diffusion(grid,timesteps,figures=False,divisor=divisor_t,DEBUG=DEBUG,GIF_FIG=GIF_FIG,PART=PART)
elif PART == '2':
	na, nb = gas_diffusion(grid,timesteps,figures=True,divisor=divisor_t,DEBUG=DEBUG,GIF_FIG=GIF_FIG,PART=PART)
	density_plot(na 		= na, 
				nb 			= nb, 
				timesteps 	= timesteps, 
				divisor_t 	= divisor_t, 
				x_dimension = x_dimension)
elif PART == '3':
	na, nb = gas_diffusion(grid,timesteps,figures=False,divisor=divisor_t,DEBUG=DEBUG,GIF_FIG=GIF_FIG,PART=PART)
	average_density_na = np.mean(na, axis=0)
	average_density_nb = np.mean(nb, axis=0)
	density_plot(na 		= average_density_na, 
				nb 			= average_density_nb, 
				timesteps 	= timesteps, 
				divisor_t 	= divisor_t, 
				x_dimension = x_dimension,
				title 		= 'Average Linear population densities over 100 iterations')

#? Create GIF option
if GIF_FIG:
	frame_time 		= 0.3  				#. seconds per frame
	frame_time_ms 	= frame_time * 100  #. seconds to milliseconds
	plot_suffix     = 'gass_diff'
	gif_name 		= 'Diff_gasses'
	start_time_gif	= time.time()
	sorted_file 	= f"printf '%s\n' {plot_suffix}*.pdf | sort -V > sorted_figures.txt"
	string_gif 		= f'magick -density 200 -delay {frame_time_ms} -loop 0 @sorted_figures.txt -colors 256 {gif_name}.gif'
	if DEBUG:
		print(f'\n\nCreating {gif_name}.gif')
		print(f'Time per frame in GIF:         {frame_time} s')
	subprocess.run(sorted_file, shell=True)
	subprocess.run(string_gif, shell=True)
	if DEBUG:
		print(f'GIF created in:                {time.time() - start_time_gif:.2f} s')
		print(f'Removing figure files')
	subprocess.run(f'rm *{plot_suffix}*.pdf sorted_figures.txt', shell=True)

end_total = time.time()
print(f'Total simulation time:         {end_total - start_total:.2f} s') if DEBUG else None