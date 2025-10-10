# Poisson equation for dipole
# Author: Homero Reyes
# Date: 2025-10-01

from 	matplotlib import pyplot 	as plt 
import 	numpy 						as np
import 	subprocess
import 	time

def Jacobi_solver(grid, R, q_plus, q_minus, iteration_steps, conv_threshold,GIF_FIG:bool=False,DEBUG:bool=True):
	start_jacobi_time 			= time.time()
	for indx,step in enumerate(range(iteration_steps)):
		grid_old 				= grid.copy()
		V_old 					= grid_old[:, :, 2]
		V_inside 				= V_old[grid_old[:, :, 3] < R]
		V_outside 				= V_old[grid_old[:, :, 3] >= R]
		positions_old_inside 	= grid_old[grid_old[:, :, 3] < R]
		for i in range(1,len(points_per_axis)-1):
			for j in range(1,len(points_per_axis)-1):
				x, y, V_ij, distance_to_center = grid[i, j]
				#. Boundary condition
				if distance_to_center >= R:
					V_ij_plus_1 = 0.0
				#. +q charge
				elif (x,y) 		== (q_minus[0], q_minus[1]):
					V_ij_plus_1 = -1.0
				#. -q charge
				elif (x,y) 		== (q_plus[0], q_plus[1]):
					V_ij_plus_1 = 1.0
				else:
					V_left   	= grid[i-1, j, 2]
					V_right 	= grid[i+1, j, 2]
					V_down 		= grid[i, j-1, 2]
					V_up		= grid[i, j+1, 2]
					V_ij_plus_1 = (V_up + V_down + V_left + V_right) / 4
					# print(f'V_old @ ({i},{j}): {V_ij:.4f}, V_new: {V_ij_plus_1:.4f}') if DEBUG and step % 500 == 0 else None
				grid[i, j, 2] = V_ij_plus_1
		#? Figure to visualize equipotential lines
		if GIF_FIG and ((step < 200 and step % 2 == 0) or (step > 200 and step % 50 == 0)):
			equipotentials 			= np.linspace(np.min(grid[:, :, 2]), np.max(grid[:, :, 2]), number_of_lines)
			plt.figure(2)
			plt.contour(grid[:, :, 0], grid[:, :, 1], grid[:, :, 2],
						levels 		= equipotentials,
						cmap 		= 'winter',
						linewidths 	= 1.1)
			plt.scatter(grid[:, :, 0], grid[:, :, 1], color='grey', s=1,alpha=0.3)
			plt.plot(q_minus[0], q_minus[1], 'ro', markersize=3, label='-q')
			plt.plot(q_plus[0], q_plus[1], 'bo', markersize=3, label='+q')
			plt.title(f'Dipole equipotentials. Step {step+1}')
			plt.tick_params(left=False, bottom=False, labelleft=False, labelbottom=False)
			plt.xlim(-R*1.5, R*1.5)
			plt.ylim(-R*1.5, R*1.5)
			plt.savefig(f'Equipotential_Lines_{step+1}.pdf')
			plt.cla()
			plt.clf()
			plt.close()
		#. Check convergence
		if step > 200:
			Delta_V = np.max(np.abs(grid[:, :, 2] - V_old))
			if Delta_V < conv_threshold:
				print(f'Converged after:               {step+1} steps') if DEBUG else None
				print(f'Delta_V after {step+1} steps:      {Delta_V:.2e}') if DEBUG else None
				print(f'Convergence time:              {time.time() - start_jacobi_time:.2f} s') if DEBUG else None
				break
	
	return grid, Delta_V, step+1

PART 				= '2'
DEBUG 				= True
GIF_FIG 			= False
#* Constants
charge_separation 	= 0.6
R 					= 10
iteration_steps 	= 100000
conv_threshold 		= 1e-6
delta_grid 			= 0.3
epsilon_0 			= 8.854e-12
Q_over_epsilon_0 	= 1.0 
number_of_lines 	= 20
points_per_axis 	= np.arange(-R*1.5, R*1.5, delta_grid)

# task: Fix grid_coordinates dimension
grid_coordinates 	= np.zeros((len(points_per_axis), len(points_per_axis),4))
center_coordinates 	= np.take(points_per_axis, points_per_axis.size // 2)
index_right_to_center = np.argmin(np.abs(points_per_axis - (center_coordinates + charge_separation)))
center_coordinates 	= [center_coordinates, center_coordinates]
q_minus_coordinates = [center_coordinates[0], center_coordinates[1]]
q_plus_coordinates 	= [points_per_axis[index_right_to_center], center_coordinates[1]]
q_plus_indices 		= np.argmin(np.abs(points_per_axis - q_plus_coordinates[0])), np.argmin(np.abs(points_per_axis - q_plus_coordinates[1]))
q_minus_indices 	= np.argmin(np.abs(points_per_axis - q_minus_coordinates[0])), np.argmin(np.abs(points_per_axis - q_minus_coordinates[1]))

print(f'WARNING: This script requires ImageMagick to create the Equipotential.gif file.')
print(f'WARNING: Creating the GIF file increases execution time.')
print(f'\nPart {PART} selected')
if DEBUG:
	print(f'Charge location')
	print(f'\t+q: {[f"{float(x):.2f}" for x in q_plus_coordinates]}')
	print(f'\t-q: {[f"{float(x):.2f}" for x in q_minus_coordinates]}')
	print(f'Grid points per axis:          {len(points_per_axis)}')

for i, x in enumerate(points_per_axis):
	for j, y in enumerate(points_per_axis):
		distance_to_center 		= np.sqrt((x - center_coordinates[0])**2 + (y - center_coordinates[1])**2)
		if (x,y) == (q_plus_coordinates[0], q_plus_coordinates[1]):
			V_value 			= Q_over_epsilon_0 / epsilon_0
		elif (x,y) 	== (q_minus_coordinates[0], q_minus_coordinates[1]):
			V_value 			= -Q_over_epsilon_0 / epsilon_0
		else:
			V_value 			= 0.0
		grid_coordinates[i, j] 	= (x, y, V_value, distance_to_center)
print(f'Grid initialized with shape:  {grid_coordinates.shape}') if DEBUG else None
if DEBUG:
	#? Figure to visualize initial coordinates 
	plt.figure(1)
	plt.plot(q_plus_coordinates[0],q_plus_coordinates[1],'b',markersize=3,marker='o')
	plt.plot(q_minus_coordinates[0],q_minus_coordinates[1],'r',markersize=3,marker='o')
	fig = plt.gcf()
	ax 	= fig.gca()
	plt.scatter(grid_coordinates[:,:,0], grid_coordinates[:,:,1], c=grid_coordinates[:,:,2], cmap='viridis', s=3)
	plt.xlim(-R*1.5, R*1.5)
	plt.ylim(-R*1.5, R*1.5)
	plt.savefig('Grid_Coordinates.pdf')
	plt.cla()
	plt.clf()
	plt.close()

thresholds 	= [1,1e-1,1e-2,1e-3, 1e-4, 1e-5, 1e-6] if PART == '2' else [conv_threshold]
iter_needed = [] if PART == '2' else None
if PART == '1' or PART == '2':
	if DEBUG:
		print(f'\nStarting Jacobi algorithm for max {iteration_steps} iterations')
	# ? Run Jacobi solver
	for ct_i in thresholds:
		grid_coordinates_original = grid_coordinates.copy()
		print(f'Convergence threshold:         {ct_i:.1e}') if DEBUG else None
		Jacobi_coordinates, Delta_V, iterations_convergence = Jacobi_solver(grid 	= grid_coordinates_original,
																	R 				= R,
																	q_plus 			= q_plus_coordinates,
																	q_minus 		= q_minus_coordinates,
																	iteration_steps = iteration_steps,
																	conv_threshold 	= ct_i,
																	GIF_FIG 		= GIF_FIG,
																	DEBUG 			= DEBUG)
		if PART == '2':
			iter_needed.append(iterations_convergence)
		print('-'*40) if DEBUG else None
	print(f'Equipotential lines plotted:   {number_of_lines}') if DEBUG else None
	if GIF_FIG:
		print(f'\nCreating equipotential.gif') if DEBUG else None
		frame_time 		= 0.5  				#. seconds per frame
		frame_time_ms 	= frame_time * 100  #. seconds to milliseconds
		start_time_gif	= time.time()
		sorted_file 	= "printf '%s\n' Equipotential_Lines_*.pdf | sort -V > sorted_figures.txt"
		string_gif 		= f'magick -density 200 -delay {frame_time_ms} -loop 0 @sorted_figures.txt -colors 256 Equipotential.gif'
		print(f'Time per frame in GIF:         {frame_time} s') if DEBUG else None
		subprocess.run(sorted_file, shell=True)
		subprocess.run(string_gif, shell=True)
		print(f'GIF created in:                {time.time() - start_time_gif:.2f} s') if DEBUG else None
		print(f'Removing Equipotential_Lines_*.pdf and sorted_figures.txt') if DEBUG else None
		subprocess.run('rm *Equipotential_Lines_*.pdf sorted_figures.txt', shell=True)

	if DEBUG and PART == '1':
		#? Figure to visualize coordinates when convergence is reached
		number_of_lines 		= 3000
		equipotentials 			= np.linspace(np.min(Jacobi_coordinates[:, :, 2]), np.max(Jacobi_coordinates[:, :, 2]), number_of_lines)
		colormap 				= 'viridis'
		plt.figure(3)
		plt.contour(Jacobi_coordinates[:, :, 0], Jacobi_coordinates[:, :, 1], Jacobi_coordinates[:, :, 2],
					levels 		= equipotentials[::1],
					cmap 		= colormap,
					linewidths 	= 1.1)
		plt.scatter(Jacobi_coordinates[:, :, 0], Jacobi_coordinates[:, :, 1], color='grey', s=1,alpha=0.25)
		plt.plot(q_minus_coordinates[0],q_minus_coordinates[1],marker='o',markersize=3,color='r',label='$-q$',linewidth=0)
		plt.plot(q_plus_coordinates[0],q_plus_coordinates[1],marker='o',markersize=3,color='b',label='$+q$',linewidth=0)
		plt.legend(fontsize=10,loc='upper right',framealpha=1,frameon=True,edgecolor='black')
		plt.tick_params(left=False, bottom=False, labelleft=False, labelbottom=False)
		plt.xlim(-R*1.05, R*1.05)
		plt.ylim(-R*1.05, R*1.05)
		plt.title(f'Potential after {iterations_convergence} iterations')
		plt.savefig(f'Potential_iterations.pdf')
		plt.cla()
		plt.clf()
		plt.close()
	if PART == '2':
		plt.figure(4).set_figwidth(4.5)
		plt.plot(thresholds, iter_needed, marker='^', markersize=5,linestyle='dashed',linewidth=1.2)
		plt.xscale('log')
		plt.yscale('log')
		plt.xlabel(r'Convergence threshold ($\epsilon$)', fontsize=12)
		plt.ylabel(r'$N_{iter}(\epsilon)$', fontsize=12)
		plt.title('Iterations for convergence', fontsize=14)
		plt.tick_params(axis='both', direction='inout', length=6, right=True)
		plt.xticks(fontsize=10)
		plt.yticks(fontsize=10)
		plt.tight_layout()
		plt.savefig('Iterations_vs_Threshold.pdf')
		plt.figure(5).set_figwidth(4.5)
		plt.plot(thresholds, iter_needed, marker='^', markersize=5,linestyle='dashed',linewidth=1.2)
		plt.xscale('log')
		plt.xlabel(r'Convergence threshold ($\epsilon$)', fontsize=12)
		plt.ylabel(r'$N_{iter}(\epsilon)$', fontsize=12)
		plt.title('Iterations for convergence', fontsize=14)
		plt.tick_params(axis='both', direction='inout', length=6, right=True)
		plt.xticks(fontsize=10)
		plt.yticks(fontsize=10)
		plt.tight_layout()
		plt.savefig('Iterations_vs_Threshold_1.pdf')