# Poisson equation for dipole
# Author: Homero Reyes
# Date: 2025-10-01

from 	scipy.optimize 	import curve_fit
from 	matplotlib 		import pyplot 	as plt 
import 	numpy 							as np
import 	subprocess
import 	argparse
import 	time
#* Parameters ------
argparser 			= argparse.ArgumentParser(description='Oscillatory Motion')
argparser.add_argument('--part', type=str, default='1')
args 				= argparser.parse_args()
PART 				= args.part
DEBUG 				= True
GIF_FIG 			= False
if DEBUG:
	print(f'WARNING: This script requires ImageMagick to create the Equipotential.gif file.')
	print(f'WARNING: Creating the GIF file increases execution time.')
	print(f'GIF_FIG: {GIF_FIG}. Set GIF_FIG to True to create GIF file.')
	print(f'\nPart {PART} selected')

def Jacobi_solver(grid, R, q_plus, q_minus, iteration_steps, conv_threshold,GIF_FIG:bool=False,DEBUG:bool=True,alpha:float=1.0):
	start_jacobi_time 			= time.time()
	for indx,step in enumerate(range(iteration_steps)):
		grid_old 				= grid.copy()
		V_old 					= grid_old[:, :, 2]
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
				print(f'Equipotential lines plotted:   {number_of_lines}') if GIF_FIG and DEBUG else None
				break
		if (step == iteration_steps - 1) and not Delta_V < conv_threshold:
			if DEBUG:
				print(f'WARNING: Max iterations reached:        {iteration_steps} steps')
				print(f'WARNING: Max Delta_V after {step+1} steps:   {max_V_change:.2e}')
				print(f'WARNING: Convergence not reached. Returning non-converged grid')
	
	return grid, Delta_V, step+1

def SOM_solver(grid, R, q_plus, q_minus, iteration_steps, conv_threshold,GIF_FIG:bool=False,DEBUG:bool=True,alpha:float=1.0):
	start_jacobi_time 			= time.time()
	for indx,step in enumerate(range(iteration_steps)):
		max_V_change = 0.0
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
					V_ij_new 	= (V_up + V_down + V_left + V_right) / 4
					V_ij_plus_1 = alpha * (V_ij_new - V_ij) + V_ij
				grid[i, j, 2] 	= V_ij_plus_1
				Delta_V 		= abs(V_ij_plus_1 - V_ij)
				max_V_change 	= max(max_V_change, Delta_V)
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
			if max_V_change < conv_threshold:
				print(f'Converged after:               {step+1} steps') if DEBUG else None
				print(f'Delta_V after {step+1} steps:       {Delta_V:.2e}') if DEBUG else None
				print(f'Convergence time:              {time.time() - start_jacobi_time:.2f} s') if DEBUG else None
				print(f'Equipotential lines plotted:   {number_of_lines}') if GIF_FIG and DEBUG else None
				break
		if (step == iteration_steps - 1) and not (max_V_change >= conv_threshold):
			if DEBUG:
				print(f'WARNING: Max iterations reached:        {iteration_steps} steps')
				print(f'WARNING: Max Delta_V after {step+1} steps:   {max_V_change:.2e}')
				print(f'WARNING: Convergence not reached. Returning non-converged grid')
	
	return grid, max_V_change, step+1

def polynomial_fit(x, a, b, c):
	return a * x**2 + b * x + c

def initialize_grid(points_per_axis, Q_over_epsilon_0,charge_separation:float=0.6):
	charge_separation 	= 0.6
	grid_coordinates 	= np.zeros((len(points_per_axis), len(points_per_axis),4))
	center_coordinates 	= np.take(points_per_axis, points_per_axis.size // 2)
	index_right_to_center = np.argmin(np.abs(points_per_axis - (center_coordinates + charge_separation)))
	center_coordinates 	= [center_coordinates, center_coordinates]
	q_minus_coordinates = [center_coordinates[0], center_coordinates[1]]
	q_plus_coordinates 	= [points_per_axis[index_right_to_center], center_coordinates[1]]
	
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
	
	return grid_coordinates, center_coordinates, q_plus_coordinates, q_minus_coordinates

#* Constants
R 					= 10
iteration_steps 	= 100000
conv_threshold 		= 1e-6
epsilon_0 			= 8.854e-12
Q_over_epsilon_0 	= 1.0 
number_of_lines 	= 20
thresholds 			= [1,1e-1,1e-2,1e-3, 1e-4, 1e-5, 1e-6] if PART == '2' else [conv_threshold]
iter_needed 		= [] if PART == '2' else None

if PART in ['1','2']:
	delta_grid 			= 0.3
	grid_limit 			= R * 1.5
	points_per_axis 	= np.arange(-grid_limit, grid_limit, delta_grid)
	grid_coordinates, center_coordinates, q_plus_coordinates, q_minus_coordinates 	= initialize_grid(points_per_axis, Q_over_epsilon_0)
	if DEBUG:
		print(f'Grid initialized with shape:  {grid_coordinates.shape}')
		print(f'Grid points per axis:         {len(points_per_axis)}')
		print(f'Grid points:                  {grid_coordinates.shape[0] * grid_coordinates.shape[1]}')
		print(f'Charge location')
		print(f'\t+q: {[f"{float(x):.2f}" for x in q_plus_coordinates]}')
		print(f'\t-q: {[f"{float(x):.2f}" for x in q_minus_coordinates]}')
		print(f'\nLaunching algorithm for max {iteration_steps} iterations')
		method = 'Jacobi' if (PART == '1' or PART == '2') else 'SOM'
		print(f'Method:                        {method}\n')
		#? Figure to visualize initial coordinates
		plt.figure(1)
		plt.plot(q_plus_coordinates[0],q_plus_coordinates[1],'b',markersize=3,marker='o')
		plt.plot(q_minus_coordinates[0],q_minus_coordinates[1],'r',markersize=3,marker='o')
		plt.scatter(grid_coordinates[:,:,0], grid_coordinates[:,:,1], c=grid_coordinates[:,:,2], cmap='viridis', s=3)
		plt.xlim(-R*1.5, R*1.5)
		plt.ylim(-R*1.5, R*1.5)
		plt.savefig('Grid_Coordinates.pdf')
		plt.cla()
		plt.clf()
		plt.close()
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
	#* ==========================================================================================================
	if GIF_FIG:
		print(f'\nCreating equipotential.gif') if DEBUG else None
		frame_time 		= 0.1  				#. seconds per frame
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
	#* ==========================================================================================================
	if PART == '1':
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
		plt.title(f'Converged electric potential after {iterations_convergence} iterations')
		plt.savefig(f'Potential_iterations.pdf')
		plt.cla()
		plt.clf()
		plt.close()
		#? Figure of V(x,0)
		plt.figure(4).set_figwidth(4.5)
		potential_x_axis 		= Jacobi_coordinates[:, Jacobi_coordinates.shape[1]//2, 2]
		plt.plot(points_per_axis,potential_x_axis,marker='^',markersize=5, linestyle='dashed',linewidth=1.2,mec='black')
		plt.axhline(0,color='black',linewidth=0.8,alpha=1,linestyle='dotted')
		plt.xlim(-grid_limit, grid_limit)
		plt.xlabel('Distance to center', fontsize=12)
		plt.ylabel(r'$V(x)$', fontsize=12)
		plt.title('Electric potential on x-axis', fontsize=14)
		plt.tick_params(axis='both', direction='inout', length=6, right=True)
		plt.xticks(fontsize=10)
		plt.yticks(fontsize=10)
		plt.tight_layout()
		plt.savefig('Equipotential_Values.pdf')
		plt.cla()
		plt.clf()
		plt.close()
	#* ==========================================================================================================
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
#* ==========================================================================================================
elif PART == '3':
	grid_separations 	= [0.06,0.1,0.2,0.3,0.6]
	separations_string 	= ', '.join([f'{x:.2f}' for x in grid_separations])
	print(f'Calculating for grid point inter-separations: [{separations_string}]') if DEBUG else None
	print(f'Launching algorithm for max {iteration_steps} iterations\n') if DEBUG else None
	iter_needed		= {'Gpoints':[], 'Iterations_Jacobi':[], 'Iterations_SOM':[]}
	
	for sep_i,gs_i in enumerate(grid_separations):
		delta_grid 		= gs_i
		points_per_axis = np.arange(-R*1, R*1, delta_grid)
		grid_coordinates, center_coordinates, q_plus_coordinates, q_minus_coordinates 	= initialize_grid(points_per_axis, Q_over_epsilon_0)
		
		grid_points_i = grid_coordinates.shape[0] * grid_coordinates.shape[1]
		iter_needed['Gpoints'].append(grid_points_i)
		if DEBUG:
			print(f'Convergence threshold:        {conv_threshold:.1e}')
			print(f'Grid separation:              {gs_i:.2f}')
			print(f'Grid points per axis:         {grid_coordinates.shape[0]}')
			print(f'Grid initialized with shape:  {grid_coordinates.shape}')
			print(f'Grid points:                  {grid_points_i}')
			print(f'Charge location')
			print(f'\t+q: {[f"{float(x):.2f}" for x in q_plus_coordinates]}')
			print(f'\t-q: {[f"{float(x):.2f}" for x in q_minus_coordinates]}')
			print('. '*20)
			print(f'Method:                        Jacobi\n')
		# ? Run Euler-Cromer solver
		Jacobi_coordinates, Delta_V_Jacobi, iterations_convergence_Jacobi = Jacobi_solver(grid = grid_coordinates.copy(),
															R 				= R,
															q_plus 			= q_plus_coordinates,
															q_minus 		= q_minus_coordinates,
															iteration_steps = iteration_steps,
															conv_threshold 	= conv_threshold,
															GIF_FIG 		= False,
															DEBUG 			= DEBUG,)
		iter_needed['Iterations_Jacobi'].append(iterations_convergence_Jacobi)
		# ? Run SOM solver
		print('. '*20) if DEBUG else None
		print(f'Method:                        SOM\n') if DEBUG else None
		SOM_coordinates, Delta_V_SOM, iterations_convergence_SOM = SOM_solver(grid = grid_coordinates.copy(),
															R 				= R,
															q_plus 			= q_plus_coordinates,
															q_minus 		= q_minus_coordinates,
															iteration_steps = iteration_steps,
															conv_threshold 	= conv_threshold,
															GIF_FIG 		= GIF_FIG,
															DEBUG 			= DEBUG,
															alpha 			= 1.5)
		iter_needed['Iterations_SOM'].append(iterations_convergence_SOM)
		if DEBUG:
			print('-'*40)
			if sep_i == len(grid_separations) - 1:
				print('-'*40)
	
	# Values obtained running PART=='3':
	# iter_needed["Gpoints"] 				= [111556, 40000, 10000, 4489, 1156] 	# Grid points tested
	# iter_needed['Iterations_Jacobi'] 	= [100000, 47527, 13827, 6663, 1875] 	# Iterations Jacobi
	# iter_needed['Iterations_SOM'] 	 	= [43768,17697, 5055, 2410, 659] 		#I terations SOM
	if DEBUG:
		print(f'\nGrid points tested:           {iter_needed["Gpoints"]}')
		print(f'Iterations Jacobi:            {iter_needed["Iterations_Jacobi"]}')
		print(f'Iterations SOM:               {iter_needed["Iterations_SOM"]}')
	plt.figure(6).set_figwidth(4.5)
	#. Fit
	values_for_fit		= np.linspace(min(iter_needed['Gpoints']), max(iter_needed['Gpoints']), 100)
	#. Jacobi
	params_Jacobi, _ 	= curve_fit(polynomial_fit, iter_needed['Gpoints'], iter_needed['Iterations_Jacobi'])
	A_jac, B_jac, C_jac = params_Jacobi
	fit_convergence_J 	= polynomial_fit(values_for_fit, A_jac, B_jac, C_jac)
	plt.plot(values_for_fit, fit_convergence_J, color='g', alpha=0.45)
	#. SOM
	params_SOM, _ 		= curve_fit(polynomial_fit, iter_needed['Gpoints'], iter_needed['Iterations_SOM'])
	A_som, B_som, C_som = params_SOM
	fit_convergence_SOM = polynomial_fit(values_for_fit, A_som, B_som, C_som)
	plt.plot(values_for_fit, fit_convergence_SOM, color='r', alpha=0.45)
	plt.plot(iter_needed['Gpoints'], iter_needed['Iterations_Jacobi'], marker='^', markersize=6,linestyle='none',linewidth=1.2,label='Jacobi',mec='black')
	plt.plot(iter_needed['Gpoints'], iter_needed['Iterations_SOM'], marker='o', markersize=6,linestyle='none',linewidth=1.2,label='SOM',mec='black')

	plt.legend()
	plt.xlabel(r'Grid points [$N_{points}$]', fontsize=12)
	plt.ylabel(r'$N_{iter}$', fontsize=12)
	plt.title('Iterations for convergence', fontsize=14)
	plt.legend(frameon=True,framealpha=1,edgecolor='black',fontsize=10)
	plt.tick_params(axis='both', direction='inout', length=6, right=True)
	plt.xticks(fontsize=10)
	plt.yticks(fontsize=10)
	plt.tight_layout()
	plt.savefig('Iterations_vs_GridPoints.pdf')
