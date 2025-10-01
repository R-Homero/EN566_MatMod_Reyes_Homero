# Poisson equation for dipole
# Author: Homero Reyes
# Date: 2025-10-01

from 	matplotlib import pyplot 	as plt 
import 	numpy 						as np

DEBUG 				= True
#* Constants
charge_separation 	= 0.6
R 					= 10
iteration_steps 	= 10000
conv_threshold 		= 1e-1
delta_grid 			= 0.6
epsilon_0 			= 8.854e-12
Q_over_epsilon_0 	= 1.0 
points_per_axis 	= np.arange(-R*1.5, R*1.5, delta_grid)

grid_coordinates 	= np.zeros((len(points_per_axis), len(points_per_axis),4))
center_coordinates 	= np.take(points_per_axis, points_per_axis.size // 2)
center_coordinates 	= [center_coordinates, center_coordinates]
q_minus_coordinates = [center_coordinates[0], center_coordinates[1]]
q_plus_coordinates 	= [center_coordinates[0] + charge_separation, center_coordinates[1]]
q_plus_indices 		= np.argmin(np.abs(points_per_axis - q_plus_coordinates[0])), np.argmin(np.abs(points_per_axis - q_plus_coordinates[1]))
q_minus_indices 	= np.argmin(np.abs(points_per_axis - q_minus_coordinates[0])), np.argmin(np.abs(points_per_axis - q_minus_coordinates[1]))

print(f'Charge location')
print(f'\t+q: {[f"{float(x):.2f}" for x in q_plus_coordinates]}') if DEBUG else None
print(f'\t-q: {[f"{float(x):.2f}" for x in q_minus_coordinates]}') if DEBUG else None
print(f'Grid points per axis: {len(points_per_axis)}') if DEBUG else None

for i, x in enumerate(points_per_axis):
	for j, y in enumerate(points_per_axis):
		distance_to_center 	= np.sqrt((x - center_coordinates[0])**2 + (y - center_coordinates[1])**2)
		if distance_to_center < R:
			distance_to_q_plus 	= np.sqrt((x - q_plus_coordinates[0])**2 + (y - q_plus_coordinates[1])**2)
			distance_to_q_minus = np.sqrt((x - q_minus_coordinates[0])**2 + (y - q_minus_coordinates[1])**2)
			# v_plus 	= 1.0 / (4 * np.pi) * (Q_over_epsilon_0 / distance_to_q_plus)
			# v_minus = -1.0 / (4 * np.pi) * (Q_over_epsilon_0 / distance_to_q_minus)
			# V_value = v_plus + v_minus
			V_value = 0.0
		else:
			V_value = 0.0
		grid_coordinates[i, j] = (x, y, V_value, distance_to_center)
#? Figure to visualize coordinates 
plt.figure(1)
plt.Circle((0,0), R, color='r', fill=False)
plt.plot(q_plus_coordinates[0],q_plus_coordinates[1],'bo',markersize=3)
plt.plot(q_minus_coordinates[0],q_minus_coordinates[1],'ro',markersize=3)
fig = plt.gcf()
ax = fig.gca()
ax.add_patch(plt.Circle((0,0), R, color='r', fill=False, lw=2))
plt.scatter(grid_coordinates[:,:,0], grid_coordinates[:,:,1], c=grid_coordinates[:,:,2], cmap='viridis', s=1)
plt.xlim(-R*1.5, R*1.5)
plt.ylim(-R*1.5, R*1.5)
plt.savefig('Grid_Coordinates.pdf')
plt.cla()
plt.clf()
plt.close()

delta_V = 0.0
print(f'Jacobi algorithm for {iteration_steps} iterations') if DEBUG else None
print(f'Convergence threshold: {conv_threshold}') if DEBUG else None
for indx,step in enumerate(range(iteration_steps)):
	print(f'Iteration step: {step+1}/{iteration_steps}') if DEBUG and step % 500 == 0 else None
	grid_old 				= grid_coordinates.copy()
	V_old 					= grid_old[:, :, 2]
	V_inside 				= V_old[grid_old[:, :, 3] < R]
	V_outside 				= V_old[grid_old[:, :, 3] >= R]
	positions_old_inside 	= grid_old[grid_old[:, :, 3] < R]
	for i in range(len(points_per_axis)):
		for j in range(len(points_per_axis)):
			x, y, V_ij, distance_to_center = grid_coordinates[i, j]
			#. Boundary condition
			if distance_to_center >= R:
				V_ij_plus_1 = 0.0
			#. Charge positions
			# elif (x == center_coordinates[0]-charge_separation/2) and (y == center_coordinates[1]):
			# elif (x == 0) and (y == 0):
			# elif np.isclose(x, 0.0) and np.isclose(y, 0.0):
			elif x == q_minus_coordinates[0] and y == q_minus_coordinates[1]:
				V_ij_plus_1 = -1.0
				print(f'\t- q @ ({x:.1f},{y:.1e})') if DEBUG and step % 500 == 0 else None
				# print(f'Updating V at ({i},{j}): {V_ij:.4f} -> {V_ij_plus_1:.4f}') if DEBUG and step % 500 == 0 else None
				# exit()
			# elif (x == charge_separation) and (y == 0):
			elif x == q_plus_coordinates[0] and y == q_plus_coordinates[1]:
				V_ij_plus_1 = 1.0
				print(f'\t+ q @ ({x:1f},{y:.1f})') if DEBUG and step % 500 == 0 else None
				# exit()
				# print(f'Updating V at ({i},{j}): {V_ij:.4f} -> {V_ij_plus_1:.4f}') if DEBUG and step % 500 == 0 else None
			else:
				V_left   	= grid_coordinates[i-1, j, 2] 
				V_right 	= grid_coordinates[i+1, j, 2] 
				V_down 		= grid_coordinates[i, j-1, 2] 
				V_up		= grid_coordinates[i, j+1, 2]
				V_ij_plus_1 = (V_up + V_down + V_left + V_right) / 4
				# print(f'Updating V at ({i},{j}): {V_ij:.4f} -> {V_ij_plus_1:.4f}') if DEBUG and step % 500 == 0 else None
				# V_ij_delta 	= delta_V + np.abs(V_old[i, j, 2]-V_ij_plus_1)
			grid_coordinates[i, j, 2] = V_ij_plus_1
	#. Check convergence
	# if step > 200:
	# 	Delta_V = np.max(np.abs(grid_coordinates[:, :, 2] - V_old))
	# 	if Delta_V < conv_threshold:
	# 		print(f'Converged after {step+1} steps with Delta_V: {Delta_V:.2e}') if DEBUG else None
	# 		break
#? Figure to visualize coordinates 
plt.figure(2)
plt.Circle((0,0), R, color='r', fill=False)
plt.plot(0,center_coordinates[1],'ro',markersize=3)
plt.plot(charge_separation,center_coordinates[1],'bo',markersize=3)
fig = plt.gcf()
ax = fig.gca()
ax.add_patch(plt.Circle((charge_separation,0), R, color='r', fill=False, lw=2))

plt.scatter(grid_coordinates[:, :, 0], grid_coordinates[:, :, 1], c=grid_coordinates[:, :, 2], cmap='viridis', s=1)
plt.xlim(-R*1.5, R*1.5)
plt.ylim(-R*1.5, R*1.5)
plt.title(f'Potential after {step} iterations.pdf')
plt.savefig(f'Potential_iterations.pdf')
plt.cla()
plt.clf()
plt.close()