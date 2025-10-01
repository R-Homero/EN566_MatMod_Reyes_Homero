# Poisson equation for dipole
# Author: Homero Reyes
# Date: 2025-10-01

from 	matplotlib import pyplot 	as plt 
import 	numpy 						as np

DEBUG 				= True
#* Constants
charge_separation 	= 0.6
R 					= 10
iteration_steps 	= 100
conv_threshold 		= 1e-5
delta_grid 			= 0.6
points_per_axis 	= np.arange(-R*1.5, R*1.5, delta_grid)
grid_coordinates 	= np.zeros((len(points_per_axis), len(points_per_axis), 4))
center_coordinates 	= np.array([0,0])
for i, x in enumerate(points_per_axis):
	for j, y in enumerate(points_per_axis):
		distance_to_center = np.sqrt((x - center_coordinates[0])**2 + (y - center_coordinates[1])**2)
		# if distance_to_center >= R:
		# 	V_value = 0.0
		# else:
		V_value = 0.0 
		grid_coordinates[i, j] = (x, y, V_value, distance_to_center)
print(f'Grid points per axis: {len(points_per_axis)}') if DEBUG else None

#? Figure to visualize coordinates 
plt.figure(1)
plt.Circle((0,0), R, color='r', fill=False)
plt.plot(center_coordinates[0]-charge_separation/2,center_coordinates[1],'bo')
plt.plot(center_coordinates[0]+charge_separation/2,center_coordinates[1],'ro')
fig = plt.gcf()
ax = fig.gca()
ax.add_patch(plt.Circle((0,0), R, color='r', fill=False, lw=2))

plt.scatter(grid_coordinates[:, :, 0], grid_coordinates[:, :, 1], c=grid_coordinates[:, :, 2], cmap='viridis', s=1)
plt.xlim(-R, R)
plt.ylim(-R, R)
plt.savefig('Grid_Coordinates.pdf')