import numpy 				as np
import pandas 				as pd
import matplotlib.pyplot 	as plt
import argparse
import sys

argument_parser = argparse.ArgumentParser(description='Obtain angle to calculate trajectory')
argument_parser.add_argument('--plot', type=str, action='store',default='45')
args_selected 	= argument_parser.parse_args()

#? Read angle(s) 
if ',' in args_selected.plot:
	angles 	= [int(a_i) for a_i in args_selected.plot.split(',')]
elif ' ' in args_selected.plot:
	angles 	= [int(a_i) for a_i in args_selected.plot.split(' ')]
else:
	angles 	= [int(args_selected.plot)]
#? Convert angle(s) to radians because numpy uses radians
angles_radians = [np.radians(a_i) for a_i in angles]
#? Constants 
g 			= 9.81 		#. m/s2
mass 		= 46 		#. grams
v_initial 	= 70 		#. m/s
air_density = 1.29 		#. kg/m3
a_frontal 	= 0.0014 	#. m2
total_time 	= 200 		#. seconds
dt 			= 1e-5 		#. seconds
cases 			= ['ideal', 'smooth drag', 'dimple drag', 'dimple drag and spin']
C_coefficient 	= {'ideal':0, 'smooth drag':0.5, 'dimple drag':{'14':0.5, '14.1':7}}

time = np.arange(0,total_time+dt,dt)
for indx,angle_i in enumerate(angles):
	x_traj, y_traj, v_x_traj, v_y_traj = [], [], [], []
	for ci in C_coefficient.keys():
		c_value = C_coefficient[ci]
		for indx_t,t_i in enumerate(time):
			if t_i ==0:
				x_t = 0
				y_t = 0
				v_x = v_initial * np.cos(angles_radians[indx])
				v_y = v_initial * np.sin(angles_radians[indx])
				v_magnitude = (v_x**2 + v_y**2)**0.5
			#? Positions 
			x_position_t_plus_dt = x_t + v_x*t_i
			y_position_t_plus_dt = y_t + v_y*t_i
			# #? Drag
			d_x = - ( (c_value * 0.5 * air_density * a_frontal) * v_magnitude * v_x * t_i) / mass
			d_y = - ( (c_value * 0.5 * air_density * a_frontal) * v_magnitude * v_y * t_i) / mass
			#? Velocities 
			vx_t_plus_dt = v_x
			vy_t_plus_dt = v_y - g*t_i
			#? Store data
			x_traj.append(x_position_t_plus_dt)
			y_traj.append(y_position_t_plus_dt)
			v_x_traj.append(vx_t_plus_dt)
			v_y_traj.append(vy_t_plus_dt) 
			#? Update values
			x_t = x_position_t_plus_dt
			y_t = y_position_t_plus_dt
			v_x = vx_t_plus_dt
			v_y = vy_t_plus_dt 
			#? Calculate only until the ball hits the ground( y=0) 
			v_magnitude = (v_x**2 + v_y**2)**0.5
			if v_magnitude > v_initial:
				break
		print(f'Angle:          {angle_i} degrees')
		print(f'H_max:          {max(y_traj):.2f} m')
		print(f'Range:          {x_traj[-1]:.2f} m')
		print(f'Time of flight: {time[indx_t]} s')
		print(f'vx_0 = {v_x_traj[0]:.2f} m/s, vx_f = {v_x_traj[indx_t]:.2f} m/s')
		print(f'vy_0 = {v_y_traj[0]:.2f} m/s, vy_f = {v_y_traj[indx_t]:.2f} m/s')
		print('-'*20)
		#? Plot
		plt.plot(x_traj, y_traj, label=angle_i,linestyle='dotted',linewidth=3,marker='.',markersize=2)
	plt.xlabel('Distance [m]',fontsize=14)
	plt.ylabel('Height [m]',fontsize=14)
	plt.title('Trajectory of golf ball',fontsize=15)
	plt.xlim(0,500)
	plt.ylim(0,130)
	plt.legend(title='Angle [$\degree$]',frameon=True,edgecolor='black',loc=[1.05,0.85])
	plt.tick_params(axis='both', direction='inout', length=6,top=True, right=True)
	plt.tight_layout()
	plt.savefig(f'Trajectory_golf_{angle_i}.png')
	plt.cla()
	plt.clf()
	plt.close()