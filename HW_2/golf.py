import numpy 				as np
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
mass 		= 46e-3 	#. kg
v_initial 	= 70 		#. m/s
air_density = 1.29 		#. kg/m3
a_frontal 	= 0.0014 	#. m2
total_time 	= 200 		#. seconds
dt 			= 1e-2 		#. seconds
backspin 	= 0.25 		#. s^-1

cases 			= ['ideal', 'smooth drag', 'dimple drag', 'dimple drag and spin']
C_coefficient 	= {'ideal':0, 'smooth drag':0.5, 'dimple drag':{'v<=14':0.5, 'v>14':7}}
C_coefficient['magnus'] = C_coefficient['dimple drag'] 
colors 		= ['b','g','r','m']

time = np.arange(0,total_time+dt,dt)
for indx,angle_i in enumerate(angles):
	print(f'Angle: {angle_i} degrees\n')
	for indx_c,ci in enumerate(C_coefficient.keys()):
		x_traj, y_traj, v_x_traj, v_y_traj = [], [], [], []
		c_value = C_coefficient[ci]
		print(f'Type of trajectory: {ci} \n')
		print(f'C:              {c_value}')
		for indx_t,t_i in enumerate(time):
			if t_i ==0:
				x_t = 0
				y_t = 0
				v_x = v_initial * np.cos(angles_radians[indx])
				v_y = v_initial * np.sin(angles_radians[indx])
				v_magnitude = (v_x**2 + v_y**2)**0.5
			#? Positions 
			x_position_t_plus_dt = x_t + v_x*dt
			y_position_t_plus_dt = y_t + v_y*dt
			#? Drag
			if ci == 'dimple drag' or ci == 'magnus':
				if v_magnitude <= 14:
					c_value = C_coefficient[ci]['v<=14']
				else:
					c_value = C_coefficient[ci]['v>14'] / v_magnitude
			d_x = ( (c_value * 0.5 * air_density * a_frontal) * v_magnitude * dt) / mass
			d_y = ( (c_value * 0.5 * air_density * a_frontal) * v_magnitude * dt) / mass
			#? Magnus force
			spin_x = backspin * v_y * dt
			spin_y = backspin * v_x * dt
			#? Magnus selector
			m_selector = 1 if ci == 'magnus' else 0 
			# print(f'Drag components: d_x = {d_x}, d_y = {d_y}')
			#? Velocities 
			vx_t_plus_dt = v_x * (1 - d_x) - spin_x*m_selector
			vy_t_plus_dt = v_y * (1 - d_y) - g*dt + spin_y*m_selector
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
		# print(f'Angle:          {angle_i} degrees')
		print(f'H_max:          {max(y_traj):.2f} m')
		print(f'Range:          {x_traj[-1]:.2f} m')
		print(f'Time of flight: {time[indx_t]} s')
		print(f'vx_0 = {v_x_traj[0]:.2f} m/s, vx_f = {v_x_traj[indx_t]:.2f} m/s')
		print(f'vy_0 = {v_y_traj[0]:.2f} m/s, vy_f = {v_y_traj[indx_t]:.2f} m/s')
		print('-'*20)
		#? Plot
		plt.plot(x_traj, y_traj, label=ci,linestyle='solid',linewidth=1.5,color=colors[indx_c])
	plt.xlabel('Distance [m]',fontsize=14)
	plt.ylabel('Height [m]',fontsize=14)
	plt.title(f'Trajectory starting at $\\theta$={angle_i}$^\circ$',fontsize=15)
	plt.xlim(0,500)
	plt.ylim(0,150)
	plt.legend(title='Angle [$\degree$]',frameon=True,edgecolor='black',loc=[1.05,0.75])
	plt.tick_params(axis='both', direction='inout', length=6,top=True, right=True)
	plt.tight_layout()
	plt.savefig(f'Trajectory_golf_{angle_i}.pdf')
	plt.cla()
	plt.clf()
	plt.close()