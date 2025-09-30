# Oscillatory motion script
# Author: Homero Reyes
# Date: 2024-09-30

from 	matplotlib import pyplot 	as plt
import 	numpy 						as np

#* Constants
g 		= 9.81  #. m/s^2
l 		= 9.8  #. m
gamma 	= 0.35 #. s^-1
alfa_D 	= 0.2 #. rad/s^2
total_time 	= 100 	#. s
time_step  	= 0.01 	#. s
omega_0   	= 0.0  	#. rad/s
theta_0   	= 30 	#. degrees
theta_0   	= np.radians(theta_0) #. rad
Omega_D 	= omega_0

theta_time, omega_time = [], []
integration_time = np.arange(0, total_time+time_step, time_step)
#* Euler-Cromer 
for t_i in integration_time:
	if t_i == 0:
		theta_i 	= theta_0
		omega_i 	= omega_0
		theta_time.append(theta_i)
		omega_time.append(omega_i)
	omega_i_plus_1 	= omega_i - ((g/l)*np.sin(theta_i) + 2*gamma*omega_i - alfa_D*np.sin(Omega_D*t_i)) * time_step
	theta_i_plus_1 	= theta_i + omega_i_plus_1 * time_step
	#. Check if the angle is in [-pi, pi], otherwise adjust
	if -np.pi <= theta_i_plus_1 <= np.pi:
		pass
	else:
		if theta_i_plus_1 > np.pi:
			theta_i_plus_1 -= 2*np.pi
		elif theta_i_plus_1 < -np.pi:
			theta_i_plus_1 += 2*np.pi
	#. Store values
	theta_time.append(theta_i_plus_1)
	omega_time.append(omega_i_plus_1)
	#. Update values for next iteration
	theta_i 	= theta_i_plus_1
	omega_i 	= omega_i_plus_1
	