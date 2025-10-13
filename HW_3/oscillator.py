# Oscillatory motion script
# Author: Homero Reyes
# Date: 2025-09-30

from 	matplotlib import pyplot 	as plt
import 	numpy 						as np
plt.style.use('tableau-colorblind10')

DEBUG 		= True
#* ========================================================================================================== 
#* Constants
g 			= 9.81  #. m/s^2
l 			= 9.8  #. m
gamma 		= 0.35 #. s^-1
alfa_D 		= 0.2 #. rad/s^2
mass   		= 1.0 	#. kg
total_time 	= 200 	#. s
time_step  	= 0.01 	#. s
omega_0   	= 0.0  	#. rad/s
theta_0   	= 0.05 	#. degrees
theta_0   	= np.radians(theta_0) #. rad
Omega_D 	= np.sqrt((g/l)-(2*gamma**2)) #. rad/s
Omega_D 	= np.sqrt(g/l) #. rad/s
# Omega_D 	= omega_0


integration_time 		= np.arange(0, total_time+time_step, time_step)
#* ========================================================================================================== 
#* Euler-Cromer 
def Euler_Cromer(theta_0, omega_0,mass,g,l,gamma,alfa_D,Omega_D,time_step,total_time,linear:bool=True):
	theta_time, omega_time 	= [], []
	PE, KE, TE 				= [], [], []
	integration_time 		= np.arange(0, total_time+time_step, time_step)
	for t_i in integration_time:
		if t_i == 0:
			theta_i 	= theta_0
			omega_i 	= omega_0
			pe_i 		= mass*g*l*(theta_i**2)/2
			ke_i 		= mass*(l*omega_i)**2/2
			theta_time.append(theta_i)
			omega_time.append(omega_i)
			PE.append(pe_i)
			KE.append(ke_i)
			TE.append(pe_i+ke_i)
		if linear:
			omega_i_plus_1 	= omega_i - ((g/l)*theta_i + 2*gamma*omega_i - alfa_D*np.sin(Omega_D*t_i)) * time_step
		elif not linear:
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
		#. Recalculate energies
		pe_i_plus_1		= pe_i + mass*g*l*(theta_i_plus_1**2)/2
		ke_i_plus_1		= ke_i + mass*(l*omega_i_plus_1)**2/2 
		#. Store values
		theta_time.append(theta_i_plus_1)
		omega_time.append(omega_i_plus_1)
		PE.append(pe_i)
		KE.append(ke_i)
		TE.append(pe_i+ke_i)
		#. Update values for next iteration
		theta_i 	= theta_i_plus_1
		omega_i 	= omega_i_plus_1
		pe_i 		= pe_i_plus_1
		ke_i 		= ke_i_plus_1
	return theta_time, omega_time, PE, KE, TE
#* .................................................................
omega_d_list = [Omega_D*i for i in np.arange(0.1,1.6,0.1)]
if DEBUG:
	print(f'Calculating theta(time) and omega(time) with Euler-Cromer')
	print(f'Calculating for: [ 0.1*Omega_D, 1.5*Omega_D ]')
	print(f'Omega_D:         {Omega_D:.3f} rad/s')
	debug_data = {'theta':[], 'omega':[], 'PE':[], 'KE':[], 'TE':[]}

for od_i in omega_d_list:
	theta_time, omega_time, PE, KE, TE = Euler_Cromer(theta_0 	= theta_0, 
													omega_0 	= omega_0,
													mass 		= mass,
													g 			= g,
													l 			= l,
													gamma 		= gamma,
													alfa_D 		= alfa_D,
													Omega_D 	= od_i,
													time_step 	= time_step,
													total_time 	= total_time,
													linear=False)
	if DEBUG:
		print(f'  Omega_D = {od_i:.3f} rad/s')
		print(f'    theta_time length: {len(theta_time)}')
		print(f'    omega_time length: {len(omega_time)}')
		print('-'*30)
	if DEBUG and od_i == Omega_D:
		debug_data['theta'] 	= theta_time
		debug_data['omega'] 	= omega_time
		debug_data['PE'] 		= PE
		debug_data['KE'] 		= KE
		debug_data['TE'] 		= TE
if DEBUG:
	theta_time = debug_data['theta']
	omega_time = debug_data['omega']
	#* Plot angle and angular velocity for Omega_D = sqrt(g/l)
	y_min 			= min(min(theta_time), min(omega_time)) * 1.1
	y_max 			= max(max(theta_time), max(omega_time)) * 1.1

	plt.figure(1).set_figwidth(5)
	plt.plot(integration_time, theta_time[:-1], color='C0',)
	plt.gca().yaxis.set_tick_params(color='C0')
	plt.xlabel('Time (s)', fontsize=14)
	plt.tick_params(axis='both', direction='inout', length=6,top=False, right=True)
	plt.title('Oscillatory  motion in simple pendulum')
	#. First y-axis for theta ......................... 
	ax 				= plt.gca()  
	ax.set_ylabel('$\\theta$ [rad]', color='C0',fontsize=14)
	ax.ticklabel_format(style='sci', axis='y', scilimits=(0,0))
	ax.tick_params(axis='y', labelcolor='C0', labelsize=12,length=6)
	ax.set_ylim(y_min, y_max)
	#. Second y-axis for omega ........................
	ax2 			= ax.twinx()  
	ax2.plot(integration_time, np.array(omega_time[:-1]), color='C1',) 
	ax2.spines['right'].set_color('C1')
	ax2.set_ylabel('$\\Omega$ [rad/s]', color='C1', fontsize=14)
	ax2.ticklabel_format(style='sci', axis='y', scilimits=(0,0))
	ax2.set_ylim(y_min, y_max)
	ax2.tick_params(axis='y',  direction='inout', labelcolor='C1',labelsize=12,length=6,color='C1')
	plt.gca().spines['left'].set_color('C0')
	plt.tight_layout()
	plt.savefig('Pendulum_Euler_Cromer.pdf')
	plt.cla()
	plt.clf()
	plt.close()
#* .................................................................
#* Plot energies
plt.figure(2).set_figwidth(5)
plt.plot(integration_time, PE[:-1], label='Potential',)
plt.plot(integration_time, KE[:-1], label='Kinetic',)
plt.plot(integration_time, TE[:-1], label='Total',)
plt.xlim(0, total_time)
plt.ylim(0, max(TE)*1.1)
plt.xlabel('Time [s]', fontsize=14)
plt.ylabel('Energy [J]', fontsize=14)
plt.title('Energies in simple pendulum')
plt.tick_params(axis='both', direction='inout', length=6,top=True, right=True,labelsize=12)
plt.legend(frameon=True, edgecolor='black', loc='upper right')
plt.tight_layout()
plt.savefig('Pendulum_Energies.pdf')
plt.cla()
plt.clf()
plt.close() 

#* ==========================================================================================================
#* Runge-Kutta 4th Order
def theta_dependency(linear, theta_i,k_n):
	print(f'Linear: {linear}, theta: {theta_i:.2e}, k_n: k{k_n}_theta') if DEBUG else None
	if DEBUG:
		print('-'*45) if k_n ==3 else None
	if linear:
		print(f'  Returning linear term') if DEBUG else None
		if k_n ==0:
			return theta_i
		elif k_n ==1 or k_n ==2:
			return theta_i + 0.5*eval('k'+str(k_n)+'_theta')
		elif k_n ==3:
			return theta_i + eval('k'+str(k_n)+'_theta')
	else:
		print(f'  Returning nonlinear term') if DEBUG else None
		if k_n ==0:
			return np.sin(theta_i)
		elif k_n ==1 or k_n ==2:
			return np.sin(theta_i+0.5*eval('k'+str(k_n)+'_theta'))
		elif k_n ==3:
			return np.sin(theta_i+eval('k'+str(k_n)+'_theta'))


def RungeKutta_4(theta_0, omega_0,mass,g,l,gamma,alfa_D,Omega_D,time_step,total_time,linear:bool=True):
	integration_time 				= np.arange(0, total_time+time_step, time_step)
	rk_theta_time, rk_omega_time 	= [], []
	rk_PE, rk_KE, rk_TE 			= [], [], []
	# linear 							= True
	for t_i in integration_time:
		if t_i == 0:
			theta_i 	= theta_0
			omega_i 	= omega_0
			pe_i 		= mass*g*l*(theta_i**2)/2
			ke_i 		= mass*(l*omega_i)**2/2
			rk_theta_time.append(theta_i)
			rk_omega_time.append(omega_i)
			rk_PE.append(pe_i)
			rk_KE.append(ke_i)
			rk_TE.append(pe_i+ke_i)

		#. k-equations
		k1_omega = (- (g/l)*theta_dependency(linear,theta_i,0) - 2*gamma*omega_i + alfa_D*np.sin(Omega_D*t_i)) * time_step
		k1_theta = omega_i * time_step

		k2_omega = (- (g/l)*theta_dependency(linear,theta_i,1) - 2*gamma*(omega_i + 0.5*k1_omega) + alfa_D*np.sin(Omega_D*(t_i + 0.5*time_step))) * time_step
		k2_theta = (omega_i + 0.5*k1_omega) * time_step

		k3_omega = (- (g/l)*theta_dependency(linear,theta_i,2) - 2*gamma*(omega_i + 0.5*k2_omega) + alfa_D*np.sin(Omega_D*(t_i + 0.5*time_step))) * time_step
		k3_theta = (omega_i + 0.5*k2_omega) * time_step

		k4_omega = (- (g/l)*theta_dependency(linear,theta_i,3)) - 2*gamma*(omega_i + k3_omega) + alfa_D*np.sin(Omega_D*(t_i + time_step)) * time_step
		k4_theta = (omega_i + k3_omega) * time_step

		omega_i_plus_1 = omega_i + (k1_omega + 2*k2_omega + 2*k3_omega + k4_omega) / 6
		theta_i_plus_1 = theta_i + (k1_theta + 2*k2_theta + 2*k3_theta + k4_theta) / 6
		#. Check if the angle is in [-pi, pi], otherwise adjust
		if -np.pi <= theta_i_plus_1 <= np.pi:
			pass
		else:
			if theta_i_plus_1 > np.pi:
				theta_i_plus_1 -= 2*np.pi
			elif theta_i_plus_1 < -np.pi:
				theta_i_plus_1 += 2*np.pi
		#. Recalculate energies
		pe_i_plus_1	= pe_i + mass*g*l*(theta_i_plus_1**2)/2
		ke_i_plus_1	= ke_i + mass*(l*omega_i_plus_1)**2/2
		#. Store values
		rk_omega_time.append(omega_i_plus_1)
		rk_theta_time.append(theta_i_plus_1)
		rk_PE.append(pe_i)
		rk_KE.append(ke_i)
		rk_TE.append(pe_i+ke_i)
		#. Update values for next iteration
		theta_i 	= theta_i_plus_1
		omega_i 	= omega_i_plus_1
		pe_i 		= pe_i_plus_1
		ke_i 		= ke_i_plus_1
	return rk_theta_time, rk_omega_time, rk_PE, rk_KE, rk_TE
#* .................................................................
#* Plot angle and angular velocity (RK4)
rk_theta_time, rk_omega_time, rk_PE, rk_KE, rk_TE = RungeKutta_4(theta_0 	= theta_0,
																omega_0 	= omega_0,
																mass 		= mass,
																g 			= g,
																l 			= l,
																gamma 		= gamma,
																alfa_D 		= alfa_D,
																Omega_D 	= Omega_D,
																time_step 	= time_step,
																total_time 	= total_time,
																linear=False)
y_min 			= min(min(rk_theta_time), min(rk_omega_time)) * 1.1
y_max 			= max(max(rk_theta_time), max(rk_omega_time)) * 1.1
plt.figure(3).set_figwidth(5)
plt.plot(integration_time, rk_theta_time[:-1], color='blue',)
plt.gca().yaxis.set_tick_params(color='blue')
plt.xlabel('Time (s)', fontsize=14)
plt.tick_params(axis='both', direction='inout', length=6,top=True, right=True)
plt.title('Oscillatory  motion (RK4)')

ax 				= plt.gca()
ax.set_ylabel('$\\theta$ [rad]', color='blue',fontsize=14)
ax.tick_params(axis='y', labelcolor='b', labelsize=12,length=6)
ax.set_ylim(y_min, y_max)
#. Second y-axis for omega
ax2 			= ax.twinx()
ax2.plot(integration_time, np.array(rk_omega_time[:-1]), color='red',)
ax2.spines['right'].set_color('red')
ax2.set_ylabel('$\\Omega$ [rad/s]', color='red',fontsize=14)
ax2.set_ylim(y_min, y_max)
ax2.tick_params(axis='y',  direction='inout', labelcolor='red',labelsize=12,length=6,color='red')
plt.gca().spines['left'].set_color('blue')
plt.tight_layout()
plt.savefig('Pendulum_RK4.pdf')
plt.cla()
plt.clf()
plt.close()
#* .................................................................
#* Plot energies (RK4)
plt.figure(4).set_figwidth(5)
plt.plot(integration_time, rk_PE[:-1], label='Potential',)
plt.plot(integration_time, rk_KE[:-1], label='Kinetic',)
plt.plot(integration_time, rk_TE[:-1], label='Total',)
plt.xlim(0, total_time)
plt.ylim(0, max(rk_TE)*1.1)
plt.xlabel('Time [s]', fontsize=14)
plt.ylabel('Energy [J]', fontsize=14)
plt.title('Energies in simple pendulum (RK4)')
plt.tick_params(axis='both', direction='inout', length=6,top=True, right=True,labelsize=12)
plt.legend(frameon=True, edgecolor='black', loc='upper right')
plt.tight_layout()
plt.savefig('Pendulum_Energies_RK4.pdf')
plt.cla()
plt.clf()
plt.close()