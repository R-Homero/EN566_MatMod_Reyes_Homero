# Oscillatory motion script
# Author: Homero Reyes
# Date: 2025-09-30

from 	matplotlib 		import pyplot 		as plt
from 	scipy.optimize 	import curve_fit
import 	numpy 								as np
import 	argparse
plt.style.use('tableau-colorblind10')
#* Parameters ------
argparser 			= argparse.ArgumentParser(description='Oscillatory Motion')
argparser.add_argument('--part', type=str, default='2')
args 				= argparser.parse_args()
DEBUG 		= True
PART 		= args.part
if PART == '1':
	PART = '2'
print(f'\nRunning Part {PART}\n') if DEBUG else None
def energy_plot(time,kinetic,potential,total,name):
	plt.figure(1).set_figwidth(5)
	plt.plot(time, potential, label='Potential',)
	plt.plot(time, kinetic, label='Kinetic',)
	plt.plot(time, total, label='Total',)
	plt.xlim(0, max(time))
	plt.ylim(0, max(total)*1.1)
	plt.xlabel('Time [s]', fontsize=14)
	plt.ylabel('Energy [J]', fontsize=14)
	plt.title('Energies vs time in pendulum')
	plt.tick_params(axis='both', direction='inout', length=6,top=True, right=True,labelsize=12)
	plt.legend(frameon=True, edgecolor='black', loc='upper left')
	plt.tight_layout()
	plt.savefig(f'Pendulum_Energies_{name}.pdf')
	plt.cla()
	plt.clf()
	plt.close()

def theta_omega_plot(time,theta,omega,name):
	#* Plot angle and angular velocity for Omega_D = sqrt(g/l)
	y_min 			= min(min(theta), min(omega)) * 1.1
	y_max 			= max(max(theta), max(omega)) * 1.1

	plt.figure(1).set_figwidth(5)
	plt.plot(time, theta, color='C0',)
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
	ax2.plot(time, np.array(omega), color='C1',) 
	ax2.spines['right'].set_color('C1')
	ax2.set_ylabel('$\\Omega$ [rad/s]', color='C1', fontsize=14)
	ax2.ticklabel_format(style='sci', axis='y', scilimits=(0,0))
	ax2.set_ylim(y_min, y_max)
	ax2.tick_params(axis='y',  direction='inout', labelcolor='C1',labelsize=12,length=6,color='C1')
	plt.gca().spines['left'].set_color('C0')
	plt.tight_layout()
	plt.savefig(f'Pendulum_{name}.pdf')
	plt.cla()
	plt.clf()
	plt.close()

def fit_shift_plot(time,theta,amplitude,amplitude_half,Omega_D,fit_curve,indexes,name,closeup:bool=False):
	min_range_left_index = indexes[0]
	min_range_right_index= indexes[1]
	index_amplitude 	 = indexes[2]
	plt.figure(1).set_figwidth(4.5)
	plt.plot(time, amplitude*np.sin(Omega_D*time),label='Asin($\Omega_D$t)')
	plt.plot(time, theta[:-1], label=f'Calculated',alpha=0.9,linewidth=1.6)
	plt.plot(time, fitted_curve, linestyle='dotted', label='Fitted Curve',color = 'k',linewidth=2.2)
	plt.xlabel('Time [s]', fontsize=14)
	plt.ylabel('$\\theta$ [rad]', fontsize=14)
	if closeup:
		plt.xlim(time[min_range_left_index-30],time[min_range_right_index+30])
		plt.legend(frameon=True, edgecolor='black', loc='lower right', framealpha=1, fontsize=10)
	plt.title(f'$\\Omega_D$= {od_i:.3f} rad/s. A={amplitude:.3f} rad')
	plt.tick_params(axis='both', direction='inout', length=6,top=False, right=True,labelsize=12)
	plt.tight_layout()
	plt.savefig(f'Pendulum_Amplitude_Fits_{name}.pdf')
	plt.cla()
	plt.clf()
	plt.close()

def amplitude_shift_plot(omega,amplitud,phase,name):
	plt.figure(1).subplots(1,2)
	plt.subplot(1,2,1)
	plt.plot(omega, amplitud, marker='^', linestyle='dashed', label=r'$\theta_0$', markersize=6,mec='black',linewidth=1.2)
	plt.xlabel('$\\Omega_D$ [rad/s]', fontsize=14)
	plt.ylabel('Amplitude $\\theta$ [rad]', fontsize=14)
	plt.tick_params(axis='both', direction='inout', length=6,top=False, right=False,labelsize=12)
	plt.subplot(1,2,2)
	plt.plot(omega, phase, label=r'$\phi$', marker='o', linestyle='dashed',markersize=6,mec='black',linewidth=1.2,color='C1')
	plt.xlabel('$\\Omega_D$ [rad/s]', fontsize=14)
	plt.ylabel('Phase shift $\phi$', fontsize=14)
	plt.tick_params(axis='both', direction='inout', length=6,top=False, right=False,labelsize=12)
	plt.suptitle('Amplitude/Phase shift vs Driving Frequency')
	plt.tight_layout()
	plt.savefig(f'Pendulum_Amplitude_vs_OmegaD_{name}.pdf')
	plt.cla()
	plt.clf()
	plt.close()

def theta_dependency(linear, theta_i,k_n):
	# if DEBUG:
	# 	print(f'Linear: {linear}, theta: {theta_i:.2e}, k_n: k{k_n}_theta')
	# 	print('-'*45) if k_n ==3 else None
	if linear:
		# print(f'  Returning linear term') if DEBUG else None
		if k_n ==0:
			return theta_i
		elif k_n ==1 or k_n ==2:
			return f"theta_i + 0.5*eval('k'+str({k_n})+'_theta')"
		elif k_n ==3:
			return f"theta_i + eval('k'+str({k_n})+'_theta')"
	else:
		# print(f'  Returning nonlinear term') if DEBUG else None
		if k_n ==0:
			return np.sin(theta_i)
		elif k_n ==1 or k_n ==2:
			return f"np.sin(theta_i+0.5*eval('k'+str({k_n})+'_theta'))"
		elif k_n ==3:
			return f"np.sin(theta_i+eval('k'+str({k_n})+'_theta'))"

def RungeKutta_4(theta_0, omega_0,mass,g,l,gamma,alfa_D,Omega_D,time_step,total_time,linear:bool=True):
	integration_time 				= np.arange(0, total_time+time_step, time_step)
	rk_theta_time, rk_omega_time 	= [], []
	rk_PE, rk_KE, rk_TE 			= [], [], []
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

		theta_dependency_for_k2 = eval(theta_dependency(linear,theta_i,1))
		k2_omega = (- (g/l)*theta_dependency_for_k2 - 2*gamma*(omega_i + 0.5*k1_omega) + alfa_D*np.sin(Omega_D*(t_i + 0.5*time_step))) * time_step
		k2_theta = (omega_i + 0.5*k1_omega) * time_step

		theta_dependency_for_k3 = eval(theta_dependency(linear,theta_i,2))
		k3_omega = (- (g/l)*theta_dependency_for_k3 - 2*gamma*(omega_i + 0.5*k2_omega) + alfa_D*np.sin(Omega_D*(t_i + 0.5*time_step))) * time_step
		k3_theta = (omega_i + 0.5*k2_omega) * time_step

		theta_dependency_for_k4 = eval(theta_dependency(linear,theta_i,3))
		k4_omega = (- (g/l)*theta_dependency_for_k4 - 2*gamma*(omega_i + k3_omega) + alfa_D*np.sin(Omega_D*(t_i + time_step))) * time_step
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
		pe_i_plus_1		= pe_i + mass*g*l*time_step*(theta_i**2)/2
		ke_i_plus_1		= ke_i + mass*time_step*(l*omega_i)**2/2 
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

def negative_exponential(x, a, b):
	return a * np.exp(-b * x)

def driving_force_fit(t, a, omega, phi):
				return a * np.sin(omega * t + phi)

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
		pe_i_plus_1		= pe_i + mass*g*l*time_step*(theta_i**2)/2
		ke_i_plus_1		= ke_i + mass*time_step*(l*omega_i)**2/2 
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
#* ========================================================================================================== 
#* Constants
g 			= 9.81  #. m/s^2
l 			= 9.8  #. m
gamma 		= 0.35 #. s^-1
alfa_D 		= 0.2 #. rad/s^2
mass   		= 1.0 	#. kg
total_time 	= 100 	#. s
time_step  	= 0.01 	#. s
omega_0   	= 0.0  	#. rad/s
theta_0   	= 0.05 	#. degrees
theta_0   	= np.radians(theta_0) #. rad
Omega_D 	= np.sqrt((g/l)-(2*gamma**2)) #. rad/s
# Omega_D 	= np.sqrt(g/l) #. rad/s
integration_time 		= np.arange(0, total_time+time_step, time_step)
#* ========================================================================================================== 
if PART in ['2','3']:
	print(f'Calculating theta(time) and omega(time) with Euler-Cromer and RK4') if DEBUG else None
	if PART == '3':
		Omega_D = Omega_D*0.8
		omega_d_list = [Omega_D]
		print(f'Omega_D:         {Omega_D:.3f} rad/s') if DEBUG else None
	elif PART == '2':
		omega_d_list 					= [Omega_D*i for i in np.arange(0.5,1.6,0.1)]
		omega_d_list.append(Omega_D)
		amplitud_data, phase_data 		= [], []
		amplitud_data_rk, phase_data_rk = [], []
		if DEBUG:
			print(f'alfa_D:          {alfa_D} rads/s^2')
			print(f'Omega_D:         {Omega_D:.3f} rad/s')
			print(f'Calculating for: [ 0.1*Omega_D, 1.5*Omega_D ]')
			print(f'Starting numerical calculations')
	EC_data = {'theta':[], 'omega':[], 'PE':[], 'KE':[], 'TE':[]}
	RK_data = {'theta':[], 'omega':[], 'PE':[], 'KE':[], 'TE':[]}
	for indx,od_i in enumerate(omega_d_list):
		#* ......................................................................................
		#* Euler-Cromer 
		theta_time, omega_time, PE, KE, TE 					= Euler_Cromer(theta_0 	= theta_0, 
																		omega_0 	= omega_0,
																		mass 		= mass,
																		g 			= g,
																		l 			= l,
																		gamma 		= gamma,
																		alfa_D 		= alfa_D,
																		Omega_D 	= od_i,
																		time_step 	= time_step,
																		total_time 	= total_time,
																		linear 		= False)
		#* ......................................................................................
		#* Runge-Kutta 4th Order
		rk_theta_time, rk_omega_time, rk_PE, rk_KE, rk_TE 	= RungeKutta_4(theta_0 	= theta_0,
																		omega_0 	= omega_0,
																		mass 		= mass,
																		g 			= g,
																		l 			= l,
																		gamma 		= gamma,
																		alfa_D 		= alfa_D,
																		Omega_D 	= od_i,
																		time_step 	= time_step,
																		total_time 	= total_time,
																		linear 		= False)
		if od_i == Omega_D:
			EC_data['theta'] 	= theta_time
			EC_data['omega'] 	= omega_time
			EC_data['PE'] 		= PE
			EC_data['KE'] 		= KE
			EC_data['TE'] 		= TE
			RK_data['theta'] 	= rk_theta_time
			RK_data['omega'] 	= rk_omega_time
			RK_data['PE'] 		= rk_PE
			RK_data['KE'] 		= rk_KE
			RK_data['TE'] 		= rk_TE
		if PART == '2':
			print(f'    - Omega_D = {od_i:.3f} rad/s') if DEBUG else None
			#. Euler_Cromer ......................................................................................
			only_positives 			= [i for i in theta_time if i > 0]
			second_half 			= only_positives[len(only_positives)//2:]
			third_quarter 			= only_positives[len(only_positives)//2: 3*len(only_positives)//4]
			amplitude 				= max(third_quarter)
			amplitud_data.append(amplitude)
			index_amplitude 		= theta_time.index(amplitude)
			#? Fit sine to find phase shift 
			initial_guess			= [amplitude, Omega_D, 0]
			params, _ 				= curve_fit(driving_force_fit, integration_time,  theta_time[:-1], p0=initial_guess)
			a_fit, omega_fit, phi_shift = params
			phase_data.append(phi_shift)
			#? FWHM 
			amplitude_half 			= amplitude / 2
			range_right 			= abs(np.array(theta_time[index_amplitude:index_amplitude+300]) - amplitude_half)
			range_left 				= abs(np.array(theta_time[index_amplitude-300:index_amplitude]) - amplitude_half)
			min_range_right_index 	= np.argmin(range_right[1:]) + index_amplitude
			min_range_left_index 	= np.argmin(range_left[:-1]) + index_amplitude - 300 #np.argmin(range_left[:-1])
			FWHM 					= abs(theta_time[min_range_right_index] - theta_time[min_range_left_index])
			if DEBUG:
				print(f'          Euler_Cromer')
				print(f'            Amplitude:   {amplitude:.3f} rad')
				print(f'            Phase shift: {phi_shift:.3f} rad')
				print(f'            Amplitude/2: {amplitude_half:.3f} rad')
				print(f'            FWHM:        {FWHM:.5f} rad')
			fitted_curve 				= driving_force_fit(integration_time, a_fit, omega_fit, phi_shift)
			fit_shift_plot(time 		= integration_time,
						theta 			= theta_time,
						amplitude 		= amplitude,
						amplitude_half 	= amplitude_half,
						Omega_D 		= Omega_D,
						fit_curve 		= fitted_curve,
						indexes 		= [min_range_left_index,min_range_right_index,index_amplitude],
						name 			= f'{indx}_EC',
						closeup 		= True)
			#. RK4 ..............................................................................................
			only_positives 			= [i for i in rk_theta_time if i > 0]
			second_half 			= only_positives[len(only_positives)//2:]
			third_quarter 			= only_positives[len(only_positives)//2: 3*len(only_positives)//4]
			amplitude 				= max(third_quarter)
			amplitud_data_rk.append(amplitude)
			index_amplitude 		= rk_theta_time.index(amplitude)
			#? Fit sine to find phase shift
			initial_guess			= [amplitude, Omega_D, 0]
			params, _ 				= curve_fit(driving_force_fit, integration_time,  rk_theta_time[:-1], p0=initial_guess)
			a_fit, omega_fit, phi_shift = params
			phase_data_rk.append(phi_shift)
			#? FWHM
			amplitude_half 			= amplitude / 2
			range_right 			= abs(np.array(rk_theta_time[index_amplitude:index_amplitude+300]) - amplitude_half)
			range_left 				= abs(np.array(rk_theta_time[index_amplitude-300:index_amplitude]) - amplitude_half)
			min_range_right_index 	= np.argmin(range_right[1:]) + index_amplitude
			min_range_left_index 	= np.argmin(range_left[:-1]) + index_amplitude - 300 #np.argmin(range_left[:-1])
			FWHM 					= abs(rk_theta_time[min_range_right_index] - rk_theta_time[min_range_left_index])
			if DEBUG:
				print(f'          ..........................')
				print(f'          RK4')
				print(f'            Amplitude:   {amplitude:.3f} rad')
				print(f'            Phase shift: {phi_shift:.3f} rad')
				print(f'            Amplitude/2: {amplitude_half:.3f} rad')
				print(f'            FWHM:        {FWHM:.5f} rad')
			fitted_curve 				= driving_force_fit(integration_time, a_fit, omega_fit, phi_shift)
			fit_shift_plot(time 		= integration_time,
						theta 			= rk_theta_time,
						amplitude 		= amplitude,
						amplitude_half 	= amplitude_half,
						Omega_D 		= Omega_D,
						fit_curve 		= fitted_curve,
						indexes 		= [min_range_left_index,min_range_right_index,index_amplitude],
						name 			= f'{indx}_RK4',
						closeup 		= True)
			if od_i == Omega_D:
				fitted_curve 			= driving_force_fit(integration_time, a_fit, omega_fit, phi_shift)
				fit_shift_plot(time 	= integration_time,
						theta 			= theta_time,
						amplitude 		= amplitude,
						amplitude_half 	= amplitude_half,
						Omega_D 		= Omega_D,
						fit_curve 		= fitted_curve,
						indexes 		= [min_range_left_index,min_range_right_index,index_amplitude],
						name 			= f'Resonance_EC',
						closeup 		= False)
				fit_shift_plot(time 	= integration_time,
						theta 			= rk_theta_time,
						amplitude 		= amplitude,
						amplitude_half 	= amplitude_half,
						Omega_D 		= Omega_D,
						fit_curve 		= fitted_curve,
						indexes 		= [min_range_left_index,min_range_right_index,index_amplitude],
						name 			= f'Resonance_RK4',
						closeup 		= False)
	if PART == '2':
		#* Plot angle and angular velocity for Omega_D = sqrt(g/l)
		theta_omega_plot(time 	= integration_time,
						theta 	= EC_data['theta'][:-1],
						omega 	= EC_data['omega'][:-1],
						name 	= 'Euler_Cromer')
		#* Plot angle and angular velocity (RK4)
		theta_omega_plot(time 	= integration_time,
						theta 	= RK_data['theta'][:-1],
						omega 	= RK_data['omega'][:-1],
						name 	= 'RK4') 
		#* Plot Amplitude vs Omega_D
		amplitude_shift_plot(omega=omega_d_list[:-1],amplitud=amplitud_data[:-1],phase=phase_data[:-1],name='Euler_Cromer')
		amplitude_shift_plot(omega=omega_d_list[:-1],amplitud=amplitud_data_rk[:-1],phase=phase_data_rk[:-1],name='RK4')
		amplitude_data_rk_rescale 	= [i - amplitud_data_rk[0] for i in amplitud_data_rk]
		max_amplitude_rescale 		= max(amplitude_data_rk_rescale)
		diffs_rescale 				= [abs(i - max_amplitude_rescale / 2) for i in amplitude_data_rk_rescale[:-1]]
		sorted_diffs_rescale 		= sorted(diffs_rescale)
		index_sorted_diffs_rescale	= [diffs_rescale.index(i) for i in sorted_diffs_rescale]
		FWHM_resonance_rescale 		= abs(omega_d_list[0] - omega_d_list[index_sorted_diffs_rescale[1]])
		if DEBUG:
			print(f'-'*50)
			print(f'Amplitude[0]:                            {amplitud_data_rk[0]:.3f} rad')
			print(f'Max amplitude rescaling to Amplitude[0]: {max(amplitude_data_rk_rescale):.3f} rad')
			print(f'Amplitude/2 rescaling:                   {max(amplitude_data_rk_rescale)/2:.3f} rad')
			print(f'Closest amplitudes to A/2 (rescaled):')
			print(f' - {amplitude_data_rk_rescale[index_sorted_diffs_rescale[0]]:.3f} rad @ Omega_D = {omega_d_list[index_sorted_diffs_rescale[0]]:.3f} rad/s')
			print(f' - {amplitude_data_rk_rescale[index_sorted_diffs_rescale[1]]:.3f} rad @ Omega_D = {omega_d_list[index_sorted_diffs_rescale[1]]:.3f} rad/s')
			print(f'FWHM RK4 (rescaled): 		         {FWHM_resonance_rescale:.3f} s^-1')
	elif PART == '3':
		#* Plot energies (Euler-Cromer)
		print(f'Plotting Energies calculated with Euler-Cromer method') if DEBUG else None
		energy_plot(time 		= integration_time,
				kinetic 		= EC_data['KE'][:-1],
				potential 		= EC_data['PE'][:-1],
				total 			= EC_data['TE'][:-1],
				name 			= 'Euler_Cromer')
		#* Plot energies (RK4)
		print(f'Plotting Energies calculated with RK4 method') if DEBUG else None
		energy_plot(time 		= integration_time,
					kinetic 	= RK_data['KE'][:-1],
					potential 	= RK_data['PE'][:-1],
					total 		= RK_data['TE'][:-1],
					name 		= 'RK4')
#* ==========================================================================================================
elif PART == '4':
	Omega_D = Omega_D*0.8
	if DEBUG:
		print(f'\nSwitching numerical solvers to non-linear effects')
		print(f'Recalculating theta and omega time evolution')
		print(f'Calculating for alfa_D = [ {alfa_D}, 1.2 ] rads/s^2')
		print(f'Driving frequency Omega_D: {Omega_D:.3f} s^-1')
	alphas = [alfa_D, 1.2]
	for a_i in alphas:
		euler_theta_rec, euler_omega_rec, _, _, _ = Euler_Cromer(theta_0 = theta_0, 
															omega_0 	= omega_0,
															mass 		= mass,
															g 			= g,
															l 			= l,
															gamma 		= gamma,
															alfa_D 		= a_i,
															Omega_D 	= Omega_D,
															time_step 	= time_step,
															total_time 	= total_time,
															linear 		= False)
		RK4_theta_rec, RK4_omega_rec, _, _, _ = RungeKutta_4(theta_0 	= theta_0,
															omega_0 	= omega_0,
															mass 		= mass,
															g 			= g,
															l 			= l,
															gamma 		= gamma,
															alfa_D 		= a_i,
															Omega_D 	= Omega_D,
															time_step 	= time_step,
															total_time 	= total_time,
															linear 		= False)
		#. Plots
		#. Euler-Cromer
		theta_omega_plot(time 	= integration_time,
						theta 	= euler_theta_rec[:-1],
						omega 	= euler_omega_rec[:-1],
						name 	= f'Euler_Cromer_alfaD_{a_i:.1f}_Part{PART}')
		#. RK4
		theta_omega_plot(time 	= integration_time,
						theta 	= RK4_theta_rec[:-1],
						omega 	= RK4_omega_rec[:-1],
						name 	= f'RK4_alfaD_{a_i:.1f}_Part{PART}')
#* ==========================================================================================================
elif PART == '5':
	print(f'\nSwitching numerical solvers to linear effects')
	print(f'alfa_D:                    [ 0.2, 0.5, 1.2 ] rads/s^2')
	print(f'initial angles:            [ 0.005 - 0.010 ] rads')
	print(f'Driving frequency Omega_D: 0.666 s^-1')
	print(f'Recalculating theta time evolution\n')
	alphas 	= [0.2, 0.5, 1.2]
	Omega_D = 0.666
	angles 	= np.arange(5.005, 5.01, 0.001)
	data_angles_time_EC, fits_EC, fits_x_EC		= [], [], []
	data_angles_time_RK4, fits_RK4, fits_x_RK4 	= [], [], []
	plt.figure(2).subfigures(1,len(alphas))
	plt.figure(3).subfigures(1, len(alphas))
	for a_i in alphas:
		print(f' alfa_D = {a_i} rads/s^2\n')
		e_angles_time, e_angles_omega 	= [], []
		rk_angles_time, rk_angles_omega = [], []
		for theta_i in angles:
			euler_theta_rec, euler_omega_rec, _, _, _ = Euler_Cromer(theta_0 = theta_i, 
																omega_0 	= omega_0,
																mass 		= mass,
																g 			= g,
																l 			= l,
																gamma 		= gamma,
																alfa_D 		= a_i,
																Omega_D 	= Omega_D,
																time_step 	= time_step,
																total_time 	= total_time,
																linear 		= False)
			RK4_theta_rec, RK4_omega_rec, _, _, _ = RungeKutta_4(theta_0 	= theta_i,
																omega_0 	= omega_0,
																mass 		= mass,
																g 			= g,
																l 			= l,
																gamma 		= gamma,
																alfa_D 		= a_i,
																Omega_D 	= Omega_D,
																time_step 	= time_step,
																total_time 	= total_time,
																linear 		= False)
			e_angles_time.append(euler_theta_rec)
			e_angles_omega.append(euler_omega_rec)
			rk_angles_time.append(RK4_theta_rec)
			rk_angles_omega.append(RK4_omega_rec)
			print(f'  - theta_0: {theta_i:.3f} rads. Done')
		#* Plot angle and angular velocity for Omega_D = sqrt(g/l)
		for d_i in ['euler','RK4']:
			if d_i == 'euler':
				data = e_angles_time
				name = 'Euler_Cromer'
			elif d_i == 'RK4':
				data = rk_angles_time
				name = 'RK4'
			for t_i in range(np.shape(data)[0]-1):
				delta_theta 		= np.array(data[t_i]) - np.array(data[t_i+1])
				theta 				= np.abs(delta_theta)
				if t_i == np.shape(data)[0]-2:
					peaks_values 		= [i for i in theta[:-2] if i > theta[theta.tolist().index(i)-1] and i > theta[theta.tolist().index(i)+1]]
					peaks_x 			= [integration_time[theta.tolist().index(i)] for i in peaks_values]
					#? Fit exponential to find Lypanov exponent 
					params, _ 			= curve_fit(negative_exponential, peaks_x, peaks_values,maxfev=50000)
					print(f'Lypanov_exponent ({name}): -{params[1]:.3f}')
					fitted_x = np.linspace(min(peaks_x), max(peaks_x), 100)
					fitted_values = negative_exponential(np.array(fitted_x), *params)
				#. Figure ......................................................................
				plt.figure(1)
				plt.plot(integration_time, theta[:-1],label=f'{angles[t_i]:.3f}')
				if t_i == np.shape(data)[0]-2:
					plt.plot(fitted_x, fitted_values, '-', label='Fitted Curve', color='red')
					fits_EC.append(fitted_values) if d_i == 'euler' else fits_RK4.append(fitted_values)
					fits_x_EC.append(fitted_x) if d_i == 'euler' else fits_x_RK4.append(fitted_x)
				data_angles_time_EC.append(theta) if d_i == 'euler' else data_angles_time_RK4.append(theta)
			plt.figure(1)
			plt.xlabel('Time [s]', fontsize=14)
			plt.legend(frameon=True, edgecolor='black', loc='upper right', title='$\\theta_0$ [rad]')
			plt.tick_params(axis='both', direction='inout', length=6,top=False, right=True)
			plt.ylabel('$|\\Delta\\theta|$ [rad]', fontsize=14)
			plt.title(f'$\\alpha_D$ = {a_i} rads/s$^2$')
			plt.tight_layout()
			plt.savefig(f'Pendulum_{name}_alfaD_{a_i:.1f}_Part{PART}_theta.pdf')
			plt.cla()
			plt.clf()
			plt.close()
		print('-'*25)
		#? EC Subplots 
		plt.figure(2)
		index_data = alphas.index(a_i)
		plt.subplot(1,len(alphas),alphas.index(a_i)+1)
		for t_i in range(angles.shape[0]-1):
			plt.plot(integration_time, data_angles_time_EC[t_i][:-1],label=f'{angles[t_i]:.3f}')
		plt.plot(fits_x_EC[index_data], fits_EC[index_data], '-', label='Fitted Curve', color='red')
		plt.text(5,1.15e-3,f'$\\alpha_D$={a_i} rad/s$^2$', fontsize=10,)
		plt.xlim(0, total_time)
		plt.ylim(-1e-5,1.2e-3)
		plt.xlabel('Time [s]', fontsize=14)
		plt.ylabel('$|\\Delta\\theta|$ [rad]', fontsize=14) if alphas.index(a_i) == 0 else plt.ylabel('')
		# plt.legend(frameon=True, edgecolor='black', loc='upper right', title='$\\theta_0$ [rad]') if alphas.index(a_i) == len(alphas)-1 else None
		plt.yticks(color='none') if alphas.index(a_i) != 0 else None
		plt.tick_params(axis='both', direction='inout', length=6,top=False, right=True)
		plt.ticklabel_format(style='scientific', axis='y', scilimits=(0,0))
		#? RK4 Subplots
		plt.figure(3)
		plt.subplot(1,len(alphas),alphas.index(a_i)+1)
		for t_i in range(angles.shape[0]-1):
			plt.plot(integration_time, data_angles_time_RK4[t_i][:-1],label=f'{angles[t_i]:.3f}')
		plt.plot(fits_x_RK4[index_data], fits_RK4[index_data], '-', label='Fitted Curve', color='red')
		plt.text(5,1.15e-3,f'$\\alpha_D$={a_i} rad/s$^2$', fontsize=10,)
		plt.xlim(0, total_time)
		plt.ylim(-1e-5,1.2e-3)
		plt.xlabel('Time [s]', fontsize=14)
		plt.ylabel('$|\\Delta\\theta|$ [rad]', fontsize=14) if alphas.index(a_i) == 0 else plt.ylabel('')
		# plt.legend(frameon=True, edgecolor='black', loc='upper right', title='$\\theta_0$ [rad]',fontsize=11, framealpha=1) if alphas.index(a_i) == len(alphas)-1 else None
		plt.yticks(color='none') if alphas.index(a_i) != 0 else None
		plt.tick_params(axis='both', direction='inout', length=6,top=False, right=True)
		plt.ticklabel_format(style='scientific', axis='y', scilimits=(0,0))
	#? Save EC Subplots 
	plt.figure(2)
	plt.savefig(f'Pendulum_EC_alfaD_Part{PART}_theta_subplots.pdf')
	plt.tight_layout()
	plt.cla()
	plt.clf()
	plt.close()
	#? Save RK4 Subplots
	plt.figure(3)
	plt.tight_layout()
	plt.savefig(f'Pendulum_RK4_alfaD_Part{PART}_theta_subplots.pdf')
	plt.cla()
	plt.clf()
	plt.close()