#. Rossler attractor numerical solver using the Runge-Kutta 4th order method
# Author: Homero Reyes
# Date:   2025-11-25

import 	numpy 					as np
import 	matplotlib.pyplot 		as plt
from 	mpl_toolkits.mplot3d 	import Axes3D
import 	time
import 	subprocess
import 	pathlib
import 	sys
# plt.style.use(pathlib.Path('/Users/homeroreyes/Documents/JHU/Python_classes/RTiS/Figures.mplstyle'))

def rossler_deriv(X,Y,Z, a=0.2, b=0.2, c=5.7):
	"""Compute the derivatives for the Rossler attractor."""
	dx_dt = -Y - Z
	dy_dt = X + a * Y
	dz_dt = b + Z * (X - c)
	derivatives = np.array([dx_dt, dy_dt, dz_dt])
	return derivatives

def print_progress_bar(iteration, total, length=40):
	percent = (iteration / total) * 100
	filled_length = int(length * iteration // total)
	bar = '█' * filled_length + '-' * (length - filled_length)
	sys.stdout.write(f'\r|{bar}| {percent:.2f}% Complete')
	sys.stdout.flush()

def plot_state(states, step,**kwargs):
	states_2 = kwargs.get('states_2', np.array([]))
	elev, azim, roll = kwargs.get('elev', 19), kwargs.get('azim', -60), kwargs.get('roll', 0)
	fig = plt.figure(figsize=(5,5))
	ax  = fig.add_subplot(111, projection='3d')
	# ax.view_init(elev=17, azim=-50, roll=0)
	ax.view_init(elev=elev, azim=azim, roll=roll)
	#. System 1 -------------------------------------------------------------------
	ax.plot(states[:step,0], states[:step,1], states[:step,2], lw=0.5, color='C0')
	ax.scatter(states[step,0], states[step,1], states[step,2], c='lightblue', s=35, 
			marker='h', edgecolor='black', zorder=5, linewidth=0.9,label='IC 1')
	#. System 2 ------------------------------------------------------------------- 
	if states_2.size != 0:
		ax.plot(states_2[:step,0], states_2[:step,1], states_2[:step,2], lw=0.5, color='C1',alpha=0.55)
		ax.scatter(states_init_2[step,0], states_init_2[step,1], states_init_2[step,2], c='orange', 
				s=35, marker='p', zorder=5, edgecolor='black', linewidth=0.9,label='IC 2')
	#. Axes -----------------------------------------------------------------------
	ax.quiver(0, 0, 0, 10, 0, 0, color='r', arrow_length_ratio=0.1,zorder=0)
	ax.quiver(0, 0, 0, 0, -10, 0, color='b', arrow_length_ratio=0.1,zorder=0)
	ax.quiver(0, 0, 0, 0, 0, 30, color='k', arrow_length_ratio=0.1,zorder=0)
	ax.set_xlim([-10, 10])
	ax.set_ylim([-10, 10])
	ax.set_zlim([0, 30])
	ax.set_xlabel("X-axis")
	ax.set_ylabel("Y-axis")
	ax.set_zlabel("Z-axis")
	ax.axis('off')
	ax.grid(False)
	plt.legend()
	plt.legend(title='Final point', loc='upper right', bbox_to_anchor=(0.85, 0.8))
	plt.savefig(f"rossler_attractor_{step}.pdf")
	plt.cla()
	plt.clf()
	plt.close()

#* ------------------------------------------------------------------------ 
GIF_FIGURE 		= False
ONLY_GIF 		= False
PART 			= 1
time_steps 		= int(1e5)
initial_state 	= np.array([0.0, 1.0, 1.05])
initial_state 	= np.array([0.0, 0.0, 0.0])
dt 				= 0.01
states 			= np.zeros((time_steps, 3))
states[0] 		= initial_state
states_rk4 		= np.zeros((time_steps, 3))
states_rk4[0] 	= initial_state
start_time_global = time.time()
states_init_2 = states.copy()
states_init_2[0] = np.array([0.1, 1, 0.1])
print(f'[WARNING] To create gif, ImageMagick must be installed in the terminal.')
print(f'Rossler attractor numerical solver.')
print(f"Timesteps:                     {time_steps:.1e}".replace('e+0', 'e+').replace('e-0', 'e-'))
print(f'dt:                            {dt}')

if PART in [1, 'all']:
	print("Part 1: Solving Rossler attractor using RK4")
	print("Generating data.")
	for i in range(1, time_steps):
		print_progress_bar(i, time_steps-1)
		#. Runge-Kutta 4th order method
		#? First initial condition 
		k1 = rossler_deriv(*states[i-1])
		k2 = rossler_deriv(*(states[i-1] + 0.5 * dt * k1))
		k3 = rossler_deriv(*(states[i-1] + 0.5 * dt * k2))
		k4 = rossler_deriv(*(states[i-1] + dt * k3))
		states[i] = states[i-1] + (dt / 6.0) * (k1 + 2*k2 + 2*k3 + k4)
		#? Second initial condition
		k1_s2 = rossler_deriv(*states_init_2[i-1])
		k2_s2 = rossler_deriv(*(states_init_2[i-1] + 0.5 * dt * k1_s2))
		k3_s2 = rossler_deriv(*(states_init_2[i-1] + 0.5 * dt * k2_s2))
		k4_s2 = rossler_deriv(*(states_init_2[i-1] + dt * k3_s2))
		states_init_2[i] = states_init_2[i-1] + (dt / 6.0) * (k1_s2 + 2*k2_s2 + 2*k3_s2 + k4_s2) 
		if GIF_FIGURE:
			if i % 500 == 0:
				plot_state(states, i,states_2=states_init_2)
	#. Plots
	# fig, axs = plt.subplots(1, 4, figsize=(8, 3))
	label_s1=f'System 1'
	label_s2=f'System 2'
	frames = [0,int(time_steps*0.15), int(time_steps*0.5), time_steps-1]
	multiples_selected = [0, 0.15, 0.5, 1.0]
	for f in range(4):
		fig = plt.figure(figsize=(5,5))
		ax  = fig.add_subplot(111, projection='3d')
		#? System 1 -------------------------------------------------------------------------
		ax.plot(states[:frames[f],0], states[:frames[f],1], states[:frames[f],2], lw=0.4,color='C0')
		ax.scatter(states[frames[f],0], states[frames[f],1], states[frames[f],2], c='lightblue', s=35,
				label=label_s1, marker='h', edgecolor='black', zorder=5, linewidth=0.9)
		# ? System 2 ------------------------------------------------------------------------- 
		ax.plot(states_init_2[:frames[f],0], states_init_2[:frames[f],1], states_init_2[:frames[f],2], lw=0.4,color='C1',alpha=0.55)
		ax.scatter(states_init_2[frames[f],0], states_init_2[frames[f],1], states_init_2[frames[f],2], c='orange', 
				s=35, label=label_s2, marker='p', zorder=5, edgecolor='black', linewidth=0.9)
		#? Axis decorations ------------------------------------------------------------------
		ax.view_init(elev=19, azim=-60, roll=0)
		ax.quiver(0, 0, 0, 11, 0, 0, color='r', arrow_length_ratio=0.1,zorder=0)
		ax.quiver(0, 0, 0, -11, 0, 0, color='r', arrow_length_ratio=0.1,zorder=0, linestyle='dashed',alpha=0.7)
		ax.quiver(0, 0, 0, 0, -12.5, 0, color='b', arrow_length_ratio=0.1,zorder=0)
		ax.quiver(0, 0, 0, 0, 12.5, 0, color='b', arrow_length_ratio=0.1,zorder=0, linestyle='dashed',alpha=0.7)
		ax.quiver(0, 0, 0, 0, 0, 30, color='k', arrow_length_ratio=0.05,zorder=0)
		ax.text(12, 0, 0, "x", color='r', fontsize=12, ha='center', va='center')
		ax.text(0, -14, 0, "-y", color='b', fontsize=12, ha='center', va='center')
		ax.text(0, 0, 33, "z", color='k', fontsize=12, ha='center', va='center')
		ax.text(0, 0, -15, f"${multiples_selected[f]}$T", color='k', fontsize=20, ha='center', va='center')
		ax.set_xlabel("X-axis")
		ax.set_ylabel("Y-axis")
		ax.set_zlabel("Z-axis")
		ax.axis('off')
		ax.grid(False)
		ax.set_xlim([-10, 10])
		ax.set_ylim([-10, 10])
		ax.set_zlim([0, 30])
		if f == 0:
			plt.legend(loc='upper right', bbox_to_anchor=(0.45, 0.8))
		plt.tight_layout()
		plt.savefig(f"Final_attractor_{multiples_selected[f]}.pdf")
		plt.cla()
		plt.clf()
		plt.close()
	
	#................................................................ 
	# fig = plt.figure(figsize=(5,5))
	fig, axs = plt.subplots(2, 2, figsize=(8, 8))
	axs[0, 0].axis('off')
	axs[0, 0] = fig.add_subplot(221, projection='3d')
	axs[0, 0].dist = 1
	axs[0, 0].view_init(elev=19, azim=-60, roll=0)
	axs[0, 0].plot(states[:, 0], states[:, 1], states[:, 2], lw=0.4, color='C0')
	axs[0, 0].quiver(0, 0, 0, 11, 0, 0, color='r', arrow_length_ratio=0.1,zorder=0)
	axs[0, 0].quiver(0, 0, 0, -11, 0, 0, color='r', arrow_length_ratio=0.1,zorder=0, linestyle='dashed')
	axs[0, 0].quiver(0, 0, 0, 0, -12.5, 0, color='b', arrow_length_ratio=0.1,zorder=0)
	axs[0, 0].quiver(0, 0, 0, 0, 12.5, 0, color='b', arrow_length_ratio=0.1,zorder=0, linestyle='dashed')
	axs[0, 0].quiver(0, 0, 0, 0, 0, 30, color='k', arrow_length_ratio=0.05,zorder=0)
	axs[0, 0].text(12, 0, 0, "x", color='r', fontsize=12, ha='center', va='center')
	axs[0, 0].text(0, -14.5, 0, "-y", color='b', fontsize=12, ha='center', va='center')
	axs[0, 0].text(0, 0, 31, "z", color='k', fontsize=12, ha='center', va='center')
	axs[0, 0].set_xlabel("X-axis")
	axs[0, 0].set_ylabel("Y-axis")
	axs[0, 0].set_zlabel("Z-axis")
	axs[0, 0].axis('off')
	axs[0, 0].grid(False)
	axs[0, 0].set_xlim(states[:, 0].min(), states[:, 0].max())
	axs[0, 0].set_ylim(states[:, 1].min(), states[:, 1].max())
	axs[0, 0].set_zlim(states[:, 2].min(), states[:, 2].max())

	axs[0, 1].plot(states[:, 0], states[:, 1], lw=0.4, color='C0')
	axs[0, 1].set_title("xy plane")
	axs[0, 1].set_xlabel("x-axis")
	axs[0, 1].set_ylabel("y-axis")
	axs[0, 1].set_xlim([-12, 12])
	axs[0, 1].set_ylim([-12, 12])

	axs[1, 0].plot(states[:, 0], states[:, 2], lw=0.4, color='C0')
	axs[1, 0].set_title("xz plane")
	axs[1, 0].set_xlabel("x-axis")
	axs[1, 0].set_ylabel("z-axis")
	axs[1, 0].set_xlim([-12, 12])
	axs[1, 0].set_ylim([-1, 25])

	axs[1, 1].plot(states[:, 1], states[:, 2], lw=0.4, color='C0')
	axs[1, 1].set_title("yz plane")
	axs[1, 1].set_xlabel("y-axis")
	axs[1, 1].set_ylabel("z-axis")
	axs[1, 1].set_xlim([-12, 12])
	axs[1, 1].set_ylim([-1, 25])

	plt.suptitle("Rossler Attractor Projections",fontsize=18)
	plt.tight_layout()
	plt.savefig("Final_attractor_grid.pdf")
	plt.cla()
	plt.clf()
	plt.close()
	print("")
	#.......................................................
	if GIF_FIGURE:
		print("\nCreating GIF.")
		frame_time 		= 0.5  				#. seconds per frame
		frame_time_ms 	= frame_time * 100  #. seconds to milliseconds
		plot_suffix     = 'rossler_attractor_'
		gif_name 		= 'Rossler'
		start_time_gif	= time.time()
		sorted_file 	= f"printf '%s\n' {plot_suffix}*.pdf | sort -V > sorted_figures.txt"
		string_gif 		= f'magick -density 200 -delay {frame_time_ms} -loop 0 @sorted_figures.txt -colors 256 {gif_name}.gif'
		print(f'Time per frame in GIF:         {frame_time} s')
		subprocess.run(sorted_file, shell=True)
		subprocess.run(string_gif, shell=True)
		print(f'GIF created in:                {time.time() - start_time_gif:.2f} s')
		print(f'Removing {plot_suffix}*.pdf and sorted_figures.txt\n')
		subprocess.run(f'rm *{plot_suffix}*.pdf sorted_figures.txt', shell=True)
#.......................................................
end_time_global = time.time()
wall_time = end_time_global - start_time_global
if wall_time < 60:
	print(f"Total wall time (hrs:min:s):   00:00:{int(wall_time):02} s")
elif wall_time < 3600:
	minutes = int(wall_time // 60)
	seconds = int(wall_time % 60)
	print(f"Total wall time (hrs:min:s):   00:{minutes:02}:{seconds:02}")
else:
	hours = int(wall_time // 3600)
	minutes = int((wall_time % 3600) // 60)
	seconds = int(wall_time % 60)
	print(f"Total wall time (hrs:min:s):   {hours:02}:{minutes:02}:{seconds:02} hr:min:s")