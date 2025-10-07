# Random walk sript
# Author: Homero Reyes
# Date: 2025-10-05

from 	matplotlib import pyplot 	as plt 
import 	numpy 						as np
import 	random
import 	time
import 	argparse
import 	subprocess

#* Parameters ------
argparser 			= argparse.ArgumentParser(description='Random Walk Simulation')
argparser.add_argument('--part', type=str, default='1')
args 				= argparser.parse_args()
#* Constants ------
random.seed(time.time())
DEBUG 				= False
GIF_FIG				= False
WALK_FIG			= False
PART				= args.part
steps 				= int(1e2)
total_walks 		= 1e4
final_positions 	= np.zeros((int(total_walks), steps, 2))
x_squared 			= np.zeros((int(total_walks), steps, 2))
print(f'Debug mode:                    {DEBUG}')
print(f'GIF figure generation:         {GIF_FIG}')
#* Random Walk ------
for walk_i in range(int(total_walks)):
	for step_i in range(steps):
		if step_i == 0:
			position_i = [0,0]
			final_positions[step_i] = position_i
			x_squared[step_i] = position_i[0]**2
		else:
			rand_direction = random.random()
			if rand_direction < 0.25:
				print(f'Jump: - x') if DEBUG else None
				position_i[0] -= 1
			elif 0.25 <= rand_direction < 0.5:
				print(f'Jump: + x') if DEBUG else None
				position_i[0] += 1
			elif 0.5 <= rand_direction < 0.75:
				print(f'Jump: - y') if DEBUG else None
				position_i[1] -= 1
			else:
				print(f'Jump: + y') if DEBUG else None
				position_i[1] += 1
			final_positions[walk_i, step_i] = position_i
			x_squared[walk_i, step_i] = [position_i[0]**2, position_i[1]**2]
		print(f' Step {step_i}: {position_i}') if DEBUG else None
x_squared_normalized = x_squared / steps
#* Plot ------
walk_number 				= random.randint(0, int(total_walks)-1) 
final_positions_selected 	= final_positions[walk_number]
max_x, max_y 				= np.max(final_positions_selected, axis=0)
min_x, min_y 				= np.min(final_positions_selected, axis=0)
select_x_lims 				= max(abs(max_x), abs(min_x)) + 1
select_y_lims 				= max(abs(max_y), abs(min_y)) + 1
if WALK_FIG:
	#? Select one of the random walks and plot trajectory
	plt.figure(1).set_figwidth(5)
	plt.plot(final_positions_selected[:,0], final_positions_selected[:,1], marker='p', 
			markersize=6, fillstyle='none', linestyle='-', linewidth=1)
	plt.title('2D Random Walk')
	plt.xlabel('X')
	plt.ylabel('Y')
	plt.axhline(0, color='black',linewidth=0.5, ls='--')
	plt.axvline(0, color='black',linewidth=0.5, ls='--')
	plt.xlim(-select_x_lims, select_x_lims)
	plt.ylim(-select_y_lims, select_y_lims)
	plt.tight_layout()
	plt.savefig('Random_Walk.pdf')
	plt.cla()
	plt.clf()
	plt.close()
#* Plot <x^2> vs. steps ------
plt.figure(2).set_figwidth(5)
plt.plot(range(steps), x_squared_normalized[:,0], marker='^', markersize=5, fillstyle='none', linestyle='dotted', linewidth=1, label=r'$\langle x^2 \rangle$')
plt.plot(range(steps), x_squared_normalized[:,1], marker='s', markersize=5, fillstyle='none', linestyle='dotted', linewidth=1, label=r'$\langle y^2 \rangle$')
plt.plot(range(steps), x_squared_normalized[:,0] + x_squared_normalized[:,1], marker='o', markersize=5, fillstyle='none', linestyle='dotted', linewidth=1, label=r'$\langle x^2 + y^2 \rangle$')
plt.legend(edgecolor='black', fontsize=10,fancybox=True)
plt.title(r'$\langle x^2 \rangle$ vs. Steps')
plt.xlabel('Time [step]')
plt.ylabel(r'$\langle x^2 \rangle$')
plt.tight_layout()
plt.savefig('x_squared_vs_steps.pdf')
plt.cla()
plt.clf()
plt.close()
#* Plot <x> vs. steps ------
plt.figure(3).set_figwidth(5)
plt.plot(range(steps), np.sqrt(final_positions[:,0]**2 + final_positions[:,1]**2), marker='o', markersize=5, fillstyle='none', linestyle='dotted', linewidth=1,label=r'$\sqrt{x^2 + y^2}$')
plt.plot(range(steps), final_positions[:,0], marker='o', markersize=5, fillstyle='none', linestyle='dotted', linewidth=1,label=r'$x$')
plt.plot(range(steps), final_positions[:,1], marker='o', markersize=5, fillstyle='none', linestyle='dotted', linewidth=1,label=r'$y$')
plt.legend(edgecolor='black', fontsize=10,fancybox=True)
plt.title(r'$\langle x\rangle$ vs. Steps')
plt.xlabel('Time [step]')
plt.ylabel(r'$\langle x\rangle$')
plt.tight_layout()
plt.savefig('x_vs_steps.pdf') 
if GIF_FIG:
	for step_i in range(steps):
		plt.figure(2).set_figwidth(5)
		plt.plot(final_positions_selected[:step_i+1,0], final_positions_selected[:step_i+1,1], marker='p',
				markersize=7, fillstyle='none', linestyle='-', linewidth=1)
		plt.title(f'2D Random Walk - Step {step_i}')
		plt.xlabel('X')
		plt.ylabel('Y')
		plt.axhline(0, color='black',linewidth=0.5, ls='--')
		plt.axvline(0, color='black',linewidth=0.5, ls='--')
		plt.xlim(-select_x_lims, select_x_lims)
		plt.ylim(-select_y_lims, select_y_lims)
		plt.tight_layout()
		plt.savefig(f'RW_Step_{step_i:03d}.pdf')
		plt.cla()
		plt.clf()
		plt.close()

	print(f'\nCreating rwalk.gif') 
	frame_time 		= 0.5  				#. seconds per frame
	frame_time_ms 	= frame_time * 100  #. seconds to milliseconds
	gif_name 		= 'rwalk'
	start_time_gif	= time.time()
	sorted_file 	= "printf '%s\n' RW_Step_*.pdf | sort -V > sorted_figures.txt"
	string_gif 		= f'magick -density 200 -delay {frame_time_ms} -loop 0 @sorted_figures.txt -colors 256 {gif_name}.gif'
	print(f'Time per frame in GIF:         {frame_time} s')
	subprocess.run(sorted_file, shell=True)
	subprocess.run(string_gif, shell=True)
	print(f'GIF created in:                {time.time() - start_time_gif:.2f} s')
	print(f'Removing RW_Step_*.pdf and sorted_figures.txt')
	subprocess.run('rm *RW_Step_*.pdf sorted_figures.txt', shell=True)

