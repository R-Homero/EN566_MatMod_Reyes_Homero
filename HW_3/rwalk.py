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
x_squared_normalized = x_squared / steps
x_squared_average_list = []
y_squared_average_list = []
r_squared_average_list = []
plt.figure(2, figsize=(5,6))
for column_i in range(x_squared_normalized.shape[1]):
	x_squared_average, y_squared_average = np.mean(x_squared_normalized[:,column_i], axis=0)
	r_squared_average = np.mean(x_squared_normalized[:,0] + x_squared_normalized[:,1])
	r_squared_average = np.mean(x_squared_normalized[:,column_i][:,0] + x_squared_normalized[:,column_i][:,1])
	x_squared_average_list.append(x_squared_average)
	y_squared_average_list.append(y_squared_average)
	r_squared_average_list.append(r_squared_average)
#. .................................
plt.subplot(3,1,1)
plt.plot(range(steps), x_squared_average_list, marker='^', markersize=5, fillstyle='none', linestyle='dotted', linewidth=1, label=r'$\langle x^2 \rangle$',color='C0')
plt.xlim(0,steps)
plt.xticks([i for i in np.arange(0,steps+20,20)], labels=[])
plt.ylabel(r'$\langle x^2 \rangle$')
plt.tick_params(axis='both', direction='inout', length=6, right=True,top=True)
#. .................................
plt.subplot(3,1,2)
plt.plot(range(steps), y_squared_average_list, marker='s', markersize=5, fillstyle='none', linestyle='dotted', linewidth=1, label=r'$\langle y^2 \rangle$',color='C1')
plt.ylabel(r'$\langle y^2 \rangle$')
plt.xlim(0,steps)
plt.xticks([i for i in np.arange(0,steps+20,20)], labels=[])
plt.xticks(fontsize=10)
plt.tick_params(axis='both', direction='inout', length=6, right=True,top=True)
#. .................................
plt.subplot(3,1,3)
plt.plot(range(steps), r_squared_average_list, marker='o', markersize=5, fillstyle='none', linestyle='dotted', linewidth=1, label=r'$\langle x^2 + y^2 \rangle$',color='C2')
plt.ylabel(r'$\langle r^2 \rangle$')
plt.xlabel('Time [step]', fontsize=14)
plt.xticks(fontsize=10)
plt.tick_params(axis='both', direction='inout', length=6, right=True,top=True)
#. .................................
plt.suptitle(r'Mean squared distances vs. Steps')
plt.tight_layout()
plt.savefig('x_squared_vs_steps.pdf')
plt.cla()
plt.clf()
plt.close()
#* Plot <i^2> vs. steps ------
plot_data = {'x': x_squared_average_list, 'y': y_squared_average_list, 'r': r_squared_average_list}
color_map = {'x':'C0', 'y':'C1', 'r':'C2'}
for i in ['x','y','r']:
	plt.figure(3).set_figwidth(4.5)
	plt.plot(range(steps), plot_data[i], marker='o', markersize=5, fillstyle='none', linestyle='dotted', linewidth=1,color=color_map[i])
	plt.xlabel('Time [step]', fontsize=14)
	plt.ylabel(f'$\langle {i}^2 \\rangle$', fontsize=14)
	plt.xlim(0,steps)
	plt.ylim(0, np.max(plot_data[i])+.05)
	plt.tick_params(axis='both', direction='inout', length=6, right=True,top=False,labelsize=10)
	plt.title(f'$\langle {i}^2 \\rangle$ vs. Steps')
	plt.tight_layout()
	plt.savefig(f'{i}_squared_vs_steps.pdf')
	plt.cla()
	plt.clf()
	plt.close()
#* Plot <x> vs. steps ------
f_avg_x = []
f_avg_y = []
r_avg 	= []
plt.figure(3).set_figwidth(5)
for column_i in range(final_positions.shape[1]):
	final_positions_average_x, final_positions_average_y = np.mean(final_positions[:,column_i], axis=0)
	r_average 	= np.mean(np.sqrt(final_positions_average_x**2 + final_positions_average_y**2))
	f_avg_x.append(final_positions_average_x)
	f_avg_y.append(final_positions_average_y)
	r_avg.append(r_average)
#. .................................
plt.plot(range(steps), f_avg_x, marker='^', markersize=5, fillstyle='none', linestyle='dotted', linewidth=1,label=r'$\langle x \rangle$',color='C0')
plt.plot(range(steps), f_avg_y, marker='s', markersize=5, fillstyle='none', linestyle='dotted', linewidth=1,label=r'$\langle y \rangle$',color='C1')
plt.plot(range(steps), r_avg, marker='o', markersize=5, fillstyle='none', linestyle='dotted', linewidth=1,label=r'$\langle r \rangle$',color='C2')
plt.xlabel('Time [step]', fontsize=14)
plt.ylabel(r'Average displacement', fontsize=14)
plt.xlim(0,steps)
plt.tick_params(axis='both', direction='inout', length=6, right=True,top=False,labelsize=10)
plt.legend(edgecolor='black', fontsize=10,fancybox=True)
plt.title(r'Displacement per time')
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

