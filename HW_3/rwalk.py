# Random walk sript
# Author: Homero Reyes
# Date: 2025-10-05

from 	matplotlib import pyplot 	as plt 
import 	numpy 						as np
import 	random
import 	time
import 	argparse

#* Parameters ------
argparser 			= argparse.ArgumentParser(description='Random Walk Simulation')
argparser.add_argument('--part', type=str, default='1')
args 				= argparser.parse_args()
#* Constants ------
random.seed(time.time())
DEBUG 				= True
PART				= args.part
steps 				= int(1e2)
final_positions 	= np.zeros((steps, 2))
#* Random Walk ------
for step_i in range(steps):
	if step_i == 0:
		position_i = [0,0]
		final_positions[step_i] = position_i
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
		final_positions[step_i] = position_i
	print(f' Step {step_i}: {position_i}') if DEBUG else None
#* Plot ------
max_x, max_y 	= np.max(final_positions, axis=0)
min_x, min_y 	= np.min(final_positions, axis=0)
select_x_lims 	= max(abs(max_x), abs(min_x)) + 1
select_y_lims 	= max(abs(max_y), abs(min_y)) + 1
plt.figure(1).set_figwidth(5)
plt.plot(final_positions[:,0], final_positions[:,1], marker='o', 
		markersize=6, fillstyle='none', linestyle='-', linewidth=1)
plt.title('2D Random Walk')
plt.xlabel('X')
plt.ylabel('Y')
plt.axhline(0, color='black',linewidth=0.5, ls='--')
plt.axvline(0, color='black',linewidth=0.5, ls='--')
plt.xlim(-select_x_lims, select_x_lims)
plt.ylim(-select_y_lims, select_y_lims)
# plt.axis('equal')
plt.tight_layout()
plt.savefig('Random_Walk.pdf')
plt.cla()
plt.clf()
plt.close()