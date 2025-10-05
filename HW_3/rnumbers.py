# Random number generator
# Author: Homero Reyes
# Date: 2025-10-05

from 	matplotlib import pyplot 	as plt 
import 	numpy 						as np
import 	random
import 	time

DEBUG 				= True
PART				= 1
generate 		= 1000
distribution 	= []
bins 			= [20,50,100]
sigma 			= 1.0
random.seed(time.time())

if PART == '1':
	print('Uniform distribution') if DEBUG else None
	for i in range(generate):
		r_i = random.random()
		distribution.append(r_i)

if PART == '2':
	print('Gaussian distribution') if DEBUG else None
	while len(distribution) < generate:
		r_i = random.random()
		inverse_transform = (-2.0 * sigma**2 * np.log(r_i * sigma * np.sqrt(2.0 * np.pi)))**0.5
		# print(f'r_i: {r_i:.3f} -> inverse_transform: {inverse_transform:.3f}') if DEBUG else None
		if not np.isnan(inverse_transform):
			distribution.append(inverse_transform)
	print(f'End of loop. Generated {len(distribution)} random numbers.') if DEBUG else None
#* Distribution plot ------

plt.figure(1).set_figwidth(5)
for indx,bin_n in enumerate(bins):
	plt.hist(distribution, bins=bin_n, alpha=1, label=bin_n,zorder=indx)
plt.title(f'Probability Distribution. {generate} random numbers')
# plt.xlim(0,1)
plt.xlabel('Value')
plt.ylabel('Counts')
plt.legend(title='# of Bins')
plt.savefig('Random_Number_Distribution.pdf')
plt.cla()
plt.clf()
plt.close()

