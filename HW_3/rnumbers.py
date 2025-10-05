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
	for i in range(generate):
		r_i = random.random()
		distribution.append(r_i)

if PART == '2':
	for i in range(generate):
		r_i = random.random()
		inverse_transform = (-2.0 * sigma**2 * np.log(r_i * sigma * np.sqrt(2.0 * np.pi)))**0.5
		distribution.append(inverse_transform)
#* Distribution plot ------

plt.figure(1).set_figwidth(5)
for bin_n in bins:
	plt.hist(distribution, bins=bin_n, alpha=0.5, label=bin_n)
plt.title(f'Probability Distribution. {generate} random numbers')
plt.xlim(0,1)
plt.xlabel('Value')
plt.ylabel('Counts')
plt.legend(title='# of Bins')
plt.savefig('Random_Number_Distribution.pdf')
plt.cla()
plt.clf()
plt.close()

