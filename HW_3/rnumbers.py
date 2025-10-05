# Random number generator
# Author: Homero Reyes
# Date: 2025-10-05

from 	matplotlib import pyplot 	as plt 
import 	numpy 						as np
import 	random
import 	time

DEBUG 				= True

generate 		= 1000
distribution 	= []
bins 			= [20,50,100]
random.seed(time.time())
for i in range(generate):
	r_i = random.random()
	distribution.append(r_i)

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

