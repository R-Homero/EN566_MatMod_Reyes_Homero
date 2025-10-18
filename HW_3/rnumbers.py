# Random number generator
# Author: Homero Reyes
# Date: 2025-10-05

from 	matplotlib import pyplot 	as plt 
import 	numpy 						as np
import 	random
import 	time
import 	argparse
import 	warnings
warnings.filterwarnings("ignore")

#* Parameters ------
argparser 			= argparse.ArgumentParser(description='Random Number Generator')
argparser.add_argument('--part', type=str, default='1')
args 				= argparser.parse_args()
DEBUG 				= True
PART				= args.part
print(f'\nRunning Part {PART}\n') if DEBUG else None
def linear_generator(A,C,M,seed,number_of_values):
	distribution 		= []
	while len(distribution) < generate:
		factor 		= A * seed + C
		seed 		= factor % M
		r_i_norm	= seed/M
		distribution.append(r_i_norm)
	return distribution

def inverse_transform_sampling(sample, sigma,number_of_values):
	distribution = []
	for r_i in number_sample:
		inverse_transform = (-2.0 * sigma**2 * np.log(r_i * sigma * np.sqrt(2.0 * np.pi)))**0.5
		if not np.isnan(inverse_transform):
			distribution.append(inverse_transform)
		if len(distribution) == generate:
			break
	return distribution
#* Constants ------ 
generate 			= int(1e6)
distribution 		= []
bins 				= [20,50,100]
sigma 				= 1.0
modulus 			= 2**32
multiplier_a 		= 1664525
increment_c 		= 1013904223
random.seed(time.time())
#* Distribution ------ 
if PART == '1':
	print('Uniform distribution') if DEBUG else None
	max 			= 2.2
	tick_separation = 0.4
		
	r_i 			= random.random()
	distribution 	= linear_generator(A 	= multiplier_a,
									C 		= increment_c,
									M 		= modulus,
									seed 	= r_i,
									number_of_values = generate)

if PART == '2':
	print('Gaussian distribution') if DEBUG else None
	max 			= 1.2
	tick_separation = 0.2
	r_i 			= random.random()
	number_sample 	= linear_generator(A 	= multiplier_a,
									C 		= increment_c,
									M 		= modulus,
									seed 	= r_i,
									number_of_values = generate*100)
	distribution = inverse_transform_sampling(sample 	= number_sample,
											sigma 		= sigma,
											number_of_values = generate)
	print(f'First loop generated: {len(distribution)} samples.') if DEBUG else None
	if len(distribution) < generate:
		print(f'Missing:              {generate - len(distribution)} samples.') if DEBUG else None
		while len(distribution) < generate:
			r_i 			= random.random()
			generate_new 	= (generate - len(distribution))* 100
			missing_samples = linear_generator(A 	= multiplier_a,
											C 		= increment_c,
											M 		= modulus,
											seed 	= r_i,
											number_of_values = generate_new)
			new_distribution = inverse_transform_sampling(sample 	= missing_samples,
														sigma 		= sigma,
														number_of_values = generate_new)
			distribution.extend(new_distribution)
		if len(distribution) > generate:
			distribution = distribution[:generate]
	print(f'End of loop. Generated {len(distribution)} random numbers.\n') if DEBUG else None
#* Plot ------
tick_positions 		= np.arange(0, max, tick_separation)
plt.figure(1).set_figwidth(6.8)
for indx,bin_n in enumerate(bins):
	plt.subplot(1,3,indx+1)
	plt.hist(distribution, bins=bin_n, alpha=0.8, zorder=indx, color='C'+str(indx), density=True)
	#. Gaussian ...................................
	if PART == '2':
		mu 			= 1
		variance 	= np.var(distribution)
		sigma 		= np.sqrt(variance)
		if DEBUG:
			print(f'Fit parameter for {bin_n} bins:')
			print(f'  - Mean:     {mu:.6f}')
			print(f'  - Variance: {variance:.6f}')
			print(f'  - Sigma:    {np.sqrt(variance):.6f}')
			print('-'*25)
		x			= np.linspace(-5,5, 50)
		gaussian 	= (1 / (sigma * np.sqrt(2 * np.pi))) * np.exp(-0.5 * ((x - mu) / sigma) ** 2)
		plt.figure(1)
		plt.plot(x, gaussian, color='k', linewidth=1.5, label='Gaussian Fit',marker='o',fillstyle='none',markersize=3.5,alpha=0.6)
		plt.ylim(0, tick_positions[-1])
		plt.axvline(mu, color='r', linestyle='--', label='Mean (μ)', linewidth=0.9)
		plt.xlim(0, 5)
	# ............................................
	elif PART == '1':
		plt.xlim(0, 1)
	if indx == 0:
		plt.ylabel('P(x)', fontsize=14)
		plt.yticks(tick_positions,fontsize=10)
	elif indx == 2:
		plt.legend(fontsize=8,loc='upper right',framealpha=0)
		plt.yticks(tick_positions, labels=[])
		plt.ylabel('')
	else:
		plt.ylabel('')
		plt.yticks(tick_positions, labels=[])
	plt.xlabel('Value', fontsize=14)
	plt.xticks(fontsize=10)
	plt.tick_params(axis='both', direction='inout', length=6, right=True)
	plt.ylim(0, tick_positions[-1])
	plt.title(f'{bin_n} Bins')
plt.suptitle(f'Probability Distribution of {generate} random numbers', fontsize=14)
plt.savefig(f'Random_Number_Distribution_{generate}_part_{PART}.pdf')
plt.tight_layout()
plt.cla()
plt.clf()
plt.close()