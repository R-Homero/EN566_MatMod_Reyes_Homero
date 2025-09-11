import numpy 				as np
import pandas 				as pd
import matplotlib.pyplot 	as plt
import argparse
import sys

argument_parser = argparse.ArgumentParser(description='Read arguments to plot function')
argument_parser.add_argument('--function', type=str, action='store',default=False)
argument_parser.add_argument('--write', type=str, action='store',default=False)
argument_parser.add_argument('--read_from_file', type=str, action='store',default=False)
argument_parser.add_argument('--print', type=str, action='store',default=False)
args_selected 	= argument_parser.parse_args()

#? Is there a data table to read and plot?
if args_selected.read_from_file: 
	data_df 			= pd.read_csv(args_selected.read_from_file, header=0, sep='\s+')
else:
	print('No data provided.')
	exit()

#? Is the function argument a list?
# if not args_selected.function:
if args_selected.function:
	if ',' in args_selected.function:
		functions 			= args_selected.function.split(',')
	elif ' ' in args_selected.function:
		functions 			= args_selected.function.split(' ')
	else:
		functions 			= [args_selected.function]
else:
	functions = data_df.columns.tolist()[1:]

#? Create array to store the selected data 
x_values 				= np.arange(-10,10.05,0.05)
data_array 				= np.empty(shape=(len(x_values),len(functions)+1))
data_array[:,0] 		= x_values

#? Plot 
if args_selected.print:
	#? Is the print argument a list?
	if ',' in args_selected.print:
		print_plots 		= args_selected.print.split(',')
	elif ' ' in args_selected.print:
		print_plots 		= args_selected.print.split(' ')
	else:
		print_plots 		= [args_selected.print]
	
	for idx,function_i in enumerate(functions):
		plt.plot(x_values,data_df[function_i],label=function_i)
		data_array[:,idx+1] = data_df[function_i]

	#? Format the plot 
	plt.tick_params(axis='both', direction='inout', length=6)
	plt.xlim([-10,10])
	plt.xlabel('x',fontsize=14)
	plt.ylabel('f(x)',fontsize=14)
	plt.legend(title='Function(s)',loc=[1.05,0.75],frameon=True,edgecolor='black')
	plt.title('f(x) for x=[-10,10]')
	plt.tight_layout()
	for plt_type in print_plots:
		plt.savefig('function_plot.' + plt_type)

#? Write data to file 
if args_selected.write:
	f_data 					= open(args_selected.write,'w')
	#. File header 
	function_names			= [f_i + '(x)' for f_i in functions]
	function_names 			= '\t'.join(functions) + '\n'
	f_data.write(f"# x  \t{function_names}")
	for d_i in range(data_array.shape[0]):
		line_i 				= ('\t').join([f"{data_array[d_i,i]:.4f}" for i in range(data_array.shape[1])])
		line_i 				= line_i + '\n'
		f_data.write(line_i)
	f_data.close()
