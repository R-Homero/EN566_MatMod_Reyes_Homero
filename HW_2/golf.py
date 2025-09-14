import numpy 				as np
import pandas 				as pd
import matplotlib.pyplot 	as plt
import argparse
import sys

argument_parser = argparse.ArgumentParser(description='Obtain angle to calculate trajectory')
argument_parser.add_argument('--plot', type=str, action='store',default='45')
args_selected 	= argument_parser.parse_args()