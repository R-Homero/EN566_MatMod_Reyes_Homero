# Ising numerical solver
# Author: Homero Reyes
# Date: 2025-10-30

import numpy as np
import matplotlib.pyplot as plt
import random
import time


DEBUG = True
PART = 1

#* Parameters
J = 1.5		 #. Interaction strength
if PART == 1:
	lattice_size = [50]
elif PART == 2:
	lattice_size = [5,10,20,30,40,50]

grid = np.zeros((lattice_size,lattice_size), dtype=int)
for x_i in range(lattice_size):
	for y_i in range(lattice_size):
		grid[x_i][y_i] = random.choice([-1, 1])
print(grid)
