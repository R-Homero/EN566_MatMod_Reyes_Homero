# 1D Diffusion
# Author: Homero Reyes
# Date: 2025-10-07

from    scipy.optimize          import curve_fit
from 	matplotlib 				import pyplot 		as plt
from 	random 					import randrange
import 	numpy 					as np
import 	subprocess
import 	argparse
import  warnings
import 	time
warnings.filterwarnings("ignore")

DEBUG       = True
GIF_FIG     = False
print(f'Debug mode:                    {DEBUG}')
print(f'GIF figure generation:         {GIF_FIG}. Set GIF_FIG to True to create GIF file.')
def gaussian(x, A, mu, sigma, y0):
    gaussian_function = A * np.exp(-((x - mu) ** 2) / (2 * sigma ** 2)) + y0
    return gaussian_function
def percent_difference(calculated, theoretical):
    p_difference = abs((calculated - theoretical) / theoretical) * 100
    return p_difference
#? System parameters
L           = 50        #. system size
ntimesteps  = 100000    #. number of time steps
time_step   = 0.001     #. time step in seconds
D           = 2         #. diffusion constant in cm^2/s
dx          = 0.1       #. bin size in cm
step_plot   = 20000     #. steps between plots
npoints     = int(L/dx)
C           = np.zeros(npoints)
Cnew        = np.zeros(npoints)
#? Initial configuration
C[npoints//2-int(5/dx):npoints//2+int(5/dx)] = 1
c_original  = C
if DEBUG and GIF_FIG:
    print(f'\n1D Diffusion Simulation')
    print(f'WARNING: This script requires ImageMagick to create the Equipotential.gif file.')
    print(f'WARNING: Creating the GIF file increases execution time.')
if DEBUG:
    print(f'\nBox widht:           {int(5/dx)*2*dx} cm')
    print(f'Diffusion constant:  {D} cm^2/s')
    print(f'Number of points:    {npoints}')
    print(f'Number of timesteps: {ntimesteps}')
    print(f'Spatial step dx:     {dx} cm')
    print(f'Time step:           {time_step} s\n')
    #? Plot initial concentration profile
    x_limit     = 25
    x           = np.linspace(-x_limit,x_limit,npoints)
    plt.figure(1).set_figwidth(4.5)
    plt.plot(x,C,linestyle = "dashdot",label=r'$C_0$',color='k')
    plt.xlabel("Position")
    plt.ylabel("Concentration C")
    plt.xlim(-x_limit,x_limit)
    plt.ylim(-0.001,1.05)
    plt.title("Initial Concentration Profile")
    plt.tick_params(axis='both', direction='inout', length=6, right=True)
    plt.tight_layout()
    plt.savefig('Initial_concentration_profile.pdf')
    plt.cla()
    plt.clf()
    plt.close()
#? Calculate diffusion
start_time      = time.time()
steps_selected  = np.array([[1,10000],[2,15000],[3,20000],[4,25000],[5,30000]])
for t_i in range(ntimesteps):
    D_delta_t           = (time_step * D) / (dx**2)
    #? Legend to identify sliced elements:
    #. x_i              = '1:npoints-1'
    #. x_i_plus_1       = '2:npoints'
    #. x_i_minus_1      = '0:npoints-2'
    Cnew[1:npoints-1]   = C[1:npoints-1] + D_delta_t * (C[2:npoints] + C[0:npoints-2] - 2 * C[1:npoints-1])
    #? x_i_minus_1 does not exist when evaluating x_i = 0 (first element)
    Cnew[0]             = C[0]           + D_delta_t * (C[1] - C[0])
    #? x_i_plus_1 does not exist when evaluating x_i = npoints-1 (last element)
    Cnew[npoints-1]     = C[npoints-1]   + D_delta_t * (C[npoints-2] - C[npoints-1])
    #? Update concentration to the new time step
    delta_C             = Cnew - C
    C                   = C + delta_C
    #. Plot every 300 time steps for GIF
    if GIF_FIG and t_i % 300 == 0 and t_i > 0:
        plt.figure(2).set_figwidth(5)
        plt.plot(x,c_original,linestyle = "dashdot",label=r'$C_0$',color='k',zorder=2)
        plt.plot(x,C,alpha=0.8,color='C0',zorder=1)
        plt.xlabel("Position")
        plt.ylabel("Concentration C")
        plt.xlim(-x_limit,x_limit)
        plt.ylim(-0.001,1.05)
        plt.tight_layout()
        plt.savefig(f'Diffusion_{t_i}.pdf')
        plt.cla()
        plt.clf()
        plt.close()
    if t_i % step_plot == 0:
        plt.figure(3).set_figwidth(4.5)
        plt.plot(x,C,alpha=0.8,zorder=1,label=f'{t_i*time_step:.0f}')
    if t_i in steps_selected[:,1]:
        plt.figure(4)
        subplot_idx = steps_selected[np.where(steps_selected[:,1] == t_i)[0][0]][0]
        plt.subplot(1,5,subplot_idx)
        plt.plot(x,C,alpha=1,zorder=1,linewidth=1.5,color='k')
        #? Fit to Gaussian
        variance = np.sqrt(2*D*t_i*time_step)
        #. .................................
        # * Fit parameters (initial guess)
        A_guess     = 1     #. Amplitude
        mu_guess    = 0     #. Mean (mu)
        sigma_guess = 2     #. variance (sigma)
        y0_guess    = 0     #. Offset
        p0          = [A_guess, mu_guess, sigma_guess, y0_guess]
        params, covariance = curve_fit(gaussian, x, C, p0=p0)
        if DEBUG:
            print(f'Fit @ time: {t_i*time_step:.0f} s')
            print(f'Variance (theoretical): {variance:.3f}')
            print(f'  - A     = {params[0]:.3f}')
            print(f'  - mu    = {params[1]:.3f}')
            print(f'  - sigma = {params[2]:.3f}')
            print(f'  - y0    = {params[3]:.3f}')
            print('-'*30)
        A_fit, mu_fit, sigma_fit, y0_fit = params
        x_fit   = np.linspace(-10, 10, 30)
        C_fit   = gaussian(x_fit, A_fit, mu_fit, sigma_fit, y0_fit)
        plt.plot(x_fit, C_fit, color='r', linestyle='--', label=f'$\sigma={params[2]:.2f}$',
                zorder=3,linewidth=1.4,marker='^',fillstyle='none',markersize=3.5,alpha=0.8)
        #. .................................
        #? Line to add calculated variance value to plot
        # factor    = 1 / (variance * np.sqrt(2 * np.pi))
        x = np.linspace(-10, 10, npoints)
        gaussian_direct = np.exp(-((x)**2) / (2 * variance**2))
        gaussian_direct -= (np.min(gaussian_direct) - np.min(C))
        plt.plot(x, gaussian_direct, color='r', zorder=2,linewidth=0,label=f'$\sigma_T={variance:.2f}$')
        #. .................................
        plt.legend(fontsize=8,loc='upper right',framealpha=0)
        plt.xlim(-10,10)
        plt.ylim(-0.001,1.15)
        plt.xlabel("Position", fontsize=14)
        plt.ylabel("Concentration C",fontsize=14) if subplot_idx == 1 else plt.ylabel("")
        plt.tick_params(axis='both', direction='inout', length=6, right=True)
        plt.xticks(fontsize=10)
        plt.yticks(fontsize=10)
        plt.title(f'$t={t_i*time_step:.1f}$ s')
        if subplot_idx != 1:
            plt.yticks(np.arange(0,1.2,0.2),labels=[])
end_time                = time.time()
elapsed_time            = end_time - start_time
print(f"Elapsed time: {elapsed_time:.2f} seconds\n")
#? Plot concentration profiles at different steps
plt.figure(3).set_figwidth(5)
plt.xlabel("Position")
plt.ylabel("Concentration C")
plt.xlim(-10,10)
plt.ylim(-0.001,1.05)
plt.tick_params(axis='both', direction='inout', length=6, right=True)
plt.legend(frameon=True,edgecolor='black',fontsize=10,loc='upper right',title='Time [s]')
plt.tight_layout()
plt.savefig('Diffusion_evolution.pdf')
plt.cla()
plt.clf()
plt.close()
#? Plot subplots with Gaussian fit
plt.figure(4).set_figwidth(10)
plt.tight_layout()
plt.savefig('Diffusion_subplots.pdf')
plt.cla()
plt.clf()
plt.close()
#? Create GIF option
if GIF_FIG:
    print(f'\nCreating diffusion.gif')
    frame_time 		= 0.3  				#. seconds per frame
    frame_time_ms 	= frame_time * 100  #. seconds to milliseconds
    plot_suffix     = 'Diffusion_'
    gif_name 		= 'Diff'
    start_time_gif	= time.time()
    sorted_file 	= f"printf '%s\n' {plot_suffix}*.pdf | sort -V > sorted_figures.txt"
    string_gif 		= f'magick -density 200 -delay {frame_time_ms} -loop 0 @sorted_figures.txt -colors 256 {gif_name}.gif'
    print(f'Time per frame in GIF:         {frame_time} s')
    subprocess.run(sorted_file, shell=True)
    subprocess.run(string_gif, shell=True)
    print(f'GIF created in:                {time.time() - start_time_gif:.2f} s')
    print(f'Removing {plot_suffix}*.pdf and sorted_figures.txt')
    subprocess.run(f'rm *{plot_suffix}*.pdf sorted_figures.txt', shell=True)