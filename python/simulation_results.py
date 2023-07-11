"""

"""
import os
import numpy as np
import matplotlib.pyplot as plt
from numba import njit
from scipy.fft import fft, ifft
from scipy.optimize import curve_fit
from scipy.integrate import cumtrapz
import scipy.stats
import csv
import numpy as np

# define the system for a liquid
tobs=5.
lat_size= 17
delt = 0.002 #time resolution
length = 20.
area= length**2
sigma = np.sqrt(0.45) #initial root temp
T_desired = sigma ** 2 
friction_coef = 1.

sampling = 0.1
tau = int(tobs / sampling) # sampling frequency  
steps = int(tobs / delt) # total timesteps
insteps = int(tobs / sampling) # sampling timesteps 
N = lat_size * lat_size # number of particles defined by square matrix 
rho = N / area # total density of the system

def simulation_results(PATH=os.path.join(os.getcwd(), '..', 'data', 'results')):
    # Construct file paths
    positions_path = os.path.join(PATH, 'positions.txt')
    velocities_path = os.path.join(PATH, 'velocities.txt')
    ke_path = os.path.join(PATH, 'KE.txt')
    pe_path = os.path.join(PATH, 'PE.txt')
    t_path = os.path.join(PATH, 'T.txt')

    # Read KE, PE, T, velocity, and position
    ke = np.loadtxt(ke_path)
    pe = np.loadtxt(pe_path)
    T = np.loadtxt(t_path)
    positions_raw = np.loadtxt(positions_path)
    velocities_raw = np.loadtxt(velocities_path)

    # Reshape the data into a 3D array: (timesteps, particles, 2)
    positions = positions_raw.reshape(-1, N, 2)
    velocities = velocities_raw.reshape(-1, N, 2)

    return ke, pe, positions, velocities, T
# NOTE: issue with normalizing data. Check to see how the data is being normalized here and return 
def vvacf(dat):
    """
    Computes the velocity autocorrelation function (VACF) of a system of particles.
    Data input is windowed using the Hanning window function.
    Windowed data is FFT'd to find the Power Spectral Density (PSD), then inverse FFT for VACF.
    """
    timesteps, n_particles, v_dims = dat.shape

    window_size = int(timesteps / 2)
    window = np.hanning(window_size)
    dat_windowed = dat[:window_size] * window[:, np.newaxis, np.newaxis]

    fft_result = fft(dat_windowed, axis=0)
    psd = np.real(fft_result * np.conj(fft_result))
    vacf_result = np.real(ifft(psd, axis=0))

    VACF = np.mean(vacf_result, axis=(1, 2))

    return VACF / VACF[0]


    ## Get the number of timesteps and number of particles
    #timesteps, N, dim = dat.shape
    ## Initialize the correlation array to zeros
    #corr = np.zeros((timesteps))
    ## Compute the velocity autocorrelation for all time lags
    #for i in range(timesteps):
    #    z = 0
    #    for j in range(timesteps - i):
    #        corr[i] += np.sum(dat[j] * dat[j+i])
    #        z += 1
    #    corr[i] /= z 
    ## Truncate the correlation array to the appropriate length
    ##corr = corr[:timesteps]
    #return corr / N # divided by N if the dot products going into vvac(t) involve velocity vectors for the entire system

# Function for xyz output for VMD
def traj_file(x, filename):
    timesteps, N, dim = x.shape
    with open(filename + '.xyz', 'w') as csvfile:
        file = csv.writer(csvfile, delimiter='\t')
        for time in range(0, len(x), 50): # skip every 100 timesteps
            file.writerow([int(N)]) # number of particles
            file.writerow('') # comment line
            for particle in range(N):
                row = ['atom', x[time][particle][0], x[time][particle][1], 0.0]
                file.writerow(row)

# MSD calculations
@njit
def msd(positions, delta_t):
    """
    Calculate the mean squared displacement as a function of time lag tau, taking into account periodic boundary conditions.

    Parameters:
    positions (ndarray): A 3D array of particle positions of shape (timesteps, particle number, 2).
    delta_t (float): The time interval between consecutive frames.

    Returns:
    tuple: A tuple containing the time lags, MSD values for all possible time-lags, and the diffusion coefficient.
    """

    n_timesteps, n_particles, _ = positions.shape
    max_lag = n_timesteps // 2
    time_lags = np.arange(1, max_lag+1) * delta_t
    msd_vals = np.zeros(max_lag)
    for tau in range(max_lag):
        msd_val = 0.0
        count = 0
        for t in range(n_timesteps - tau - 1):
            for p in range(n_particles):
                dx = positions[t+tau+1, p, 0] - positions[t, p, 0]
                dy = positions[t+tau+1, p, 1] - positions[t, p, 1]
                # Apply periodic boundary conditions
                dx -= length * np.round(dx / length)
                dy -= length * np.round(dy / length)
                msd_val += dx**2 + dy**2
                count += 1
        msd_vals[tau] = msd_val / count
    return time_lags, msd_vals

# RDF function
@njit
def calculate_rdf(positions):
    """
    Calculates the radial distribution function (g(r)) of a system of particles in a 2D system.
    
    Parameters:
        positions (numpy.ndarray): A 3D numpy array containing the particle positions.
                                   The shape should be (timesteps, particle_number, 2)
    
    Returns:
        Two numpy arrays, containing the radial distances and the corresponding g(r) values.
    """
    num_timesteps = positions.shape[0]
    dr = 0.1  # width of the histogram bins

    # Define the bin edges for the histogram
    bins = np.arange(0, length/2 + dr, dr)
    
    # Initialize arrays to store the histogram and RDF values
    hist = np.zeros(len(bins)-1)    
    rdf = np.zeros(len(bins)-1)

    N = positions.shape[1]

    # Loop over all time steps and particles
    for i in range(num_timesteps):
        for j in range(N):
            # Compute the distances from particle j to all other particles
            dx = positions[i, :, 0] - positions[i, j, 0]
            dy = positions[i, :, 1] - positions[i, j, 1]
            
            # Apply periodic boundary conditions
            dx = dx - length * np.round(dx / length)
            dy = dy - length * np.round(dy / length)

            distances = np.sqrt(dx**2 + dy**2)
            
            # Compute the histogram of distances in the current frame
            hist += np.histogram(distances, bins=bins)[0]
    
    # Compute the radial distribution function
    for i in range(1, len(bins)):
        shell_area = np.pi*(bins[i]**2 - bins[i-1]**2)
        particle_density = N/(length**2)
        rdf[i-1] = hist[i-1] / (num_timesteps*N*shell_area*particle_density)
        
    # Normalize the histogram manually by dividing each bin by its shell area
    for i in range(len(hist)):
        shell_area = np.pi*(bins[i+1]**2 - bins[i]**2)
        hist[i] /= shell_area

    # Return the radial distances and corresponding RDF values
    r = bins[1:]
    return r, rdf

# Get the values
KE, PE, positions, v, T = simulation_results() 

##### view trajectory
traj_file(positions, os.path.join(os.getcwd(), '..', 'data', 'animations', str(tobs)+'_dt_'+str(delt)))

##### gaussian fitting to histogram
print("Creating velocity histogram")
particles, bins = np.histogram(np.reshape(v, -1), bins='auto', density = True)
def gaus(x, ampl, center, width):
    return ampl * np.exp(-(x - center)**2 / (2 * width**2)) 
bin_center = 0.5 * (bins[1:] + bins[:-1])    
popt, pcov = curve_fit(gaus, bin_center, particles)
ampl, center, width = popt

##### correlations and diffusion transport coefficient
print("Calculating VACF")
# Fit the VACF data to the exponential function
def exp_func(x, a, b):
    """
    Define the exponential function to be fitted
    """
    return a * np.exp(-b * x)

vvac = vvacf(v) # Get VACF 
time_lag = np.arange(0, len(vvac))
popt_vvac, pcov_vvac = curve_fit(exp_func, time_lag, vvac[:len(time_lag)])

print("Calculating MSD")
time_lags, msd_vals = msd(positions, delt)
# Compute diffusion coefficient by fitting straight line to the MSD value for large lag times
fit_range = time_lags > 0.8 * time_lags[-1] 
slope, intercept, r_val, p_val, std_err = scipy.stats.linregress(time_lags[fit_range], msd_vals[fit_range])

# Calculate the diffusion coefficient as half the slope of the fit line (2dDt \alpha MSD)
D_msd = slope / 4 # MSD diffusion coefficient
D_vvac = cumtrapz(vvac[:int(len(vvac) * 0.80)], dx=delt)[-1] / 2 # VACF diffusion coefficient
##### radial distribution function
print("Calculating RDF")
# r, rdf = calculate_rdf(positions)

##### plotting
# Plot the histogram
plt.figure() 
plt.hist(np.reshape(v, -1), bins='auto', density=True, alpha=1., label='Simulation')
plt.plot(bin_center, gaus(bin_center, ampl, center, width), label='Maxwell-Boltzmann', linestyle='dashed')
plt.title('N: '+str(N)+', ' + 'Mean T: '+str(np.mean(T))+', '+'T set: '+str(sigma**2))
plt.xlabel('Velocities')
plt.ylabel('Probability density')
plt.legend()

# Plot the MSD values on a log-log plot
plt.figure()
plt.loglog(time_lags, msd_vals, 'bo')
plt.title('Diffusion coefficent (MSD): '+str(D_msd))
plt.xlabel('Time Lag (tau)')
plt.ylabel('MSD')

# Plot the VACF and the fitted exponential function
plt.figure()
plt.plot(time_lag, vvac[:len(time_lag)], 'b', label='VACF') # vacf
plt.plot(time_lag, exp_func(time_lag, *popt_vvac), 'r', label='Exponential Fit', linestyle='dashed')
plt.xlabel('time lag, tau = ' + str(tau))
plt.ylabel('VACF')
plt.title('Diffusion coefficent (VACF): '+str(D_vvac))
plt.xlim(-100, (1/4 * len(vvac))) # view half of the timesteps
plt.legend()

## Plot the RDF
#plt.figure()
#plt.plot(r[1:], rdf[1:])
#plt.xlabel('r')
#plt.ylabel('g(r)')

plt.show()