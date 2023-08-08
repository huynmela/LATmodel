"""----------------------------------------------------------------------
THIS SCRIPT FOR NO NEIGHBORLIST TESTING ONLY.
RUN FOR .TXT FILES WITH FOLLOWING "..._nn.txt" ONLY. 
MUST BE RUN FROM THE PATH "...data/results/testing_neighborlist/no_neighborlist/"
----------------------------------------------------------------------"""
import os, csv, warnings, scipy.stats
import numpy as np
import matplotlib.pyplot as plt
from numba import njit
from scipy.fft import fft, ifft
from scipy.optimize import curve_fit
from scipy.integrate import cumtrapz

warnings.filterwarnings('ignore')
lat_size = 5
N = int(lat_size ** 2)
length = 15.
tobs = 3.
delt = 0.002
T_desired = 0.450
sigma = np.sqrt(T_desired)

tau = int(tobs / 0.1)

def simulation_results(PATH = os.path.join(os.getcwd(), '..', 'data', 'results')):
    """
    Input results txt files and convert into matrix form.
    """
    # Construct file paths
    positions_path = os.path.join(PATH, '{:.3f}'.format(T_desired) + '_' + 'positions_nn.txt')
    velocities_path = os.path.join(PATH, '{:.3f}'.format(T_desired) + '_' + 'velocities_nn.txt')
    ke_path = os.path.join(PATH, '{:.3f}'.format(T_desired) + '_' + 'KE_nn.txt')
    pe_path = os.path.join(PATH, '{:.3f}'.format(T_desired)+ '_' + 'PE_nn.txt')
    t_path = os.path.join(PATH, '{:.3f}'.format(T_desired)+ '_' + 'T_nn.txt')

    # Read KE, PE, T, velocity, and position
    ke = np.loadtxt(ke_path)
    pe = np.loadtxt(pe_path)
    T = np.loadtxt(t_path)
    positions_raw = np.loadtxt(positions_path)
    velocities_raw = np.loadtxt(velocities_path)

    # Reshape the data into a 3D array: (timesteps, particles, 2)
    positions = positions_raw.reshape(-1, N, 2)
    velocities = velocities_raw.reshape(-1, N, 2)

    timesteps = positions.shape[0]

    return ke, pe, positions, velocities, T, timesteps

# Get the values
KE, PE, positions, v, T, timesteps = simulation_results() 

def vvacf(vel):
    """
    Computes velocity autocorrelation function (VACF) of a system of particles.
    Data input is windowed using the Hanning window function.
    Windowed data is FFT'd to find the Power Spectral Density (PSD), then inverse FFT for VACF.
    """
    window_size = int(timesteps / 2)
    window = np.hanning(window_size)
    vel_windowed = vel[:window_size] * window[:, np.newaxis, np.newaxis]

    fft_result = fft(vel_windowed, axis=0)
    psd = np.real(fft_result * np.conj(fft_result))
    vacf_result = np.real(ifft(psd, axis=0))

    VACF = np.mean(vacf_result, axis=(1, 2))

    return VACF / VACF[0]

# Function for xyz output for VMD
def traj_file(x, filename):
    """
    Converts positions matrix into .xyz file.
    """
    with open(filename + '.xyz', 'w') as csvfile:
        file = csv.writer(csvfile, delimiter='\t')
        for time in range(0, len(x), 50): # skip every 100 timesteps
            file.writerow([int(N)]) # number of particles
            file.writerow('') # comment line
            for particle in range(N):
                row = ['atom', x[time][particle][0], x[time][particle][1], 0.0]
                file.writerow(row)

# MSD calculations
@njit(parallel=True)
def msd(positions):
    """
    Computes mean squared displacement as a function of time lag tau with periodic boundary conditions.
    """
    max_lag = timesteps // 2
    time_lags = np.arange(1, max_lag+1) * delt
    msd_vals = np.zeros(max_lag)
    for tau in range(max_lag):
        msd_val = 0.0
        count = 0
        for t in range(timesteps - tau - 1):
            for p in range(N):
                xr = positions[t+tau+1, p, 0] - positions[t, p, 0]
                yr = positions[t+tau+1, p, 1] - positions[t, p, 1]
                # Apply periodic boundary conditions
                xr -= length * np.round(xr / length)
                yr -= length * np.round(yr / length)
                msd_val += xr**2 + yr**2
                count += 1
        msd_vals[tau] = msd_val / count
    return time_lags, msd_vals

# RDF function
@njit
def calculate_rdf(positions):
    """
    Calculate the radial distribution function (g(r)) of a system of particles in a 2D system.
    """
    dr = 0.1  # width of the histogram bins

    # Define the bin edges for the histogram
    bins = np.arange(0, length / 2 + dr, dr)
    
    # Initialize arrays to store the histogram and RDF values
    hist = np.zeros(len(bins) - 1)    
    rdf = np.zeros(len(bins) - 1)

    # Loop over all time steps and particles
    for i in range(timesteps):
        for j in range(N):
            # Compute the distances from particle j to all other particles
            xr = positions[i, :, 0] - positions[i, j, 0]
            yr = positions[i, :, 1] - positions[i, j, 1]
            
            # Apply periodic boundary conditions
            xr = xr - length * np.round(xr / length)
            yr = yr - length * np.round(yr / length)

            distances = np.sqrt(xr**2 + yr**2)
            
            # Compute the histogram of distances in the current frame
            hist += np.histogram(distances, bins=bins)[0]
    
    # Compute the radial distribution function
    for i in range(1, len(bins)):
        shell_area = np.pi*(bins[i]**2 - bins[i-1]**2)
        particle_density = N / (length**2)
        rdf[i-1] = hist[i-1] / (timesteps * N * shell_area * particle_density)
        
    # Normalize the histogram manually by dividing each bin by its shell area
    for i in range(len(hist)):
        shell_area = np.pi*(bins[i+1]**2 - bins[i]**2)
        hist[i] /= shell_area

    # Return the radial distances and corresponding RDF values
    r = bins[1:]
    return r, rdf

# OUTPUT #
PLT_PATH=os.path.join(os.getcwd(), '..', 'data', 'figures/')

### correlations and diffusion transport coefficient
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
D_vvac = cumtrapz(vvac[(int(len(vvac) * 0.62)):(int(len(vvac) * 0.8))], dx=delt)[-1] / 2 # VACF diffusion coefficient

print("Calculating MSD")
time_lags, msd_vals = msd(positions)
# Compute diffusion coefficient by fitting straight line to the MSD value for large lag times
fit_range = time_lags > 0.8 * time_lags[-1] 
slope, intercept, r_val, p_val, std_err = scipy.stats.linregress(time_lags[fit_range], msd_vals[fit_range])

# # Calculate the diffusion coefficient as half the slope of the fit line (2dDt \alpha MSD)
D_msd = slope / 4 # MSD diffusion coefficient

# ### view trajectory, temperature_particlenum.txt
traj_file(positions, os.path.join(os.getcwd(), '..', 'data', 'animations', 'NO_NEIGHBORLIST_'+'{:.3f}'.format(sigma**2) + '_' + str(N)))

#### gaussian fitting to histogram
print("Creating velocity histogram")
particles, bins = np.histogram(np.reshape(v, -1), bins='auto', density = True)
def gaus(x, ampl, center, width):
    return ampl * np.exp(-(x - center)**2 / (2 * width**2)) 
bin_center = 0.5 * (bins[1:] + bins[:-1])    
popt, pcov = curve_fit(gaus, bin_center, particles)
ampl, center, width = popt

#### radial distribution function
print("Calculating RDF")
r, rdf = calculate_rdf(positions)

### plotting
# Plot the histogram
plt.figure() 
plt.hist(np.reshape(v, -1), bins='auto', density=True, alpha=1., label='Simulation')
plt.plot(bin_center, gaus(bin_center, ampl, center, width), label='Maxwell-Boltzmann', linestyle='dashed')
plt.title('NO NEIGHBORLIST Mean T: '+str(np.mean(T))+', '+'T set: '+str(sigma**2))
plt.xlabel('Velocities')
plt.ylabel('Probability density')
plt.legend()
plt.savefig(PLT_PATH + '{:.3f}'.format(sigma**2) + "velocities_histogram_nn.png")

# Plot the RDF
plt.figure()
plt.plot(r[1:], rdf[1:])
plt.xlabel('r')
plt.ylabel('g(r)')
plt.title('NO NEIGHBORLIST g(r)')
plt.savefig(PLT_PATH + '{:.3f}'.format(sigma**2) + "radial_distribution_nn.png")

# Plot the MSD values on a log-log plot
plt.figure()
plt.loglog(time_lags, msd_vals, 'bo')
plt.title('NO NEIGHBORLIST Diffusion coefficent (MSD): ' + str(D_msd))
plt.xlabel('Time Lag (tau)')
plt.ylabel('MSD')
plt.savefig(PLT_PATH + '{:.3f}'.format(sigma**2) + "msd_nn.png")

# Plot the VACF and the fitted exponential function
plt.figure()
plt.plot(time_lag, vvac[:len(time_lag)], 'b', label='VACF') # vacf
plt.plot(time_lag, exp_func(time_lag, *popt_vvac), 'r', label='Exponential Fit', linestyle='dashed')
plt.xlabel('time lag, tau = ' + str(tau))
plt.ylabel('VACF')
plt.title('NO NEIGHBORLIST Diffusion coefficent (VACF): '+str(D_vvac))
plt.xlim(-100, (1/4 * len(vvac))) # view half of the timesteps
plt.legend()
plt.savefig(PLT_PATH + '{:.3f}'.format(sigma**2) + "vacf_nn.png")

plt.show()