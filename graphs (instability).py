import numpy as np
import matplotlib.pyplot as plt
from matplotlib import colormaps
from numpy import genfromtxt

dataLabel = '' # leave blank for most recent data, set as 'FigX' for data from the Xth figure

sol = genfromtxt(f'data{dataLabel}.csv', delimiter=',')
parameters = genfromtxt(f'parameters{dataLabel}.csv', delimiter=',')

# infering simulation variables
F, sigma, kappa, zeta0, m, A, gamma_m, theta, t_total = parameters

N_z = int(sol.shape[1]/6) # grid resolution
t_sol_res = sol.shape[0] # how many time steps are visualised

# setting up figure
fig, [Bx_ax, R_ax] = plt.subplots(1, 2, figsize=(10, 5))
fig.suptitle('Evolution of $R$')
Bx_cmap = colormaps.get_cmap('twilight')
R_cmap = colormaps.get_cmap('Purples')

Bx_ax.set_title("Azimuthal magnetic field")
Bx_ax.set_xlabel('$t$')
Bx_ax.set_ylabel('$z$')

R_ax.set_title("Region suseptible to magnetic buoyancy ($R$)")
R_ax.set_xlabel('$t$')
R_ax.set_ylabel('$z$')

# plotting smear graphs
nrows = (N_z - 1)
ncols = t_sol_res
B = np.zeros((nrows, ncols))
R = np.zeros((nrows, ncols))
t = np.linspace(0, t_total, ncols+1)
z = np.linspace(0, 1, nrows+1)

for i in range(ncols):

  current_state = sol[i]
  Bx_current = current_state[2*N_z:3*N_z]
  R_current = current_state[5*N_z:6*N_z]

  B[:, i] = Bx_current[:-1]
  R[:, i] = R_current[:-1]

Bx_ax.pcolormesh(t, z, B, cmap=Bx_cmap)
R_ax.pcolormesh(t, z, R, cmap=R_cmap)

# display plot
plt.tight_layout()
plt.show()