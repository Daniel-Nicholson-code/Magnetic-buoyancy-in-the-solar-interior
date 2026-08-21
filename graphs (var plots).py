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

initialState = sol[0]
z = np.linspace(0, 1, N_z)
ux0 = initialState[0:N_z]
uz0 = initialState[N_z:2*N_z]
Bx0 = initialState[2*N_z:3*N_z]
rho0 = initialState[3*N_z:4*N_z]
T0 = initialState[4*N_z:5*N_z]
R0 = initialState[5*N_z:6*N_z]

# setting up figure
fig, [[uz_ax, Bx_ax, ux_ax1], [rho_ax, T_ax, ux_ax2]] = plt.subplots(2, 3, figsize=(16, 9))
fig.suptitle('Evolution of the model starting from hydrodynamic equilibrium')
line_cmap = colormaps.get_cmap('plasma')

uz_ax.set_title("Vertical velocity")
uz_ax.set_xlim(0, 1)
uz_ax.set_xlabel('$z$')
uz_ax.set_ylabel('$u_z$')
uz_ax.grid(True)

Bx_ax.set_title("Azimuthal magnetic field")
Bx_ax.set_xlim(0, 1)
Bx_ax.set_xlabel('$z$')
Bx_ax.set_ylabel('$B_x$')
Bx_ax.grid(True)

ux_ax1.set_title("Azimuthal velocity")
ux_ax1.set_xlim(0, 1)
ux_ax1.set_xlabel('$z$')
ux_ax1.set_ylabel('$u_x$')
ux_ax1.grid(True)

rho_ax.set_title("$\\Delta$ Density")
rho_ax.set_xlim(0, 1)
rho_ax.set_xlabel('$z$')
rho_ax.set_ylabel('$\\rho - \\rho_0$')
rho_ax.grid(True)

T_ax.set_title("$\\Delta$ Temperature")
T_ax.set_xlim(0, 1)
T_ax.set_xlabel('$z$')
T_ax.set_ylabel('$T-T_0$')
T_ax.grid(True)

ux_ax2.set_title("$\\Delta$ Azimuthal velocity")
ux_ax2.set_xlim(0, 1)
ux_ax2.set_xlabel('$z$')
ux_ax2.set_ylabel('$u_x-U_0$')
ux_ax2.grid(True)

# plotting line graphs
N_p = 20 # number of lines per plot !! has to divide 100 !!
for i in range(1, N_p+1):

  j = i # multiply to adjust what time range is shown

  current_state = sol[int((t_sol_res/N_p)*j) - 1]

  # unpack variables
  ux_current = current_state[0:N_z]
  uz_current = current_state[N_z:2*N_z]
  Bx_current = current_state[2*N_z:3*N_z]
  rho_current = current_state[3*N_z:4*N_z]
  T_current = current_state[4*N_z:5*N_z] 

  uz_ax.plot(z, uz_current, c=line_cmap(1-(i+1)/N_p), lw=1)
  Bx_ax.plot(z, Bx_current, c=line_cmap(1-(i+1)/N_p), lw=1, label=f't={round((t_total/N_p)*j, 3)}')
  ux_ax1.plot(z, ux_current, c=line_cmap(1-(i+1)/N_p), lw=1)
  rho_ax.plot(z, (rho_current - rho0), c=line_cmap(1-(i+1)/N_p), lw=1)
  T_ax.plot(z, (T_current - T0), c=line_cmap(1-(i+1)/N_p), lw=1)
  ux_ax2.plot(z, (ux_current - ux0), c=line_cmap(1-(i+1)/N_p), lw=1)

# legend
legend = fig.legend(loc='center right')
for i in range(N_p): legend.get_lines()[i].set_linewidth(2)

# display plot
fig.subplots_adjust(left=0.08, bottom=0.1, hspace=0.4, wspace=0.4)
plt.show()