import matplotlib.pyplot as plt
from matplotlib import colormaps
import numpy as np
from numpy import genfromtxt

# reading computed data
data0 = genfromtxt('stats-0-00.csv', delimiter=',')
data1 = genfromtxt('stats-0-01.csv', delimiter=',')
data2 = genfromtxt('stats-0-02.csv', delimiter=',')
data3 = genfromtxt('stats-0-04.csv', delimiter=',')
data4 = genfromtxt('stats-0-08.csv', delimiter=',')
data5 = genfromtxt('stats-0-12.csv', delimiter=',')
data6 = genfromtxt('stats-0-16.csv', delimiter=',')
data7 = genfromtxt('stats-0-20.csv', delimiter=',')

# simulation consts
t_sol_res = 100
t_total = 100

# converting data into variables
t = np.linspace(0, t_total, t_sol_res)
Bx_max =    [data0[0:, 0], data1[0:, 0], data2[0:, 0], data3[0:, 0], data4[0:, 0], data5[0:, 0], data6[0:, 0], data7[0:, 0]]
Bx_argmax = [data0[0:, 1], data1[0:, 1], data2[0:, 1], data3[0:, 1], data4[0:, 1], data5[0:, 1], data6[0:, 1], data7[0:, 1]]
Bx_avg =    [data0[0:, 2], data1[0:, 2], data2[0:, 2], data3[0:, 2], data4[0:, 2], data5[0:, 2], data6[0:, 2], data7[0:, 2]]
Bx_p_max =  [data0[0:, 3], data1[0:, 3], data2[0:, 3], data3[0:, 3], data4[0:, 3], data5[0:, 3], data6[0:, 3], data7[0:, 3]]
ux_max =    [data0[0:, 4], data1[0:, 4], data2[0:, 4], data3[0:, 4], data4[0:, 4], data5[0:, 4], data6[0:, 4], data7[0:, 4]]
R_size =    [data0[0:, 5], data1[0:, 5], data2[0:, 5], data3[0:, 5], data4[0:, 5], data5[0:, 5], data6[0:, 5], data7[0:, 5]]

# setting up figure
fig, [[ax1, ax2, ax3], [ax4, ax5, ax6]] = plt.subplots(2, 3, figsize=(16, 9))
fig.suptitle('Evolution of summary statistics up to t=100 for different $\\gamma_m$')
line_cmap = colormaps.get_cmap('viridis')

ax1.set_title("Max magnetic field")
ax1.set_xlabel('$t$')
ax1.set_ylabel('max$(B_x)$')
ax1.grid(True)

ax2.set_title("Max magnetic field location")
ax2.set_xlabel('$t$')
ax2.set_ylabel('arg max$(B_x)$')
ax2.grid(True)

ax3.set_title("Max magnetic field gradient")
ax3.set_xlabel('$t$')
ax3.set_ylabel('max$(|\\partial_z B_x|)$')
ax3.grid(True)

ax4.set_title("Average magnetic field")
ax4.set_xlabel('$t$')
ax4.set_ylabel('$\\int_0^1 B_x dz$')
ax4.grid(True)

ax5.set_title("Size of $R$")
ax5.set_xlabel('$t$')
ax5.set_ylabel('$|R|\\cdot N_z^{-1}$')
ax5.grid(True)

ax6.set_title("Max difference in azimuthal velocity")
ax6.set_xlabel('$t$')
ax6.set_ylabel('max$(u_x - U_0)$')
ax6.grid(True)

# plotting
for i in range(8):

  colour = line_cmap(i/8)

  label = 0.01*i if (i<3) else 0.04*(i-2)

  ax1.plot(t, Bx_max[i], c=colour, lw=1, label=f'$\\gamma_m$={label}')
  ax2.plot(t, Bx_argmax[i], c=colour, lw=1)
  ax3.plot(t, Bx_p_max[i], c=colour, lw=1)
  ax4.plot(t, Bx_avg[i], c=colour, lw=1)
  ax5.plot(t, R_size[i], c=colour, lw=1)
  ax6.plot(t, ux_max[i], c=colour, lw=1)

# legend
legend = fig.legend(loc='center right')
for i in range(7): legend.get_lines()[i].set_linewidth(2)

# display plot
fig.subplots_adjust(left=0.08, bottom=0.1, hspace=0.3, wspace=0.3)
plt.show()