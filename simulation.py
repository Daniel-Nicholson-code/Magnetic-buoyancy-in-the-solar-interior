import numpy as np
import time

# parameters
t_total = 100 # how long the simulation runs for
F = 0.0000125
theta = 5
gamma_m = 0.01

# simulation constants
N_z = 301 # !! please don't change this to anything but 101, 201 or 301 !!
delta_z = 1 / (N_z - 1)

t_sol_res = 100 # how many time steps are saved to be visualised later !! do not change !!
N_t = int(t_total * t_sol_res * 500) # multiply by a larger number for a higher temporal resolution
delta_t = t_total / N_t

# equation constants
sigma = 0.00025
kappa = 0.01
gamma = 5/3
zeta0 = 0.0005
m = 1.6
A = 0.05

# start simulation timer
loadpercent = f'Done: 0.0%'
print(loadpercent, end='\r')
start_time = time.time()

# applying finite difference formulas to find 1st and 2nd derivative of input
two_dz, dz_squared = 2*delta_z, delta_z*delta_z # precomputation
def Deriv(f):
    
    f_p = np.zeros(N_z)
    f_pp = np.zeros(N_z)

    # central difference for interior points
    for i in range(1, N_z-1):
      f_p[i] = (f[i+1] - f[i-1]) / two_dz

      f_pp[i] = (f[i-1] - 2*f[i] + f[i+1]) / dz_squared
    
    # backwards difference for right boundary, forwards difference for left boundary
    f_p[0] = (-3*f[0] + 4*f[1] - f[2]) / two_dz
    f_p[-1] = (3*f[-1] - 4*f[-2] + f[-3]) / two_dz

    f_pp[0] = (2*f[0] - 5*f[1] + 4*f[2] - f[3]) / dz_squared
    f_pp[-1] = (2*f[-1] - 5*f[-2] + 4*f[-3] - f[-4]) / dz_squared
    
    return f_p, f_pp

# enforcing boundary conditions
def Boundaries():

  # 0th order conditions
  uz[0], uz[-1], Bx[0], Bx[-1], T[0] = 0, 0, 0, 0, 1

  # 1st order conditions using finite difference approximations
  ux[0] = (4*ux[1] - ux[2])/3
  ux[-1] = (4*ux[-2] - ux[-3])/3
  T[-1] = (2*delta_z*theta + 4*T[-2] - T[-3])/3

# defining initial conditions
z = np.linspace(0, 1, N_z)
tanh = np.tanh(10*z - 5)
gamma_z = (gamma_m/2)*(1 - tanh)
gamma_z_p = -5*gamma_m*(1 - tanh*tanh)
criterion = - (zeta0/F)*theta*(1+m-m*gamma)*((theta*z+1)**(2*m))
U0_pp = -200*A*tanh*(1-tanh*tanh)
ux0 = A*tanh
uz0 = np.zeros(N_z)
Bx0 = np.zeros(N_z)
rho0 = (theta*z + 1)**m
T0 = theta*z + 1

# initial state
ux, uz, Bx, rho, T, R = ux0, uz0, Bx0, rho0, T0, np.zeros(N_z)

# solution vectors stores the variables at each time step
sol = [np.concatenate([ux0, uz0, Bx0, rho0, T0, R])] # state at t=0
stats = [[0, 0.5, 0, 0, 0, 0]]

# perform temporal evolution
for j in range(1, N_t):

  # spatial derivatives
  ux_p, ux_pp = Deriv(ux)
  uz_p, uz_pp = Deriv(uz)
  Bx_p, Bx_pp = Deriv(Bx)
  rho_p, rho_pp = Deriv(rho)
  T_p, T_pp = Deriv(T)

  # time derivatives (RHS)
  dux_dt = - uz*ux_p + (F/rho)*Bx_p + (sigma*kappa/rho)*(ux_pp - U0_pp)
  duz_dt = - uz*uz_p - T_p - (T/rho)*rho_p + theta*(m+1) - (F/rho)*Bx*Bx_p + ((4*sigma*kappa)/(3*rho))*uz_pp
  dBx_dt = ux_p - (uz + gamma_z)*Bx_p - Bx*(uz_p + gamma_z_p) + zeta0*kappa*Bx_pp
  drho_dt = - uz*rho_p - rho*uz_p
  dT_dt = - uz*T_p + (1-gamma)*T*uz_p + (gamma*kappa/rho)*T_pp

  # forward Euler step
  ux = ux + (delta_t)*dux_dt
  uz = uz + (delta_t)*duz_dt
  Bx = Bx + (delta_t)*dBx_dt
  rho = rho + (delta_t)*drho_dt
  T = T + (delta_t)*dT_dt

  # enforce boundary conditions
  Boundaries()

  # calculate which points are included in R
  for k in range(N_z):
    R[k] = 1 if (Bx[k]*Bx_p[k] > criterion[k]) else 0

  # storing solution occasionally
  if (j % int(N_t/t_sol_res)) == 0:
    sol.append(np.concatenate([ux, uz, Bx, rho, T, R]))

    # displaying progress
    projected_time = f'Projected time: {round((time.time() - start_time)*(N_t/j)*1.05)}s   '
    loadpercent = f'Done: {'{number:.{digits}f}'.format(number=(100*j/(N_t)), digits=1)}%'

    # summary statistics
    Bx_max = round(np.max(Bx), 8)
    Bx_argmax = round(np.argmax(Bx)/N_z, 8)
    Bx_avg = round(np.average(Bx), 8)
    Bx_p_max = round(np.max(np.abs(Bx_p)), 8)
    ux_max = round(np.max(ux - ux0), 8)
    R_size = round(np.average(R), 8)
    stats.append([Bx_max, Bx_argmax, Bx_avg, Bx_p_max, ux_max, R_size])
    
    print(loadpercent, '       ', projected_time, end='\r')
    
# save the computed data to csv
np.savetxt('data.csv', sol, delimiter=',')

parameters = [F, sigma, kappa, zeta0, m, A, gamma_m, theta, t_total]
np.savetxt('parameters.csv', parameters, delimiter=',')

np.savetxt('stats.csv', stats, delimiter=',')

# end simulation timer
end_time = time.time()
print(f'Finished in {round(end_time - start_time, 3)}s                          ')