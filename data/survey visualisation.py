import matplotlib.pyplot as plt
from numpy import genfromtxt, meshgrid

# reading computed data
data = genfromtxt('surveyData.csv', delimiter=',')

# converting data into variables
F, theta = meshgrid(data[0,1:], data[1:,0])
t = data[1:,1:]

# setting up the plot
fig = plt.figure()
ax = fig.add_subplot(projection='3d')
ax.set_xlabel('$F\\cdot 10^5$')
ax.set_ylabel('$\\theta$')
ax.set_zlabel('$t$')
ax.set_title('Time taken $t$ until $R \\neq \\emptyset$ with $\\gamma_m=0$')

# plotting
ax.plot_wireframe(F, theta, t)
plt.show()