## Data formatting

##### *data.csv*
first row = initial state (t=0)  
  &#x09;.  
  &#x09;.  
  &#x09;.  
final row = final state (t=t\_total)

<br>

Columns 0:N\_z 		= ux  
Columns N\_z:2\*N\_z 	= uz  
Columns 2\*N\_z:3\*N\_z 	= Bx  
Columns 3\*N\_z:4\*N\_z 	= rho  
Columns 4\*N\_z:5\*N\_z 	= T  
Columns 5\*N\_z:6\*N\_z 	= R  

<br><br>
##### *parameters.csv*

F  
sigma  
kappa  
zeta0  
m  
A  
gamma_m   
theta  
t_total  
<br><br>

##### *stats.csv*

first row = initial state (t=0)  
  &#x09;.  
  &#x09;.  
  &#x09;.  
final row = final state (t=t\_total)  

columns: Bx_max, Bx_argmax, Bx_avg, Bx_p_max, ux_max, R_size  
The -0-xx is the value of gamma_m=0.xx
