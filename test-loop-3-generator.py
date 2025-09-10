# This script generates a set of Lagrange
# points whose resulting surface has a loop
# in its 0-isocontour.
import numpy as np
xx = np.array([ 0         ,  0          ,  0.0022500,
 3.3333333 ,  0          ,  0.0333611,
 6.6666667 ,  0          ,  0.1533611,
10         ,  0          ,  0.3622500,

 0         ,  3.3333333  , -0.1729352,
 3.3333333 ,  3.3333333  , -0.1418241,
 6.6666667 ,  3.3333333  , -0.0218241,
10         ,  3.3333333  ,  0.1870648,

 0         ,  6.6666667  , -1.8370093,
 3.3333333 ,  6.6666667  , -1.8058982,
 6.6666667 ,  6.6666667  , -1.6858982,
10         ,  6.6666667  , -1.4770093,

 0         ,  10         , -6.7677500,
 3.3333333 ,  10         , -6.7366389,
 6.6666667 ,  10         , -6.6166389,
10         ,  10         , -6.4077500
]).reshape((16,3))
# Choose rr and ss to span the range -1 to 1:
ss = -1 + xx[:,1]/5
rr = -1 + xx[:,0]/5
# Define a "Z" coordinate that is r^2 + s^2*(s - 0.25)
zz = rr * rr + ss  * ss * (ss - 0.25)
# Define a "Z" coordinate that is r^2 + s^2*(s - 0.2)
zz = rr * rr + ss  * ss * (ss - 0.2)
# We use this as the Z coordinate at each equispaced Lagrange point
xx[:,2] = zz
