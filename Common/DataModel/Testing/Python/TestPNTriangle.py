#!/usr/bin/env python
from vtkmodules.vtkCommonDataModel import vtkPNTriangle
from vtkmodules.vtkCommonDataModel import vtkVector3d as v3, vtkVector2d as v2
from vtkmodules.util.misc import vtkGetDataRoot, vtkGetTempDir
import numpy as np
import os

VTK_DATA_ROOT = vtkGetDataRoot()
VTK_TEMP_ROOT = vtkGetTempDir()

def compareVectors(va, vb, tol = 1e-6):
    na = np.array([va[ii] for ii in range(len(va))])
    nb = np.array([vb[ii] for ii in range(len(vb))])
    if np.linalg.norm(nb - na) > tol:
        print('ERROR: Vectors were not identical', va, vb)
        raise AssertionError()

rh = np.sqrt(0.5)
r3 = np.sqrt(1/3.)
pn = vtkPNTriangle()
p0 = v3(0, 0, 0)
p1 = v3(1, 0, 0)
p2 = v3(0, 1, 0)
n0 = v3(-r3, -r3, r3)
n1 = v3(rh, 0, rh)
n2 = v3(0, rh, rh)
pn.Initialize(p0, p1, p2,   n0, n1, n2)
print(pn)
# Write out
with open(os.path.join(VTK_TEMP_ROOT, 'TestPNTriangle.dat'), 'w') as fp:
    #print(x1, x2, x3, x4, x5)
    for ss in np.arange(0., 1., 1./32.):
        for rr in np.arange(0., 1. - ss, 1./32.):
            xx = pn.Interpolate(v2(rr, ss))
            fp.write('%g %g %g %g %g\n' % (rr, ss, xx[0], xx[1], xx[2]))

x0 = pn.Interpolate( v2(0.0, 0.0) )
x1 = pn.Interpolate( v2(1.0, 0.0) )
x2 = pn.Interpolate( v2(0.0, 1.0) )
compareVectors(p0, x0)
compareVectors(p1, x1)
compareVectors(p2, x2)

x3 = pn.Interpolate( v2(0.5, 0.0) )
x4 = pn.Interpolate( v2(0.5, 0.5) )
x5 = pn.Interpolate( v2(0.0, 0.5) )
x6 = pn.Interpolate( v2(1/3., 1/3.) )
# This will print tests below once you are sure output is correct:
# print('\n'.join(['compareVectors(xx, v3(%g, %g, %g))' % (xx[0], xx[1], xx[2]) for xx in [x3, x4, x5, x6]]))
compareVectors(x3, v3(0.520833, -0.0416667, 0.104167))
compareVectors(x4, v3(0.5625, 0.5625, 0.125))
compareVectors(x5, v3(-0.0416667, 0.520833, 0.104167))
compareVectors(x6, v3(0.380658, 0.355967, 0.144033))
