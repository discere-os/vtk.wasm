# A Point+Normal Triangle (PN-Triangle) Subvidision Filter

If your polydata is coarse but has surface normals (or you compute
them with the `vtkPolyDataNormals` algorithm), you can smooth it
using the new `vtkPNSubdivisionFilter` algorithm. This algorithm
uniformly subdivides each input triangle into a given number of
segments along each edge and uses cubic Hermite interpolation
to place mid-edge and mid-face points. The input triangles are, for
the purposes of this calculation, treated as PN-triangles whose
curvature is chosen to match the normal vectors at each corner.

![before-and-after-subdivision](pn-subdivision.png)

The example above shows the `cow.vtk` model before (left) and
after (right) the filter has run. Areas around the cow's nostrils
and eyes show how the filter smooths the model.
