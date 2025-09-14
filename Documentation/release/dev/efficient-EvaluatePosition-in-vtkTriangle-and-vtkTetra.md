#More efficient algorithms for vtkTriangle and vtkTetra::EvaluatePosition

The EvaluatePosition implementation for vtkTriangle and vtkTetra has been simplified. A new algorithm using cell coordinates has been introduced for both cell types, which is substantially more computationally efficient (with speeds around x2 for vtkTriangle and x7 for vtkTetra). This in fact implements a long-standing comment (>20 years) on vtkTetra.cxx saying "could easily be sped up using parametric localization - next release". This is now implemented.

For vtkTriangle and vtkTetra, the implemention is based on the method sketched in [Ericson, C. (2004). Real-time collision detection. CRC Press] in pages 137--138 and page 145, respectively, using barycentric coordinates.

To better evaluate the functions, more exahustive tests with irregular obtuse triangle and tetrahedron have been added to TestTriangle and TestTetra, respectively, including all permutations of their vertices.

The new vtkTetra::EvaluatePosition is also less tolerant. The previous one had a hardcodded tolerance of 0.1% around the tetrahedron. The new one is more strict with only a numerical tolerance proportional to std::numeric_limits<double>::epsilon().
This has led to also update TestBinCellDataFilter and TestResampleToImage, changing the GT values. However, in contrast with previous one, the produced bins are independent of the order of the input cells. Thus, this is also tested in TestBinCellDataFilter by several cell permutations.
