import sys
import vtkmodules.test.Testing

try:
    import numpy
except ImportError:
    print("This test requires numpy!")
    vtkmodules.test.Testing.skip()

from vtkmodules.vtkCommonCore import (
    vtkDoubleArray,
    vtkFloatArray,
    vtkIntArray,
    vtkPoints,
    vtkSOADataArrayTemplate,
)
from vtkmodules.vtkCommonDataModel import (
    vtkDataSetAttributes,
    vtkImageData,
    vtkMultiBlockDataSet,
    vtkPolyData,
    vtkStructuredGrid,
    vtkTable,
)
from vtkmodules.vtkFiltersCore import vtkElevationFilter
from vtkmodules.vtkFiltersGeneral import (
    vtkBrownianPoints,
    vtkMultiBlockDataGroupFilter,
)
from vtkmodules.vtkFiltersSources import vtkSphereSource
from vtkmodules.vtkImagingCore import vtkRTAnalyticSource
import vtkmodules.util.algorithms as algs
from vtkmodules.util import arrays

p0 = vtkRTAnalyticSource() >> vtkBrownianPoints()
# elev
p1_ = p0 >> vtkElevationFilter(low_point = (-10, 0, 0), high_point=(10, 0, 0), scalar_range=(0,20))
p1 = (p1_, p1_) >> vtkMultiBlockDataGroupFilter()
# elev2
p2_ = p0 >> vtkElevationFilter(low_point = (0, -10, 0), high_point=(0, 10, 0), scalar_range=(0,20))
p2 = (p2_, p2_) >> vtkMultiBlockDataGroupFilter()
# elev3
p3_ = p0 >> vtkElevationFilter(low_point = (0, 0, -10), high_point=(0, 0, 10), scalar_range=(0,20))

dobj = vtkImageData()
dobj.DeepCopy(p3_())
elev_copy = numpy.copy(dobj.point_data['Elevation'])
elev_copy[1] = numpy.nan
ghosts = numpy.zeros(dobj.number_of_points, dtype=numpy.uint8)
ghosts[1] = vtkDataSetAttributes.DUPLICATEPOINT
dobj.point_data[vtkDataSetAttributes.GhostArrayName()] = ghosts
assert algs.make_point_mask_from_NaNs(dobj, elev_copy)[1] == vtkDataSetAttributes.DUPLICATEPOINT | vtkDataSetAttributes.HIDDENPOINT

cell_array = numpy.zeros(dobj.number_of_cells)
cell_array[1] = numpy.nan
assert algs.make_cell_mask_from_NaNs(dobj, cell_array)[1] == vtkDataSetAttributes.HIDDENCELL

p3 = (p3_, p3_) >> vtkMultiBlockDataGroupFilter()

cd = p1()
randomVec = cd.point_data['BrownianVectors']
elev = cd.point_data['Elevation']

cd2 = p2()
elev2 = cd2.point_data['Elevation']

cd3 = p3()
elev3 = cd3.point_data['Elevation']

npa = randomVec.arrays[0]

def compare(arr, tol):
    assert algs.all(algs.abs(arr) < tol)

# Test operators
compare(1 + randomVec - 1 - randomVec, 1E-4)

assert (1 + randomVec).dataset is randomVec.dataset

# Test slicing and indexing
compare(randomVec[randomVec[:,0] > 0.2].arrays[0] - npa[npa[:,0] > 0.2], 1E-7)
compare(randomVec[algs.where(randomVec[:,0] > 0.2)].arrays[0] - npa[numpy.where(npa[:,0] > 0.2)], 1E-7)
compare(randomVec[arrays.VTKCompositeDataArray([(slice(None, None, None), slice(0,2,None)), 2])].arrays[0] - npa[:, 0:2], 1E-6)

# Test ufunc
compare(algs.cos(randomVec) - numpy.cos(npa), 1E-7)
assert algs.cos(randomVec).dataset is randomVec.dataset

assert algs.in1d(elev, [0,1]) == [item in [0, 1] for item in elev]

# Various numerical ops implemented in VTK
g = algs.gradient(elev)
assert algs.all(g[0] == (1, 0, 0))

v = algs.make_vector(elev, g[:,0], elev)
assert algs.all(algs.gradient(v) == [[1, 0, 1], [0, 0, 0], [0, 0, 0]])

v = algs.make_vector(elev, g[:,0], elev2)
assert algs.all(algs.curl(v) == [1, 0, 0])

v = algs.make_vector(elev, elev2, 2*elev3)
g = algs.gradient(v)
assert g.dataset is v.dataset
assert algs.all(algs.det(g) == 2)

assert algs.all(algs.eigenvalue(g) == [2, 1, 1])

assert algs.all(randomVec[:,0] == randomVec[:,0])

int_array1 = numpy.array([1, 0, 1], dtype=int)
int_array2 = numpy.array([0, 1, 0], dtype=int)
assert algs.all(algs.bitwise_or(int_array1, int_array2) == 1)
assert algs.all(algs.bitwise_or(int_array1, arrays.NoneArray) == int_array1)
assert algs.all(algs.bitwise_or(arrays.NoneArray, int_array1) == int_array1)

comp_array1 = arrays.VTKCompositeDataArray([int_array1, int_array2])
comp_array2 = arrays.VTKCompositeDataArray([int_array2, int_array1])
comp_array3 = arrays.VTKCompositeDataArray([int_array2, arrays.NoneArray])
assert algs.all(algs.bitwise_or(comp_array1, comp_array2) == 1)
assert algs.all(algs.bitwise_or(comp_array1, arrays.NoneArray) == comp_array1)
assert algs.all(algs.bitwise_or(arrays.NoneArray, comp_array1) == comp_array1)
assert algs.all(algs.bitwise_or(comp_array1, comp_array3) == arrays.VTKCompositeDataArray([algs.bitwise_or(int_array1, int_array2), int_array2]))

output = vtkSphereSource()()

fd = vtkFloatArray()
fd.SetNumberOfTuples(11)
fd.FillComponent(0, 5)
fd.SetName("field array")

output.GetFieldData().AddArray(fd)

sphere = ((output, output) >> vtkMultiBlockDataGroupFilter())()

vn = algs.vertex_normal(sphere)
compare(algs.mag(vn) - 1, 1E-6)

sn = algs.surface_normal(sphere)
compare(algs.mag(sn) - 1, 1E-6)

dot = algs.dot(vn, vn)
assert dot.dataset is sphere
compare(dot - 1, 1E-6)
assert algs.all(algs.cross(vn, vn) == [0, 0, 0])

fd = sphere.field_data['field array']
assert algs.all(fd == 5)
assert algs.shape(fd) == (22,)

assert vn.dataset is sphere

# # --------------------------------------

na = arrays.NoneArray

# Test operators
assert (1 + na - 1 - randomVec) is na

# Test slicing and indexing
assert na[:, 0] is na
assert algs.where(na[:, 0] > 0) is na
assert (na > 0) is na

# Test ufunc
assert algs.cos(na) is na

# Various numerical ops implemented in VTK
assert algs.gradient(na) is na
assert algs.cross(na, na) is na
assert algs.cross(v.arrays[0], na) is na
assert algs.cross(na, v.arrays[0]) is na

assert algs.make_vector(na, g[:,0], elev) is na

pdw = vtkPolyData()
pdw.point_data['foo'] = na
assert pdw.point_data.GetNumberOfArrays() == 0

# # --------------------------------------

na2 = arrays.VTKCompositeDataArray([randomVec.arrays[0], na])

# Test operators
assert (1 + na2 - 1 - randomVec).arrays[1] is na

# Test slicing and indexing
assert na2[:, 0].arrays[1] is na
assert algs.where(na2[:, 0] > 0).arrays[1] is na
assert (na2 > 0).arrays[1] is na

# Test ufunc
assert algs.cos(na2).arrays[1] is na

# Various numerical ops implemented in VTK
assert algs.gradient(na2).arrays[1] is na
assert algs.cross(na2, na2).arrays[1] is na
assert algs.cross(v, na2).arrays[1] is na
assert algs.cross(na2, v).arrays[1] is na

assert algs.make_vector(na2[:, 0], elev, elev).arrays[1] is na
assert algs.make_vector(elev, elev, na2[:, 0]).arrays[1] is na
assert algs.make_vector(elev, na2[:, 0], elev).arrays[1] is na

mbw = vtkMultiBlockDataSet()
mbw.SetBlock(0, pdw)
pd2 = vtkPolyData()
mbw.SetBlock(1, pd2)
globalArray = vtkIntArray()
globalArray.SetName("global")
globalArray.SetNumberOfTuples(2)
globalArray.SetValue(0, 1)
globalArray.SetValue(1, 2)
mbw.GetFieldData().AddArray(globalArray)

mbw.point_data['foo'] = arrays.NoneArray
assert mbw.GetBlock(0).GetPointData().GetNumberOfArrays() == 0
assert mbw.GetBlock(1).GetPointData().GetNumberOfArrays() == 0

mbw.point_data['foo'] = na2
assert mbw.GetBlock(0).GetPointData().GetNumberOfArrays() == 1
assert mbw.GetBlock(1).GetPointData().GetNumberOfArrays() == 0
assert mbw.GetBlock(0).GetPointData().GetArray(0).GetName() == 'foo'

mbw.point_data['maxfoo'] = algs.max(na2)
assert mbw.GetBlock(0).GetPointData().GetNumberOfArrays() == 2
assert mbw.GetBlock(1).GetPointData().GetNumberOfArrays() == 1
assert mbw.GetBlock(0).GetPointData().GetArray(1).GetName() == 'maxfoo'

# assert len(mbw.GlobalData.keys()) == 1
# assert mbw.GlobalData['global'][0] == 1
# assert mbw.GlobalData['global'][1] == 2

# # --------------------------------------

mb = vtkMultiBlockDataSet()
mb.SetBlock(0, vtkImageData())
mb.SetBlock(1, vtkImageData())
assert mb.points is na

mb = vtkMultiBlockDataSet()
mb.SetBlock(0, vtkStructuredGrid())
mb.SetBlock(1, vtkImageData())
assert mb.points is na

mb = vtkMultiBlockDataSet()
sg = vtkStructuredGrid()
sg.SetPoints(vtkPoints())
mb.SetBlock(0, sg)
mb.SetBlock(1, vtkImageData())
assert mb.points.arrays[0] is not na
assert mb.points.arrays[1] is na

# --------------------------------------
# try appending scalars
pdw = vtkSphereSource()()
original_arrays = pdw.point_data.GetNumberOfArrays()
pdw.point_data['twelve'] = 12
pdw.point_data["twelve-point-twelve"] = 12.12
assert pdw.point_data.GetNumberOfArrays() == (2 + original_arrays)

# create a table
table = vtkTable()
table.row_data['ones'] = numpy.ones(5)
table.row_data['twos'] = 2*numpy.ones(5)
assert table.GetNumberOfRows() == 5
assert table.GetNumberOfColumns() == 2

# --------------------------------------
# test matmul

a = numpy.ones((10, 3, 3))
a[:,:,1] = 5
x = numpy.ones((10, 3))
x[:,0] = 2

# matrix-vector product
numpy_b = numpy.matmul(a[0], x[0])
b = algs.matmul(a, x)
assert numpy.array_equal(b[0], numpy_b)

# vector-matrix product
numpy_b = numpy.matmul(x[0], a[0])
b = algs.matmul(x, a)
assert numpy.array_equal(b[0], numpy_b)

# vector-vector product
numpy_b = numpy.matmul(a[0], a[0])
b = algs.matmul(a, a)
assert numpy.array_equal(b[0], numpy_b)

numpy_b = numpy.matmul(x[0], x[0])
b = algs.matmul(x, x)
assert numpy.array_equal(b[0], numpy_b)

# matrix-matrix product
b = a + 5
numpy_c = numpy.matmul(a[0], b[0])
c = algs.matmul(a, b)
assert numpy.array_equal(c[0], numpy_c)

# test matmul for AOS and SOA arrays

aSOA = vtkSOADataArrayTemplate['float64']()
aAOS = vtkDoubleArray()
aSOA.SetNumberOfComponents(9)
aSOA.SetNumberOfTuples(2)
aAOS.SetNumberOfComponents(9)
aAOS.SetNumberOfTuples(2)

for t in range(2):
    for i in range(9):
        aSOA.SetComponent(t, i, i)
        aAOS.SetComponent(t, i, i)

aSOAVTK = arrays.vtkDataArrayToVTKArray(aSOA)
aAOSVTK = arrays.vtkDataArrayToVTKArray(aAOS)

xAOS = vtkDoubleArray()
xAOS.SetNumberOfComponents(3)
xAOS.SetNumberOfTuples(2)
xAOS.Fill(1)
xAOSVTK = arrays.vtkDataArrayToVTKArray(xAOS)

b1 = algs.matmul(aSOAVTK, xAOSVTK)
b2 = algs.matmul(aAOSVTK, xAOSVTK)

assert numpy.array_equal(b1, b2)
