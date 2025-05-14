set(classes
  # Registrar
  vtkFiltersCellGrid

  # Algorithms
  vtkCellGridCellCenters
  vtkCellGridCellSource
  vtkCellGridChangeBasis
  vtkCellGridComputeSides
  vtkCellGridElevation
  vtkCellGridPointProbe
  vtkCellGridTransform
  vtkUnstructuredGridToCellGrid
  vtkCellGridToUnstructuredGrid
  vtkCellGridWarp

  # Queries
  vtkCellGridElevationQuery

  # Responders
  vtkDGBoundsResponder
  vtkDGCellCenterResponder
  vtkDGCellSourceResponder
  vtkDGChangeBasisResponder
  vtkDGCopyResponder
  vtkDGElevationResponder
  vtkDGEvaluator
  vtkDGRangeResponder
  vtkDGSidesResponder
  vtkDGTranscribeCellGridCells
  vtkDGTranscribeUnstructuredCells
  vtkDGTransformResponder
  vtkDGWarp

  # Calculator bases
  vtkInterpolateCalculator
  vtkCellAttributeInformation
  vtkFixedParameterProducer
  vtkLagrangePoints
  vtkReferenceCell

  # Calculator implementations
  vtkDGInterpolateCalculator
  vtkDGAttributeInformation
  vtkDGFixedParameterProducer
  vtkDGLagrangePoints
  vtkDGReferenceCell
  vtkDGReferenceVert
  vtkDGReferenceHex

  # Cell types
  vtkDGCell
  vtkDGEdge
  vtkDGHex
  vtkDGPyr
  vtkDGQuad
  vtkDGTet
  vtkDGTri
  vtkDGVert
  vtkDGWdg
  vtkDeRhamCell

  # Numerics and low-level classes
  vtkDGConstantOperators
  vtkDGBezierOperators
  vtkDGHGradOperators
  vtkDGHCurlOperators
  vtkDGHDivOperators
  vtkDGOperatorEntry
  vtkDGOperation
  vtkDGArraysInputAccessor
  vtkDGArrayOutputAccessor
  vtkDGOperatorScratch
  vtkUnstructuredGridFieldAnnotations
)

# Header-only classes
set(headers
  vtkDGOperationEvaluator.h
  vtkDGOperationState.h
  vtkDGOperationStateEntry.h
)

set(templates
  vtkDGOperation.txx
)

# Encode the basis implementations as strings we can
# pass as shader code.
set(basis_files
  #
  # Bezier basis functions
  #
  # Edges
  Basis/Bezier/EdgeCnBasis.h
  Basis/Bezier/EdgeCnGradient.h
  # Hexahedra
  Basis/Bezier/HexCnBasis.h
  Basis/Bezier/HexCnGradient.h
  # Pyramids
  # Basis/Bezier/PyrCnBasis.h
  # Basis/Bezier/PyrCnGradient.h
  # Quadrilaterals
  Basis/Bezier/QuadCnBasis.h
  Basis/Bezier/QuadCnGradient.h
  # Tetrahedra
  # Basis/Bezier/TetCnBasis.h
  # Basis/Bezier/TetCnGradient.h
  # Triangles
  # Basis/Bezier/TriCnBasis.h
  # Basis/Bezier/TriCnGradient.h
  # Wedges
  # Basis/Bezier/WdgCnBasis.h
  # Basis/Bezier/WdgCnGradient.h

  #
  # HGrad basis functions
  #
  # Edges
  Basis/HGrad/EdgeC1Basis.h
  Basis/HGrad/EdgeC1Gradient.h
  Basis/HGrad/EdgeC2Basis.h
  Basis/HGrad/EdgeC2Gradient.h
  Basis/HGrad/EdgeCnBasis.h
  Basis/HGrad/EdgeCnGradient.h
  # Hexahedra
  Basis/HGrad/HexC1Basis.h
  Basis/HGrad/HexC1Gradient.h
  Basis/HGrad/HexC2Basis.h
  Basis/HGrad/HexC2Gradient.h
  Basis/HGrad/HexI2Basis.h
  Basis/HGrad/HexI2Gradient.h
  Basis/HGrad/HexCnBasis.h
  Basis/HGrad/HexCnGradient.h
  # Pyramids
  Basis/HGrad/PyrC1Basis.h
  Basis/HGrad/PyrC1Gradient.h
  Basis/HGrad/PyrC2Basis.h
  Basis/HGrad/PyrC2Gradient.h
  Basis/HGrad/PyrF2Basis.h
  Basis/HGrad/PyrF2Gradient.h
  Basis/HGrad/PyrI2Basis.h
  Basis/HGrad/PyrI2Gradient.h
  # Quadrilaterals
  Basis/HGrad/QuadC1Basis.h
  Basis/HGrad/QuadC1Gradient.h
  Basis/HGrad/QuadC2Basis.h
  Basis/HGrad/QuadC2Gradient.h
  Basis/HGrad/QuadCnBasis.h
  Basis/HGrad/QuadCnGradient.h
  # Tetrahedra
  Basis/HGrad/TetC1Basis.h
  Basis/HGrad/TetC1Gradient.h
  Basis/HGrad/TetC2Basis.h
  Basis/HGrad/TetC2Gradient.h
  Basis/HGrad/TetF2Basis.h
  Basis/HGrad/TetF2Gradient.h
  # Triangles
  Basis/HGrad/TriC1Basis.h
  Basis/HGrad/TriC1Gradient.h
  Basis/HGrad/TriC2Basis.h
  Basis/HGrad/TriC2Gradient.h
  # Wedges
  Basis/HGrad/WdgC1Basis.h
  Basis/HGrad/WdgC1Gradient.h
  Basis/HGrad/WdgC2Basis.h
  Basis/HGrad/WdgC2Gradient.h
  Basis/HGrad/WdgF2Basis.h
  Basis/HGrad/WdgF2Gradient.h
  Basis/HGrad/WdgI2Basis.h
  Basis/HGrad/WdgI2Gradient.h

  #
  # HDiv basis functions
  #
  # Hexahedra
  Basis/HDiv/HexI1Basis.h
  # Quadrilaterals
  Basis/HDiv/QuadI1Basis.h
  # Tetrahedra
  Basis/HDiv/TetI1Basis.h
  # Triangles
  Basis/HDiv/TriI1Basis.h
  # Wedges
  Basis/HDiv/WdgI1Basis.h
  #
  # HCurl basis functions
  #
  # Hexahedra
  Basis/HCurl/HexI1Basis.h
  # Quadrilaterals
  Basis/HCurl/QuadI1Basis.h
  # Tetrahedra
  Basis/HCurl/TetI1Basis.h
  # Triangles
  Basis/HCurl/TriI1Basis.h
  # Wedges
  Basis/HCurl/WdgI1Basis.h

  #
  # Constant basis functions
  #
  Basis/Constant/CellC0Basis.h
  Basis/Constant/CellC0Gradient.h
)
foreach(file IN LISTS basis_files)
  get_filename_component(basis_name "${file}" NAME_WE)
  get_filename_component(basis_path "${file}" DIRECTORY)
  string(REPLACE "/" "_" basis_var "${basis_path}/${basis_name}")
  vtk_encode_string(
    INPUT         "${file}"
    NAME          "${basis_var}"
    EXPORT_SYMBOL "VTKFILTERSCELLGRID_NO_EXPORT"
    EXPORT_HEADER "vtkFiltersCellGridModule.h"
    HEADER_OUTPUT header
    SOURCE_OUTPUT source)
  list(APPEND sources
    "${source}")
  list(APPEND private_headers
    "${header}")
endforeach()


vtk_module_add_module(VTK::FiltersCellGrid
  CLASSES ${classes}
  HEADERS ${header} ${headers}
  SOURCES ${sources}
  TEMPLATES ${templates}
  PRIVATE_HEADERS ${private_headers}
)
