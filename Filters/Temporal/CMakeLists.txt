set(classes
  vtkCriticalTime
  vtkForceStaticMesh
  vtkGenerateTimeSteps
  vtkDataObjectMeshCache
  vtkTemporalInterpolator
  vtkTemporalSmoothing)

vtk_module_add_module(VTK::FiltersTemporal
  CLASSES ${classes})

vtk_add_test_mangling(VTK::FiltersTemporal)
