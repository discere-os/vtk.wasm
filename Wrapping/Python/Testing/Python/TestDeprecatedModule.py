# FiltersHybrid module used to have a `vtkTemporalInterpolator` filter

from vtkmodules.vtkFiltersHybrid import vtkTemporalInterpolator

assert vtkTemporalInterpolator.__module__ == "vtkmodules.vtkFiltersTemporal", vtkTemporalInterpolator.__module__
vtkTemporalInterpolator()

import vtkmodules.vtkFiltersHybrid
assert "vtkTemporalInterpolator" in dir(vtkmodules.vtkFiltersHybrid)
