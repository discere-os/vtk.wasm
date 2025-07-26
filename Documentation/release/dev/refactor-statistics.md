## Statistics algorithms refactored

`vtkStatisticsAlgorithm` and its subclasses have been refactored to produce
`vtkPartitionedDataSetCollection` instances for models rather than
`vtkMultiBlockDataSet` instances. This is a breaking change as it would be
very hard to reliably validate and test filters that could be configured to
produce different output types (especially since models are used as both
filter inputs and outputs).

As part of this change, `vtkPCAStatistics` has renamed its Test output
column from "Block" to "Partition," so if you have code that processes
the output of `vtkPCAStatistics` you may need to look for the column under
its new name (in addition to processing models in their new format).
