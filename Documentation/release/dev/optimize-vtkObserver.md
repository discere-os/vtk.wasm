## Performance optimizations for vtkObserver.

Reworked the observer implementation in `vtkObject` to store observations in
a `std::map` instead of a bespoke linked list implementation. Yields speedups
for `vtkObject::AddObserver`, `vtkObject::RemoveObserver`, and
`vtkObject::InvokeEvent`, especially in cases where a single object may have
many observers.
