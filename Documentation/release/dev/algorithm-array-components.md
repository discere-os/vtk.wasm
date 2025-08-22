## Specify array components to process

Your algorithm or pipeline can now specify not just an array to process,
but also a component of that array, using new overloaded signatures of the
`vtkAlgorithm::SetInputArrayToProcess()` method. This also includes support
for L₁, L₂, or L∞ norms of tuples rather than choosing a single tuple to
be processed.

Similarly, algorithms can now ask their parent `vtkAlgorithm` class to pass
them a single-component array holding the component/norm requested above
rather than extracting the component of the array specified by the pipeline.

### Asking a filter to process input components

Let's consider 3 examples to illustrate what's changed and what hasn't.
We'll assume your data has a vector-valued cell-data array named `velocity` with 3 components
and you want to pass it to a `filter` that uses a single component of the array.

1. Call `filter->SetInputArrayToProcess(0, 0, 0, vtkDataObject::FIELD_ASSOCIATION_CELL, "velocity");`
   to have `filter` treat each tuple as it has in the past (where each tuple has 3 components).
   This uses pre-existing methods and works just as it has in the past.
2. Call `filter->SetInputArrayToProcess(0, 0, 0, vtkDataObject::FIELD_ASSOCIATION_CELL, "velocity", 1);`
   to have `filter` use only the _y_ component of the velocity vector.
3. Call `filter->SetInputArrayToProcess(0, 0, 0, vtkDataObject::FIELD_ASSOCIATION_CELL, "velocity", vtkArrayComponents::L2Norm);`
   to have `filter` process the L₂-norm of the each velocity tuple.

As you can see, `SetInputArrayToProcess` now takes an optional value at the end of its arguments
to indicate either a non-negative component number or a special enumerant from the `vtkArrayComponents`
enum to indicate a norm should be computed.

### Processing array components inside your algorithm

There is also a new method of `vtkAlgorithm` called `GetInputArrayComponent()` that you can use
to determine whether the pipeline is requesting a specific component or not.
If the array is intended to be taken as-is (i.e., use all components of the tuple), then the
value returned will be `vtkArrayComponents::AllComponents`.
Otherwise, the returned integer will be either non-negative (indicating a specific component)
or a value from the `vtkArrayComponents` enum indicating a norm should be computed.

To make using specific components of arrays easier, `vtkAlgorithm` now also provides methods named
`vtkAlgorithm::GetInputArray()` that will *either* return the original array or – if a
component/norm is requested – create a `vtkImplicitArray` subclass that fetches the configured
component (or computes the norm) on the fly each time a value is requested.
String- and variant-arrays cannot use `vtkImplicitArray`, so new single-component arrays of the
same type are created for those cases. To support the latter, the `CopyComponent()` method of
`vtkDataArray` has been moved to `vtkAbstractArray` and its signature modified to accept abstract
arrays as inputs. The original signature on `vtkDataArray` has been kept as an overload to avoid
the overhead of safe-downcasting to a data-array.

Because a smart-pointer to the array is returned, you can use it inside `RequestData()` without
worrying about deleting it before returning. You can also override the requested component it
fetches if your algorithm needs access to other tuple data.

To match the 3 examples above, you can simply call

```cpp
  vtkSmartPointer<vtkDataArray> arrayToProcess = filter->GetInputArray(0);
```

and you'll be passed – depending on which of the 3 respective cases above you consider:

1. the original array with 3 components (_x_, _y_, _z_) as the user indicated `velocity`
   should be processed as a vector.
2. a `vtkImplicitArray` with 1 component but the same number of tuples as the `velocity` array;
   each tuple will hold only the _y_ component of `velocity`).
3. a `vtkImplicitArray` with 1 component but the same number of tuples as the `velocity` array;
   each tuple will hold the L₂ norm (= sqrt(_x² + y² + z²_)) of each tuple in `velocity`.

When L₁ or L₂ norms are requested for integer-valued arrays, the implicit array returned to
you will have `double`-precision values. All other norm- and component-selections will return
implicit arrays whose type matches the input array type. Thus, if `velocity` was a `vtkCharArray` and
an L∞ norm was requested, you will be passed a `char`-valued implicit array back.
This was done since the L₁ and L₂ norms may run into overflow and/or precision issues if the
storage type of component values is used to hold norm values.

## New implicit array backends

To support the changes to `vtkAlgorithm` above, VTK now includes new backend types for
`vtkImplicitArray`:

* `vtkNormImplicitBackend<ValueType, NormType>` – compute a norm for each input tuple.
* `vtkComponentImplicitBackend<ValueType>` – present a view of an array that is a single component.

## Modified vtkDataArray::CopyComponents signature

As mentioned above, the `CopyComponent()` method of `vtkDataArray` has been moved to
`vtkAbstractArray` and its signature modified to accept abstract arrays as inputs.
This means you may copy components of variant- and string-valued arrays (into other
variant- and string-arrays; no type conversion is attempted).

Also, it returns a boolean indicating whether component-copying was successful (true)
or not (false). The method will still print error messages in the case of failure.
The original signature on `vtkDataArray` has been kept as an overload to avoid the
overhead of safe-downcasting to a data-array.
