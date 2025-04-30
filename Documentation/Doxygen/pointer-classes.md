# A Tour of VTK Pointer Classes

One way in which VTK’s API differs from that of other libraries is
that all `vtkObjectBase`-derived classes must be allocated from the
heap. This means that we tend to deal with raw pointers a lot more
often than those developing code using other libraries and frameworks,
such as the standard template library, Boost and Qt. This has led to
the addition of several templated classes to make pointer management,
along with allocation and deallocation, easier.

The idea behind the use of smart pointers is reference counting and
more automated memory managment. If the object goes out of scope, and
it is not being used anywhere else, it will be deleted
automatically. This is an important part of writing exception-safe
code. With the proper use of smart pointers, you should never see an
explicit `Delete` invocation in your code. The smart pointer classes,
and which one is most appropriate, is summarized below.

Note: `vtkSmartPointer` in combination with the internal reference
counting of `vtkObject` reproduces much of the functionality of the
`std::shared_ptr` template class introduced in the C++ Standard.  If
you're familiar with `shared_ptr`, then you already know most of how to
use `vtkSmartPointer`. The principle difference is that, in VTK, the
reference count is stored in the object, not the smart pointer. A
`vtkObject` "owns itself", and the special `vtkSmartPointer<>::New()`
method creates an object and smart pointer in one step, with the
pointer holding the initial ownership of the object.

## vtkNew

The newest addition to the set of pointer classes is `vtkNew`, which is
designed to allocate and hold a VTK object. Due to the nature of VTK
constructors (no arguments), it is a very simple class; on
construction it allocates a new VTK object of the type specified, and
on destruction it will call the `Delete()` method of the class.

```cpp
vtkNew<vtkPoints> points;
points->SetDataTypeToDouble();
```

This class effectively maintains ownership of the object, provides a
very compact way of allocating VTK objects, and assures that they will
be deleted when the pointer goes out of scope in much the same way as
stack allocated objects. The class is new in VTK 5.8.0. To pass the
raw pointer to other classes it is necessary to use the `GetPointer()`
method,

```cpp
myObject->SetPoints(points.GetPointer());
```

This class can also be used as a member variable in classes where the
class contains instances of other VTK classes that should be allocated
on construction, and deallocated on destruction. It is not necessary
to include the header of the class the vtkNew pointer will use in the
header, just the implementation file containing the constructor
definition.  If the member variable can be changed in the API of the
class (for example through a `Set...()` method), `vtkSmartPointer` would be
a better choice.

## vtkSmartPointer

This is the oldest of the pointer classes, providing a container that
holds a reference to a `vtkObjectBase` reference.  The `vtkSmartPointer`
class is templated and derived from `vtkSmartPointerBase`. It adds
automatic casting for objects held by its superclass. To allocate a
new VTK object and store it in a `vtkSmartPointer` use

```cpp
vtkSmartPointer<vtkPoints> points = vtkSmartPointer<vtkPoints>::New();
```

Using the contained object works in much the same way as using `vtkNew`.
```cpp
points->SetDataTypeToDouble();
```

This pointer class also allows implicit casts to the underlying
pointer, and so to pass the instance to another class is a little
simpler as it looks just like a normal pointer to the function, for
example,
```cpp
myObject->SetPoints(points);
```

The `vtkSmartPointer` class can also be used as a member variable. It is
more suitable for the case where the class has API to set what the
member variable is pointing to, while maintaining ownership of that
class. On assignment, the smart pointer will increment the reference
count of the object, and on destruction (or allocation of a different
instance to the smart pointer) the reference count will be
decremented. This can be especially helpful in the case of things such
as input data, where the user of a class can set vtkImageData, for
example, as the input, which is stored by the class in a member
variable of type `vtkSmartPointer<vtkImageData>` and can then be used
later. If the image that was passed in is later deleted the smart
pointer assures that the reference count is still non-zero and the
object remains valid. It can cause issues with reference loops in some
cases, and there are also situations where it is more helpful to
simply hold on to a pointer that will become null should the instance
be deleted. The `vtkWeakPointer` class addresses these use cases.

## vtkWeakPointer

The `vtkWeakPointer` class is the third of our pointer classes,
providing a weak reference to a `vtkObject`. This means that assigning
to the `vtkWeakPointer` does not increase the reference count of the
instance. When the instance being pointed to is destroyed, the
vtkWeakPointer being held on to gets set to null, avoiding issues with
dangling pointers. It is especially useful in cases where you need to
hold on to a pointer for an instance, but there is no need to keep it
around should it be deleted. This often makes it far easier to avoid
any reference loops as well.
```cpp
vtkTable *table = vtkTable::New();
vtkWeakPointer<vtkTable> weakTable = table;
```

The `weakTable` will remain valid until `Delete()` is called, so in
the following code `weakTable` will never evaluate to true.

```cpp
table->Delete();
if (weakTable)
{
  // We’ll never get here, as table was deleted.
  vtkIdType num = weakTable->GetNumberOfColumns();
}
```

This makes it very easy to check for null before doing anything with
the pointer. It is again useful for member variables of classes, in
the case where there is no need to maintain ownership of the instance
being pointed to.  It should be noted that the above code is not
thread safe.

## Use of Pointer Classes

As mentioned previously, each of the pointer classes can be used for
member variables in classes. They have different attributes, and so
the intended API around the data being pointed to should be
considered.

`vtkNew`: Strong ownership, where the class instantiates an object
which it owns for the lifetime of the class.  The member cannot be
changed in place (much like stack variables).

`vtkSmartPointer`: Ownership of the instance is maintained. The class
may or may not instantiate the initial object and the instance being
pointed to can be changed.

`vtkWeakPointer`: Weak ownership, where the class does not instantiate
an object. If the object instance is deleted, then the weak pointer is
null, which avoids dangling pointers without ownership.

A simplified class definition might look like,
```cpp
#include “vtkObject.h”
#include “vtkNew.h”
#include “vtkSmartPointer.h”
#include “vtkWeakPointer.h”
class vtkTable;
class vtkExample
{
  static vtkExample * New();
  void SetInputTable(vtkTable *table);
  vtkTable * GetInputTable();
  void SetColorTable(vtkTable *table);
  vtkTable * GetColorTable();
  vtkTable * GetTableCache();
  protected:
  vtkExample();
  ~vtkExample();
  vtkNew<vtkTable> TableCache;
  vtkSmartPointer<vtkTable> InputTable;
  vtkWeakPointer<vtkTable> ColorTable;
};
```
The corresponding implementation file would contain,

```cpp
#include “vtkExample.h”
#include “vtkObjectFactory.h”
#include “vtkTable.h”
vtkStandardNewMacro(vtkExample)
vtkExample::vtkExample()
{
  this->InputTable = vtkSmartPointer<vtkTable>::New();
}
vtkExample::~vtkExample() { }
void vtkExample::SetInputTable(vtkTable *table)
{
  this->InputTable = table;
}
vtkTable * vtkExample::GetInputTable()
{
  return this->InputTable.GetPointer();
}
void vtkExample::SetColorTable(vtkTable *table)
{
  this->ColorTable = table;
}
vtkTable * vtkExample::GetColorTable()
{
  return this->ColorTable.GetPointer();
}
vtkTable * vtkExample::GetTableCache()
{
  return this->TableCache.GetPointer();
}
```

Note that there was no need to call `Delete()` on any of the member
variables. The `vtkNew` class allocates the `vtkTable` on construction,
and that instance cannot be replaced over the lifetime of the class
instance. When the class is destructed, the vtkNew object calls delete
on the table. Next, `vtkSmartPointer` allocates an initial instance of
`vtkTable`, which can later be replaced using `SetInputTable`. Finally
`vtkWeakPointer` may be set using `SetColorTable`; if it is, it will point
to that instance until it is destroyed.

## Pointer Class Interaction

The pointer classes all work with each other. The vtkNew class is
ideal for allocation of new objects in a very concise form. Since it
just decrements the reference count when it goes out of scope, it
works as expected when used with the other two pointer classes.

```cpp
vtkNew<vtkTable> nTable;    // Reference count of 1
vtkSmartPointer<vtkTable> spTable = nTable.GetPointer();
                            //  Reference count of 2
vtkWeakPointer<vtkTable> wpTable = nTable.GetPointer();
                            // Reference count of 2
```

Once the `nTable` and `spTable` objects go out of scope, the reference
count would drop to zero, and the wpTable would be set to null. There
is no assignment of objects to `vtkNew`, and so other pointers cannot be
assigned to it. Both `vtkSmartPointer` and `vtkWeakPointer` have implicit
casting to the pointer type of the class and define the equality
operator between them, and so the `GetPointer()` call is not strictly
necessary when converting between these two pointer types and raw
pointers.

## Use of vtkSmartPointer
One way to create a VTK object is:

```cpp
vtkObject* MyObject = vtkObject::New();
```

This method, however, can (and likely will) lead to memory management issues at some point or another. You must manually delete the object

```cpp
MyObject->Delete();
```

or you will have a memory leak. VTK's solution to this ever-annoying problem is the smart pointer. To use it, you must

```cpp
#include <vtkSmartPointer.h>
```

Then you can create an object as follows:

```cpp
vtkSmartPointer<vtkObject> MyObject = vtkSmartPointer<vtkObject>::New();
```

Note the special syntax on the right of the assignment. One almost never wants to assign a raw object pointer to a smart pointer, as is done here:
```cpp
vtkSmartPointer<vtkObject> MyObject = vtkObject::New();
```

This is almost always a coding error, because the reference count is incremented, requiring an explicit Delete later.

### Putting an Existing Object into a Smart Pointer

When putting a VTK object allocated elsewhere into a Smart pointer use the TakeReference method. This passes the object's self-ownership to the smart pointer:

```cpp
vtkPolyData *NewMesh()
{
  vtkPolyData *pd = vtkPolyData::New();
  // build the mesh
  // ...
  return pd;
}

vtkSmartPointer<vtkPolyData> MyObject;
MyObject.TakeReference(NewMesh());
```

Because MyObject now owns the dataset, there is no need to invoke the Delete method.

The Take method should be used on the right hand side of smart pointer assignments. For example:
```cpp
vtkSmartPointer<vtkPolyData> MyObject
  = vtkSmartPointer<vtkPolyData>::Take(NewMesh());
```

A word of caution, Take is a static member function and as such won't modify the smart pointer instance. The following illustrates this '''incorrect''' usage.

```cpp
vtkSmartPointer<vtkPolyData> MyObject;
MyObject.Take(NewMesh());     // WRONG!! MyObject remains empty!
MyObject->GetNumberOfCells(); // SEGV!!
```

### Getting an Object with a Smart Pointer

When not allocating memory for an object, you can still use smart pointers. Take this simple example:
```cpp
vtkSmartPointer<vtkXMLPolyDataReader> Reader = vtkSmartPointer<vtkXMLPolyDataReader>::New();
vtkPolyData* pd = Reader->GetOutput();
```
vs
```cpp
vtkSmartPointer<vtkPolyData> pd = Reader->GetOutput();
```

In the first case, when the reader object goes out of scope, the data is deleted. In the second case, by using a smart pointer we have incremented the data's reference count by 1, so the data will not be deleted until the reader AND the polydata object go out of scope.

### Passing a Smart Pointer to a function

If you have a smart pointer, you can pass it to a function that accepts either a smart pointer or a normal pointer.

Smart pointer parameter:
```cpp
void MyFunction(vtkSmartPointer<vtkPolyData> polydata)
{
}

...

vtkSmartPointer<vtkPolyData> polydata = vtkSmartPointer<vtkPolyData>::New();
MyFunction(polydata);
```

Normal pointer parameter:
```cpp
void MyFunction(vtkPolyData* polydata)
{
}

...

vtkSmartPointer<vtkPolyData> polydata = vtkSmartPointer<vtkPolyData>::New();
MyFunction(polydata.GetPointer());
```

The reverse is also true. If you have a normal pointer, you can pass it to a function that accepts either a smart pointer or a normal pointer.

Smart pointer parameter:
```cpp
void MyFunction(vtkSmartPointer<vtkPolyData> polydata)
{
}

...

vtkPolyData* polydata = vtkPolyData::New();
MyFunction(polydata);
```

Normal pointer parameter:
```cpp
void MyFunction(vtkPolyData* polydata)
{
}

...

vtkPolyData* polydata = vtkPolyData::New();
MyFunction(polydata);
```

### Returning a Smart Pointer

'''Correct'''

You should define a function like this:
```cpp
vtkSmartPointer<vtkPolyData> MyFunction()
{
  vtkSmartPointer<vtkPolyData> myObject = vtkSmartPointer<vtkPolyData>::New();
  return myObject;
}
```

And call the function using:
```cpp
vtkSmartPointer<vtkPolyData> MyPolydata = MyFunction();
```

The smart pointer in the function is copied to the smart pointer in the caller, so the reference count remains unchanged and the associated object is not deleted.

'''Incorrect'''

```cpp
vtkPolyData* MyFunction()
{
  vtkSmartPointer<vtkPolyData> MyObject = vtkSmartPointer<vtkPolyData>::New();
  return MyObject;
}

vtkPolyData* MyPolydata = MyFunction();
```

In this case, the smart pointer is converted to a raw pointer before being returned to the caller. As the function exits, the smart pointer's reference count goes to zero and the actual object is deleted, leaving the raw pointer dangling, pointing at freed memory.

### Using Smart Pointers as Class Member Variables

Smart pointers make class destructors simple, by automatically releasing ownership of shared objects.

Declare the pointer like this:
```cpp
class MyClass
{
  vtkSmartPointer<vtkFloatArray> Distances;
};
```

You can initialize the smart pointer in your constructor using an initializer:
```cpp
MyClass::MyClass()
: Distances(vtkSmartPointer<vtkFloatArray>::New())
{}
```

Or you can initialize it with an assignment statement:
```cpp
MyClass::MyClass()
{
  Distances = vtkSmartPointer<vtkFloatArray>::New();
}
```

There is no need to explicitly Delete the object in your class destructor. By using smart pointers in your classes, your destructors become much simpler. You may find that you don't have to write a destructor at all, as the default destructor will Delete all your objects through the magic of the smart pointer.


## Equivalent operations with and without smart pointers

Here is an example of equivalent operations with and without smart pointers:

```cpp
#include <vtkFloatArray.h>
#include <vtkSmartPointer.h>

void WithSmartPointers();
void WithoutSmartPointers();

int main(int argc, char *argv[])
{
  WithSmartPointers();
  WithoutSmartPointers();

  return 0;
}

void WithSmartPointers()
{
  vtkSmartPointer<vtkFloatArray> Distances = vtkSmartPointer<vtkFloatArray>::New();
}

void WithoutSmartPointers()
{
  vtkFloatArray* Distances = vtkFloatArray::New();
  Distances->Delete();
}
```

## Conclusions
Each of the classes has online documentation, and each satisfies a
specific need in VTK. They should make memory management in your
classes and applications simpler if used correctly, reducing line
counts and decreasing code complexity. They are also suitable for use
in classes, and only their header needs to be included in the
declaration file. The new `vtkNew` class is especially useful in things
like tests and small sample applications where several classes must be
allocated. The `vtkSmartPointer` and `vtkWeakPointer` complement one
another where pointers must be held on to for later use.


## Reference
This document is based on a blog post at
https://www.kitware.com/a-tour-of-vtk-pointer-classes/
and a wiki entry at
https://vtk.org/Wiki/VTK/Tutorials/SmartPointers
