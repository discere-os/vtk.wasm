// SPDX-FileCopyrightText: Copyright (c) Ken Martin, Will Schroeder, Bill Lorensen
// SPDX-License-Identifier: BSD-3-Clause
#include "vtkCollection.h"

#include "vtkCollectionIterator.h"
#include "vtkGarbageCollector.h"
#include "vtkObjectFactory.h"

#include <cassert>
#include <cmath>
#include <cstdlib>

VTK_ABI_NAMESPACE_BEGIN
vtkStandardNewMacro(vtkCollection);

// Construct with empty list.
vtkCollection::vtkCollection()
{
  this->NumberOfItems = 0;
  this->Top = nullptr;
  this->Bottom = nullptr;
  this->Current = 0;
}

// Destructor for the vtkCollection class. This removes all
// objects from the collection.
vtkCollection::~vtkCollection()
{
  this->RemoveAllItems();
}

// protected function to delete an element. Internal use only.
void vtkCollection::DeleteElement(vtkCollectionElement* e)
{
  if (e->Item != nullptr)
  {
    e->Item->UnRegister(this);
  }
  delete e;
}

// protected function to remove an element. Internal use only.
void vtkCollection::RemoveElement(vtkCollectionElement* elem, vtkCollectionElement* prev)
{
  assert(elem);

  // Find the element in the vector
  auto it = std::find(collectionElements.begin(), collectionElements.end(), elem);
  if (it != collectionElements.end())
  {
    // Update linked list pointers
    if (prev)
    {
      prev->Next = elem->Next;
    }
    else
    {
      this->Top = elem->Next;
    }

    if (!elem->Next)
    {
      this->Bottom = prev;
    }

    if (this->collectionElements[this->Current] == elem)
    {
      this->Current++;
    }

    // Remove from vector
    collectionElements.erase(it);

    this->NumberOfItems--;
    this->DeleteElement(elem);
  }
}

// Add an object to the bottom of the list. Does not prevent duplicate entries.
void vtkCollection::AddItem(vtkObject* a)
{
  vtkCollectionElement* elem = new vtkCollectionElement;

  if (!this->Top)
  {
    this->Top = elem;
  }
  else
  {
    this->Bottom->Next = elem;
  }
  this->Bottom = elem;

  a->Register(this);
  elem->Item = a;
  elem->Next = nullptr;

  // Add to vector
  collectionElements.push_back(elem);

  this->NumberOfItems++;
  this->Modified();
}

// Insert an object into the list. There must be at least one
// entry pre-existing.
void vtkCollection::InsertItem(int i, vtkObject* a)
{
  if (i >= this->NumberOfItems || !this->Top)
  {
    return;
  }

  vtkCollectionElement* elem = new vtkCollectionElement;
  vtkCollectionElement* curr = this->Top;

  if (i < 0)
  {
    this->Top = elem;
    elem->Next = curr;
    // Insert at beginning of vector
    collectionElements.insert(collectionElements.begin(), elem);
  }
  else
  {
    vtkCollectionElement* next = curr->Next;

    int j = 0;
    while (j != i)
    {
      curr = next;
      next = curr->Next;
      j++;
    }

    curr->Next = elem;
    if (curr == this->Bottom)
    {
      this->Bottom = elem;
    }
    else
    {
      elem->Next = next;
    }

    // Insert into vector at the correct position
    auto it = std::find(collectionElements.begin(), collectionElements.end(), curr);
    if (it != collectionElements.end())
    {
      collectionElements.insert(it + 1, elem);
    }
  }

  a->Register(this);
  elem->Item = a;

  this->NumberOfItems++;
  this->Modified();
}

// Remove an object from the list. Removes the first object found, not
// all occurrences. If no object found, list is unaffected.  See warning
// in description of RemoveItem(int).
void vtkCollection::RemoveItem(vtkObject* a)
{
  if (!this->Top || !a)
  {
    return;
  }

  // Search through vector instead of linked list
  for (auto it = collectionElements.begin(); it != collectionElements.end(); ++it)
  {
    if ((*it)->Item == a)
    {
      vtkCollectionElement* elem = *it;
      vtkCollectionElement* prev = (it == collectionElements.begin()) ? nullptr : *(it - 1);

      this->RemoveElement(elem, prev);
      this->Modified();
      return;
    }
  }
}

// Remove all objects from the list.
void vtkCollection::RemoveAllItems()
{
  // Don't modify if collection is empty
  if (this->NumberOfItems == 0)
  {
    return;
  }

  // Remove all elements from the vector
  while (!collectionElements.empty())
  {
    vtkCollectionElement* elem = collectionElements.back();
    this->RemoveElement(elem, (collectionElements.size() > 1) ? collectionElements[collectionElements.size() - 2] : nullptr);
  }

  this->Modified();
}

// Search for an object and return location in list. If location == -1,
// object was not found.
int vtkCollection::IndexOfFirstOccurence(vtkObject* a) VTK_FUTURE_CONST
{
  if (collectionElements.empty())
  {
    return -1;
  }

  // Search through vector instead of linked list
  for (size_t i = 0; i < collectionElements.size(); ++i)
  {
    if (collectionElements[i]->Item == a)
    {
      return static_cast<int>(i);
    }
  }

  return -1;
}

// Search for an object and return location in list. If location == 0,
// object was not found.
int vtkCollection::IsItemPresent(vtkObject* a) VTK_FUTURE_CONST
{
  if (collectionElements.empty())
  {
    return 0;
  }

  // Search through vector instead of linked list
  for (size_t i = 0; i < collectionElements.size(); ++i)
  {
    if (collectionElements[i]->Item == a)
    {
      return static_cast<int>(i + 1);
    }
  }

  return 0;
}

void vtkCollection::PrintSelf(ostream& os, vtkIndent indent)
{
  this->Superclass::PrintSelf(os, indent);

  os << indent << "Number Of Items: " << this->NumberOfItems << "\n";
}

// Get the i'th item in the collection. nullptr is returned if i is out
// of range
vtkObject* vtkCollection::GetItemAsObject(int i) VTK_FUTURE_CONST
{
  if (i < 0 || i >= this->NumberOfItems)
  {
    return nullptr;
  }

  return collectionElements[i]->Item;
}

// Replace the i'th item in the collection with a
void vtkCollection::ReplaceItem(int i, vtkObject* a)
{
  if (i < 0 || i >= this->NumberOfItems)
  {
    return;
  }

  // Direct vector access instead of linked list traversal
  vtkCollectionElement* elem = collectionElements[i];

  // Take care of reference counting
  if (elem->Item != nullptr)
  {
    elem->Item->UnRegister(this);
  }
  a->Register(this);

  elem->Item = a;

  this->Modified();
}

// Remove the i'th item in the list.
// Be careful if using this function during traversal of the list using
// GetNextItemAsObject (or GetNextItem in derived class).  The list WILL
// be shortened if a valid index is given!  If this->Current is equal to the
// element being removed, have it point to then next element in the list.
void vtkCollection::RemoveItem(int i)
{
  if (i < 0 || i >= this->NumberOfItems)
  {
    return;
  }

  // Direct vector access
  vtkCollectionElement* elem = collectionElements[i];
  vtkCollectionElement* prev = (i > 0) ? collectionElements[i-1] : nullptr;

  this->RemoveElement(elem, prev);
  this->Modified();
}

vtkCollectionIterator* vtkCollection::NewIterator()
{
  vtkCollectionIterator* it = vtkCollectionIterator::New();
  it->SetCollection(this);
  return it;
}

//------------------------------------------------------------------------------
void vtkCollection::ReportReferences(vtkGarbageCollector* collector)
{
  this->Superclass::ReportReferences(collector);
  // Use vector iteration instead of linked list
  for (auto& elem : collectionElements)
  {
    vtkGarbageCollectorReport(collector, elem->Item, "Element");
  }
}
VTK_ABI_NAMESPACE_END
