// SPDX-FileCopyrightText: Copyright (c) Ken Martin, Will Schroeder, Bill Lorensen
// SPDX-License-Identifier: BSD-3-Clause
#include "vtkCollectionIterator.h"
#include "vtkCollection.h"
#include "vtkObjectFactory.h"

VTK_ABI_NAMESPACE_BEGIN
vtkStandardNewMacro(vtkCollectionIterator);

//------------------------------------------------------------------------------
vtkCollectionIterator::vtkCollectionIterator()
{
  this->Collection = nullptr;
  this->CurrentIndex = 0;
}

//------------------------------------------------------------------------------
vtkCollectionIterator::~vtkCollectionIterator()
{
  this->SetCollection(nullptr);
}

//------------------------------------------------------------------------------
void vtkCollectionIterator::PrintSelf(ostream& os, vtkIndent indent)
{
  this->Superclass::PrintSelf(os, indent);
  if (this->Collection)
  {
    os << indent << "Collection: " << this->Collection << "\n";
  }
  else
  {
    os << indent << "Collection: (none)\n";
  }
}

//------------------------------------------------------------------------------
void vtkCollectionIterator::SetCollection(vtkCollection* collection)
{
  vtkSetObjectBodyMacro(Collection, vtkCollection, collection);
  this->GoToFirstItem();
}

//------------------------------------------------------------------------------
void vtkCollectionIterator::GoToFirstItem()
{
  this->CurrentIndex = 0;
}

//------------------------------------------------------------------------------
void vtkCollectionIterator::GoToNextItem()
{
  if(!this->IsDoneWithTraversal())
  {
    this->CurrentIndex++;
  }
}

//------------------------------------------------------------------------------
int vtkCollectionIterator::IsDoneWithTraversal()
{
  return (!this->Collection ||
    this->CurrentIndex >= this->Collection->collectionElements.size()) ? 1 : 0;
}

//------------------------------------------------------------------------------
vtkObject* vtkCollectionIterator::GetCurrentObject()
{
  if (!this->IsDoneWithTraversal())
  {
    return this->Collection->collectionElements[this->CurrentIndex]->Item;
  }
  return nullptr;
}
VTK_ABI_NAMESPACE_END
