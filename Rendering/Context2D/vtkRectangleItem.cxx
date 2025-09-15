// SPDX-FileCopyrightText: Copyright (c) Ken Martin, Will Schroeder, Bill Lorensen
// SPDX-License-Identifier: BSD-3-Clause
#include "vtkRectangleItem.h"

#include "vtkContext2D.h"
#include "vtkObjectFactory.h"

VTK_ABI_NAMESPACE_BEGIN

//----------------------------------------------------------------------------
vtkStandardNewMacro(vtkRectangleItem);

//----------------------------------------------------------------------------
vtkRectangleItem::vtkRectangleItem()
  : Position{ 0.0f, 0.0f }
{
}

//----------------------------------------------------------------------------
bool vtkRectangleItem::Paint(vtkContext2D* painter)
{
  painter->DrawRect(
    Position.GetX(), Position.GetY(), Position.GetX() + 100.0f, Position.GetX() + 100.0f);

  return true;
}

//----------------------------------------------------------------------------
bool vtkRectangleItem::Hit(const vtkContextMouseEvent& mouse)
{
  return this->Superclass::Hit(mouse);
}

//----------------------------------------------------------------------------
bool vtkRectangleItem::MouseEnterEvent(const vtkContextMouseEvent& mouse)
{
  return this->Superclass::MouseEnterEvent(mouse);
}

//----------------------------------------------------------------------------
bool vtkRectangleItem::MouseMoveEvent(const vtkContextMouseEvent& mouse)
{
  return this->Superclass::MouseMoveEvent(mouse);
}

//----------------------------------------------------------------------------
bool vtkRectangleItem::MouseLeaveEvent(const vtkContextMouseEvent& mouse)
{
  return this->Superclass::MouseLeaveEvent(mouse);
}

//----------------------------------------------------------------------------
bool vtkRectangleItem::MouseButtonPressEvent(const vtkContextMouseEvent& mouse)
{
  return this->Superclass::MouseButtonPressEvent(mouse);
}

//----------------------------------------------------------------------------
bool vtkRectangleItem::MouseButtonReleaseEvent(const vtkContextMouseEvent& mouse)
{
  return this->Superclass::MouseButtonReleaseEvent(mouse);
}

//----------------------------------------------------------------------------
void vtkRectangleItem::PrintSelf(ostream& os, vtkIndent indent)
{
  this->Superclass::PrintSelf(os, indent);
  os << indent << "Position: " << Position.GetX() << ", " << Position.GetY() << endl;
}

VTK_ABI_NAMESPACE_END
