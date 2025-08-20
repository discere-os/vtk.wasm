// SPDX-FileCopyrightText: Copyright (c) Ken Martin, Will Schroeder, Bill Lorensen
// SPDX-License-Identifier: BSD-3-Clause

#include "vtkImageItem.h"

#include "vtkBrush.h"
#include "vtkContext2D.h"
#include "vtkContextMouseEvent.h"
#include "vtkContextScene.h"
#include "vtkImageData.h"
#include "vtkObjectFactory.h"
#include "vtkPen.h"

#include "vtkLogger.h"

//------------------------------------------------------------------------------
VTK_ABI_NAMESPACE_BEGIN
vtkStandardNewMacro(vtkImageItem);

//------------------------------------------------------------------------------
vtkCxxSetObjectMacro(vtkImageItem, Image, vtkImageData);

//------------------------------------------------------------------------------
vtkImageItem::vtkImageItem()
{
  this->Position[0] = this->Position[1] = 0;
  this->Image = nullptr;
  this->MouseOver = false;
  this->DefaultPen->SetColor(0, 0, 0);
  this->DefaultBrush->SetColor(255, 0, 0, 255);
  this->MouseOverBrush->SetColor(0, 255, 0, 255);
}

//------------------------------------------------------------------------------
vtkImageItem::~vtkImageItem()
{
  this->SetImage(nullptr);
}

//------------------------------------------------------------------------------
bool vtkImageItem::MouseMoveEvent(const vtkContextMouseEvent&)
{
  return true;
}

//------------------------------------------------------------------------------
bool vtkImageItem::MouseEnterEvent(const vtkContextMouseEvent&)
{
  this->MouseOver = true;
  this->GetScene()->SetDirty(true);

  return true;
}

//------------------------------------------------------------------------------
bool vtkImageItem::MouseLeaveEvent(const vtkContextMouseEvent&)
{
  this->MouseOver = false;
  this->GetScene()->SetDirty(true);

  return true;
}

//------------------------------------------------------------------------------
bool vtkImageItem::Hit(const vtkContextMouseEvent& mouse)
{
  if (!this->GetVisible() || !this->GetInteractive())
  {
    return false;
  }

  vtkVector2f pos = mouse.GetPos();
  std::array<double, 2> xDim = { this->Position[0],
    this->Position[0] + (double)this->Image->GetDimensions()[0] };
  std::array<double, 2> yDim = { this->Position[1],
    this->Position[1] + (double)this->Image->GetDimensions()[1] };
  if (pos.GetX() > xDim[0] && pos.GetX() < xDim[1] && pos.GetY() > yDim[0] && pos.GetY() < yDim[1])
  {
    return true;
  }
  else
  {
    return this->vtkAbstractContextItem::Hit(mouse);
  }
}

//------------------------------------------------------------------------------
bool vtkImageItem::MouseButtonPressEvent(const vtkContextMouseEvent& mouse)
{
  return true;
}

//------------------------------------------------------------------------------
bool vtkImageItem::MouseButtonReleaseEvent(const vtkContextMouseEvent& mouse)
{
  return true;
}

//------------------------------------------------------------------------------
bool vtkImageItem::Paint(vtkContext2D* painter)
{
  this->CachedPen->DeepCopy(painter->GetPen());
  painter->ApplyPen(this->DefaultPen);
  this->CachedBrush->DeepCopy(painter->GetBrush());
  painter->ApplyBrush(this->MouseOver ? this->MouseOverBrush : this->DefaultBrush);

  painter->DrawRect(this->Position[0], this->Position[1], 100, 100);

  if (this->Image)
  {
    int dims[3];
    this->Image->GetDimensions(dims);
    if (dims[0] == 0 || dims[1] == 0 || dims[2] == 0)
    {
      return true;
    }

    // Draw our image in the bottom left corner of the item
    painter->DrawImage(this->Position[0], this->Position[1], this->Image);
  }

  painter->ApplyPen(this->CachedPen);
  painter->ApplyBrush(this->CachedBrush);
  return true;
}

//------------------------------------------------------------------------------
void vtkImageItem::PrintSelf(ostream& os, vtkIndent indent)
{
  this->Superclass::PrintSelf(os, indent);
}
VTK_ABI_NAMESPACE_END
