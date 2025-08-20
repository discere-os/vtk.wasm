// SPDX-FileCopyrightText: Copyright (c) Ken Martin, Will Schroeder, Bill Lorensen
// SPDX-License-Identifier: BSD-3-Clause

#ifndef vtkRectangleItem_h
#define vtkRectangleItem_h

#include "vtkContextItem.h"
#include "vtkRenderingContext2DModule.h" // For export macro
#include "vtkVector.h"
#include "vtkWrappingHints.h" // For VTK_MARSHALAUTO

VTK_ABI_NAMESPACE_BEGIN

class VTKRENDERINGCONTEXT2D_EXPORT VTK_MARSHALAUTO vtkRectangleItem : public vtkContextItem
{
public:
  vtkTypeMacro(vtkRectangleItem, vtkContextItem);
  void PrintSelf(ostream& os, vtkIndent indent) override;

  static vtkRectangleItem* New();

  /**
   * Paint event for the item.
   */
  bool Paint(vtkContext2D* painter) override;

  /**
   * Returns true if the supplied x, y coordinate is inside the item.
   */
  bool Hit(const vtkContextMouseEvent& mouse) override;

  /**
   * Mouse enter event.
   */
  bool MouseEnterEvent(const vtkContextMouseEvent& mouse) override;

  /**
   * Mouse move event.
   */
  bool MouseMoveEvent(const vtkContextMouseEvent& mouse) override;

  /**
   * Mouse leave event.
   */
  bool MouseLeaveEvent(const vtkContextMouseEvent& mouse) override;

  /**
   * Mouse button down event.
   */
  bool MouseButtonPressEvent(const vtkContextMouseEvent& mouse) override;

  /**
   * Mouse button release event.
   */
  bool MouseButtonReleaseEvent(const vtkContextMouseEvent& mouse) override;

protected:
  vtkRectangleItem();
  ~vtkRectangleItem() override = default;

  vtkVector2f Position;

private:
  vtkRectangleItem(const vtkRectangleItem&) = delete;
  void operator=(const vtkRectangleItem&) = delete;
};

VTK_ABI_NAMESPACE_END
#endif // vtkRectangleItem_h
