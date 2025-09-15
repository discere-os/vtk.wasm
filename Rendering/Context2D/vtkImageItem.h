// SPDX-FileCopyrightText: Copyright (c) Ken Martin, Will Schroeder, Bill Lorensen
// SPDX-License-Identifier: BSD-3-Clause

/**
 * @class   vtkImageItem
 * @brief   a vtkContextItem that draws a supplied image in the
 * scene.
 *
 *
 * This vtkContextItem draws the supplied image in the scene.
 */

#ifndef vtkImageItem_h
#define vtkImageItem_h

#include "vtkContextItem.h"
#include "vtkRenderingContext2DModule.h" // For export macro
#include "vtkSmartPointer.h"             // For SP ivars.
#include "vtkWrappingHints.h"            // For VTK_MARSHALAUTO

VTK_ABI_NAMESPACE_BEGIN
class vtkImageData;
class vtkBrush;
class vtkPen;

class VTKRENDERINGCONTEXT2D_EXPORT VTK_MARSHALAUTO vtkImageItem : public vtkContextItem
{
public:
  struct Dimensions
  {
    double XMin = 0.0, XMax = 0.0;
    double YMin = 0.0, YMax = 0.0;
  };

  vtkTypeMacro(vtkImageItem, vtkContextItem);
  void PrintSelf(ostream& os, vtkIndent indent) override;

  static vtkImageItem* New();

  /**
   * Paint event for the item.
   */
  bool Paint(vtkContext2D* painter) override;

  /**
   * Set the image of the item.
   */
  void SetImage(vtkImageData* image);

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

  vtkGetObjectMacro(DefaultPen, vtkPen);

  ///@{
  /**
   * Get the image of the item.
   */
  vtkGetObjectMacro(Image, vtkImageData);
  ///@}

  ///@{
  /**
   * Set the position of the bottom corner of the image.
   */
  vtkSetVector2Macro(Position, float);
  ///@}

  ///@{
  /**
   * Get the position of the bottom corner of the image.
   */
  vtkGetVector2Macro(Position, float);
  ///@}

protected:
  vtkImageItem();
  ~vtkImageItem() override;

  float Position[2];

  vtkImageData* Image;

  Dimensions ItemDimensions;

  bool MouseOver;
  vtkNew<vtkPen> CachedPen;
  vtkNew<vtkPen> DefaultPen;
  vtkNew<vtkBrush> DefaultBrush;
  vtkNew<vtkBrush> CachedBrush;
  vtkNew<vtkBrush> MouseOverBrush;

private:
  vtkImageItem(const vtkImageItem&) = delete;
  void operator=(const vtkImageItem&) = delete;
};

VTK_ABI_NAMESPACE_END
#endif // vtkImageItem_h
