// SPDX-FileCopyrightText: Copyright (c) Ken Martin, Will Schroeder, Bill Lorensen
// SPDX-License-Identifier: BSD-3-Clause
/**
 * @class   vtkWebXRUtilities
 * @brief   Header file that contains utility functions for WebXR
 *
 * This class contains inline functions to create matrices from WebXR pose
 *
 * vtkWebXRUtilities
 */

#ifndef vtkWebXRUtilities_h
#define vtkWebXRUtilities_h

#include "vtkEventData.h"
#include "vtkMatrix4x4.h"
#include "vtkWebXR.h"

VTK_ABI_NAMESPACE_BEGIN
class vtkWebXRUtilities : public vtkObject
{
public:
  static vtkWebXRUtilities* New();
  vtkTypeMacro(vtkWebXRUtilities, vtkObject);

  /**
   * Copy data from given WebXR matrix (col major) and transpose it
   */
  static void SetMatrixFromWebXRMatrix(vtkMatrix4x4* result, const double* webXRMatrix);

  static vtkEventDataDeviceInput GetInputFromWebXRButton(WebXRGamepadButtonMapping button);
  static vtkEventDataDevice GetDeviceFromWebXRHand(WebXRHandedness hand);

protected:
  vtkWebXRUtilities() = default;
  ~vtkWebXRUtilities() override = default;

private:
  vtkWebXRUtilities(const vtkWebXRUtilities&) = delete;
  void operator=(const vtkWebXRUtilities&) = delete;
};

//----------------------------------------------------------------------------
// transpose of VTK standard
inline void vtkWebXRUtilities::SetMatrixFromWebXRMatrix(
  vtkMatrix4x4* result, const double* webXRMatrix)
{
  result->SetData(webXRMatrix);
  result->Transpose();
  result->Modified();
}

//------------------------------------------------------------------------------
inline vtkEventDataDeviceInput vtkWebXRUtilities::GetInputFromWebXRButton(
  WebXRGamepadButtonMapping button)
{
  switch (button)
  {
    case WEBXR_BUTTON_PRIMARY_TRIGGER:
    {
      return vtkEventDataDeviceInput::Trigger;
    }
    case WEBXR_BUTTON_PRIMARY_TOUCHPAD:
    {
      return vtkEventDataDeviceInput::TrackPad;
    }
    case WEBXR_BUTTON_PRIMARY_SQUEEZE:
    {
      return vtkEventDataDeviceInput::Grip;
    }
    case WEBXR_BUTTON_PRIMARY_THUMBSTICK:
    {
      return vtkEventDataDeviceInput::Joystick;
    }
    case WEBXR_BUTTON_1:
    case WEBXR_BUTTON_2:
    case WEBXR_BUTTON_3:
    case WEBXR_BUTTON_4:
    {
      return vtkEventDataDeviceInput::Any;
    }
    default:
    {
      return vtkEventDataDeviceInput::Unknown;
    }
  }
}

//------------------------------------------------------------------------------
inline vtkEventDataDevice vtkWebXRUtilities::GetDeviceFromWebXRHand(WebXRHandedness hand)
{
  switch (hand)
  {
    case WEBXR_HANDEDNESS_LEFT:
    {
      return vtkEventDataDevice::LeftController;
    }
    case WEBXR_HANDEDNESS_RIGHT:
    {
      return vtkEventDataDevice::RightController;
    }
    case WEBXR_HANDEDNESS_NONE:
    default:
    {
      return vtkEventDataDevice::Unknown;
    }
  }
}

VTK_ABI_NAMESPACE_END
#endif
// VTK-HeaderTest-Exclude: vtkWebXRUtilities.h
