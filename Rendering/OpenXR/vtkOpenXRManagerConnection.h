// SPDX-FileCopyrightText: Copyright (c) Ken Martin, Will Schroeder, Bill Lorensen
// SPDX-License-Identifier: BSD-3-Clause
/**
 * @class   vtkOpenXRManagerConnection

 * @brief   OpenXR manager connection no-op implementation
 *
 * Base class defining the connection strategy used by vtkOpenXRManager.
 * It does not perform any operation and will result in vtkOpenXRManager
 * initializing a regular Xr session without any connection.
 *
 * @sa
 * vtkOpenXRManager
 */

#ifndef vtkOpenXRManagerConnection_h
#define vtkOpenXRManagerConnection_h

#include "vtkDeprecation.h" // For VTK_DEPRECATED_IN_9_6_0
#include "vtkObject.h"
#include "vtkRenderingOpenXRModule.h" // For export macro

#include "vtkOpenXR.h" // For XrEventDataBuffer

namespace vtk::detail
{
VTK_ABI_NAMESPACE_BEGIN
class vtkOpenXRManager;
VTK_ABI_NAMESPACE_END
}

VTK_ABI_NAMESPACE_BEGIN
class VTKRENDERINGOPENXR_EXPORT vtkOpenXRManagerConnection : public vtkObject
{
public:
  static vtkOpenXRManagerConnection* New();
  vtkTypeMacro(vtkOpenXRManagerConnection, vtkObject);

  /**
   * Function called by vtkOpenXRManager before OpenXR initialization
   */
  virtual bool Initialize() { return true; }

  /**
   * Function called by vtkOpenXRManager after OpenXR initialization
   */
  virtual bool EndInitialize() { return true; }

  VTK_DEPRECATED_IN_9_6_0("vtkOpenXRManagerConnection::ConnectToRemote is deprecated")
  virtual bool ConnectToRemote(XrInstance vtkNotUsed(instance), XrSystemId vtkNotUsed(id))
  {
    return true;
  }

  /**
   * Return the OpenXR extension name that corresponds to this connection strategy.
   */
  virtual const char* GetExtensionName() { return ""; }

  /**
   * Handle Xr events specific to this connection strategy
   */
  VTK_DEPRECATED_IN_9_6_0("vtkOpenXRManagerRemoteConnection::HandleXrEvent is deprecated")
  virtual bool HandleXrEvent(const XrEventDataBuffer& vtkNotUsed(eventData)) { return false; }

  ///@{
  /**
   * Specify the address to connect to.
   */
  void SetIPAddress(std::string ip) { this->IPAddress = std::move(ip); }
  std::string const& GetIPAddress() const { return this->IPAddress; }
  ///@}

protected:
  vtkOpenXRManagerConnection() = default;
  ~vtkOpenXRManagerConnection() override = default;

  // IP Address to connect to
  std::string IPAddress;

  virtual bool ConnectToRemote(vtk::detail::vtkOpenXRManager& vtkNotUsed(manager)) { return true; }

  friend class vtk::detail::vtkOpenXRManager; // for vtkOpenXRManager::Initialize

private:
  vtkOpenXRManagerConnection(const vtkOpenXRManagerConnection&) = delete;
  void operator=(const vtkOpenXRManagerConnection&) = delete;
};

VTK_ABI_NAMESPACE_END
#endif
