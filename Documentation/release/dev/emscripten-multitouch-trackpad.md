## Multitouch trackpad support in Emscripten WebAssembly

### Introduction

Web browsers transfer data from mouse wheel events and multitouch trackpad gesture events via the [`wheel` event type](https://www.w3.org/TR/uievents/#event-type-wheel).
This `wheel` event type does not provide data to identify the type of device (a multitouch trackpad or an actual mouse wheel) that triggered these events.
Values for both mouse wheel scroll and multitouch trackpad vertical pan events are encoded in the `deltaY` property:
- Mouse wheel scrolls produce `deltaY` values that are constant (either positive or negative depending on the direction of the wheel), but this constant value changes across web browsers (102 for Firefox, 100 for browsers using the Blink engine like Chrome, Chromium, Edge, Electron) and when using VNC.
- Multitouch trackpad vertical pan events produce `deltaY` values that are variable.
Multitouch trackpads also produce horizontal pan events encoded in `deltaX` values and pinch-to-zoom events encoded also in the `deltaY` property when the `ctrlKey` property is `true`.

Note: Safari on macOS that has its own proprietary [GestureEvents](https://developer.mozilla.org/en-US/docs/Web/API/GestureEvent) implementation that is not covered by this contribution.

Please find more information on multitouch trackpad gesture support in web applications in this [presentation](https://patrickhlauke.github.io/getting-touchy-presentation/#66) ([source](https://github.com/patrickhlauke/getting-touchy-presentation)).

### Contributions

[Christian Frisson](https://frisson.re) contributed multitouch trackpad support in Emscripten WebAssembly while at [Ansys](https://www.ansys.com).

Here is a summary of the code changes:

- [Rendering/UI/vtkWebAssemblyRenderWindowInteractor.h](../../../Rendering/UI/vtkWebAssemblyRenderWindowInteractor.h)
  - Added methods to activate multitouch trackpad support.
  - Added method to set and get mouse wheel deltaY step.
  - Added methods to get mouse wheel deltaX and deltaY.
- [Rendering/UI/vtkWebAssemblyRenderWindowInteractor.cxx](../../../Rendering/UI/vtkWebAssemblyRenderWindowInteractor.cxx)
  - Updated `ProcessEvent` `EMSCRIPTEN_EVENT_WHEEL` to:
    - Parse `ctrlKey` and `deltaX` and `deltaY` from Emscripten events
    - Compare `deltaY` vs (default/custom) mouse wheel `deltaY` step
    - Map the input events to VTK events
      1. Pinch gestures with multitouch trackpads (with `ctrlKey` `true` as wheel event parameter) to `vtkCommand::PinchEvent`.
      2. Pan gestures with multitouch trackpads to `vtkCommand::PanEvent`.
      3. Actual mouse wheel event to initial `vtkCommand::MouseWheelForwardEvent` and `vtkCommand::MouseWheelBackwardEvent`.
- [Examples/Emscripten/Cxx/MultiTouchTrackpad](../../../Examples/Emscripten/Cxx/MultiTouchTrackpad/README.md)
  - Forked from [Examples/Emscripten/Cxx/Cone](../../../Examples/Emscripten/Cxx/Cone/README.md).
  - Added call to `SetMultitouchTrackpadSupport` from `vtkWebAssemblyRenderWindowInteractor`.
