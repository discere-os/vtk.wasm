# Removed MakeCurrent() call in RemoveViewProp()

RemoveViewProp() used to call MakeCurrent() and thus change the current OpenGL context. This behaviour wasn't documented and it didn't change the context back when it returned. Also, inconsistently, RemoveAllViewProps() didn't have this behaviour at all.

So, in VTK 9.5, the call to MakeCurrent() was removed as it seemed both unnecessary and undesirable. Months later, it was discovered that this regressed behaviour in several applications. It was thus restored in VTK 9.5.1.

With the root issues more completely addressed since, the call to MakeCurrent() is again removed.

If this causes regressions in your application, look for cases where ReleaseGraphicsResources() is missing a use of vtkOpenGLResourceFreeCallback.
