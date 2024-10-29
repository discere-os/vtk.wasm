## vtkTextProperty: Add VTK_FONT_MEMORY type to load a font from a buffer

VTK can now load a font from a buffer.

It frees us from potential useless operations (such as saving the data in a temporary file beforehand if you load it from a resource), and it's nice to have if you don't want to or can't save files.
