# Changelog Entry

## Feature: OBJ Importer Progress Reporting
- Added progress reporting for the OBJ Importer.
- Changes occured in the ReadData() function inside the IO/Import/vtkImporter.cxx
- Progress reports updates on parsing and reading the file and also progress on binding and rendering.
- This was implemented to improve feedback to users during file import.
