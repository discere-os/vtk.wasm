# Rename array GetSize() method to GetCapacity()

The new `GetCapacity()` method for VTK arrays will be less confusing than
the old `GetSize()` method, which was often incorrectly used by people who
assumed it meant the same thing as `std::vector<T>::size()`.
