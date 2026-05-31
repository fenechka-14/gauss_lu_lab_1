#ifndef DYNAMIC_ARRAY_H
#define DYNAMIC_ARRAY_H

#include <stdexcept>

template<typename T>
class DynamicArray {
private:
    T* data;
    int size;
    int capacity;

    void ensureCapacity(int newCapacity);

public:
    DynamicArray();
    DynamicArray(int size);
    DynamicArray(T* items, int count);
    DynamicArray(const DynamicArray<T>& other);
    ~DynamicArray();

    T Get(int index) const;
    void Set(int index, const T& value);
    int GetSize() const;
    void Resize(int newSize);

    T& operator[](int index);
    const T& operator[](int index) const;
    DynamicArray<T>& operator=(const DynamicArray<T>& other);
};

#include "DynamicArray.tpp"
#endif