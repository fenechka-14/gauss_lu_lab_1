template<typename T>
void DynamicArray<T>::ensureCapacity(int newCapacity) {
    if (newCapacity <= capacity) return;
    T* newData = new T[newCapacity];
    for (int i = 0; i < size; ++i) newData[i] = data[i];
    delete[] data;
    data = newData;
    capacity = newCapacity;
}

template<typename T>
DynamicArray<T>::DynamicArray() : data(nullptr), size(0), capacity(0) {}

template<typename T>
DynamicArray<T>::DynamicArray(int sz) : size(sz), capacity(sz) {
    data = new T[capacity];
}

template<typename T>
DynamicArray<T>::DynamicArray(T* items, int count) : size(count), capacity(count) {
    data = new T[capacity];
    for (int i = 0; i < count; ++i) data[i] = items[i];
}

template<typename T>
DynamicArray<T>::DynamicArray(const DynamicArray<T>& other)
    : size(other.size), capacity(other.capacity) {
    data = new T[capacity];
    for (int i = 0; i < size; ++i) data[i] = other.data[i];
}

template<typename T>
DynamicArray<T>::~DynamicArray() {
    delete[] data;
}

template<typename T>
T DynamicArray<T>::Get(int index) const {
    if (index < 0 || index >= size) throw std::out_of_range("Index out of range");
    return data[index];
}

template<typename T>
void DynamicArray<T>::Set(int index, const T& value) {
    if (index < 0 || index >= size) throw std::out_of_range("Index out of range");
    data[index] = value;
}

template<typename T>
int DynamicArray<T>::GetSize() const {
    return size;
}

template<typename T>
void DynamicArray<T>::Resize(int newSize) {
    if (newSize == size) return;
    ensureCapacity(newSize);
    if (newSize > size) {
        for (int i = size; i < newSize; ++i) data[i] = T();
    }
    size = newSize;
}

template<typename T>
T& DynamicArray<T>::operator[](int index) {
    if (index < 0 || index >= size) throw std::out_of_range("Index out of range");
    return data[index];
}

template<typename T>
const T& DynamicArray<T>::operator[](int index) const {
    if (index < 0 || index >= size) throw std::out_of_range("Index out of range");
    return data[index];
}

template<typename T>
DynamicArray<T>& DynamicArray<T>::operator=(const DynamicArray<T>& other) {
    if (this != &other) {
        delete[] data;
        size = other.size;
        capacity = other.capacity;
        data = new T[capacity];
        for (int i = 0; i < size; ++i) data[i] = other.data[i];
    }
    return *this;
}
