#ifndef DATASTRUCTS_H
#define DATASTRUCTS_H

#include <vector>
#include <algorithm>
#include <stdexcept>
#include <cstddef>

template <class T>
class DataStruct {
public:
    DataStruct() = default;
    explicit DataStruct(std::size_t n) : data_(n, T{}) {}

    void setSize(std::size_t n) { data_.assign(n, T{}); }
    std::size_t getSize() const { return data_.size(); }

    T* getData() { return data_.data(); }
    const T* getData() const { return data_.data(); }

    T& operator[](std::size_t i) { return data_.at(i); }
    const T& operator[](std::size_t i) const { return data_.at(i); }

    void fill(T value) { std::fill(data_.begin(), data_.end(), value); }

private:
    std::vector<T> data_;
};

#endif // DATASTRUCTS_H
