#pragma once
#include <algorithm>
#include <cstddef>
#include <memory>
#include <stdexcept>
#include <utility>
#include <vector>

namespace topology::detail {
// Stable indexed storage: growing a multi-gigabyte graph never duplicates its
// existing payload. Only the small table of owning block pointers can move.
template <class T, unsigned Bits = 12> class TrilinearPagedVector {
  static constexpr std::size_t blockSize = std::size_t(1) << Bits;
  using Block = std::unique_ptr<T[]>;
  std::vector<Block> blocks_;
  std::size_t size_ = 0;
  static constexpr std::size_t blockBytes = blockSize*sizeof(T) + sizeof(std::size_t);
  std::size_t needed(std::size_t n) const { return (n + blockSize - 1)/blockSize; }
  std::size_t pointerCapacity(std::size_t n) const {
    return needed(n) > blocks_.capacity() ? std::max(needed(n), 2*blocks_.capacity() + 1) : blocks_.capacity();
  }
public:
  using value_type = T;
  std::size_t size() const { return size_; }
  std::size_t capacity() const { return blocks_.size()*blockSize; }
  std::size_t allocatedBytes() const {
    return blocks_.size()*blockBytes + blocks_.capacity()*sizeof(Block);
  }
  std::size_t additionalBytes(std::size_t n) const {
    if (n <= capacity()) return 0;
    // Include both pointer tables during a table reallocation. Existing data
    // blocks stay in place; array-cookie allowance is included conservatively.
    return (needed(n) - blocks_.size())*blockBytes +
        (needed(n) > blocks_.capacity() ? pointerCapacity(n)*sizeof(Block) : 0);
  }
  void reserve(std::size_t n) {
    if (n <= capacity()) return;
    blocks_.reserve(pointerCapacity(n));
    while (blocks_.size() < needed(n)) blocks_.push_back(std::make_unique<T[]>(blockSize));
  }
  T &operator[](std::size_t i) { return blocks_[i >> Bits][i & (blockSize - 1)]; }
  const T &operator[](std::size_t i) const { return blocks_[i >> Bits][i & (blockSize - 1)]; }
  const T &at(std::size_t i) const {
    if (i >= size_) throw std::out_of_range("Trilinear paged vector index");
    return (*this)[i];
  }
  void assign(std::size_t n, const T &value) {
    reserve(n);
    size_ = n;
    for (std::size_t i = 0; i < n; ++i) (*this)[i] = value;
  }
  void push_back(T value) {
    reserve(size_ + 1);
    (*this)[size_] = std::move(value);
    ++size_;
  }
};
} // namespace topology::detail
