#pragma once
#include "topology/medical/BasinPartition.hpp"

namespace topology {

// A selection and a provisional addition on one immutable partition.
class BasinNavigation {
public:
  explicit BasinNavigation(const BasinPartition &partition);
  bool selectSource(glm::ivec3 sample);
  void selectRegion(unsigned region);
  void previewContact(unsigned edge);
  void dismiss() { candidate_.reset(); }
  void accept();
  void undoAddition();
  std::optional<int> selectionSlice() const;
  bool selected(unsigned region) const { return selected_.at(region) != 0; }
  const std::vector<unsigned> &selection() const { return selection_; }
  const std::vector<unsigned> &contacts(unsigned region) const { return contacts_.at(region); }
  std::optional<unsigned> candidate() const { return candidate_; }
  std::optional<unsigned> neighbor() const;
  std::optional<unsigned> ownerAt(glm::ivec3 source) const;
private:
  const BasinPartition &partition_;
  std::vector<std::vector<unsigned>> contacts_;
  std::vector<unsigned> selection_;
  std::vector<uint8_t> selected_;
  std::optional<unsigned> candidate_;
};

} // namespace topology
