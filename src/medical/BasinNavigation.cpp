#include "topology/medical/BasinNavigation.hpp"

#include <stdexcept>

namespace topology {
BasinNavigation::BasinNavigation(const BasinPartition &partition)
    : partition_(partition), contacts_(partition.regions.size()), selected_(partition.regions.size()) {
  for (unsigned i = 0; i < partition.contacts.size(); ++i) {
    const auto &edge = partition.contacts[i];
    contacts_.at(edge.a).push_back(i);
    contacts_.at(edge.b).push_back(i);
  }
}
std::optional<unsigned> BasinNavigation::ownerAt(glm::ivec3 p) const {
  if (partition_.constantField || glm::any(glm::lessThan(p, partition_.offset))) return {};
  p -= partition_.offset;
  const auto d = partition_.dimensions;
  if (glm::any(glm::greaterThanEqual(p, d))) return {};
  return partition_.owner.at((std::size_t(p.z) * d.y + p.y) * d.x + p.x);
}
bool BasinNavigation::selectSource(glm::ivec3 p) {
  const auto owner = ownerAt(p);
  if (!owner) return false;
  selectRegion(*owner);
  return true;
}
void BasinNavigation::selectRegion(unsigned region) {
  if (region >= selected_.size()) throw std::out_of_range("Unknown basin");
  for (const auto r : selection_) selected_[r] = 0;
  selection_.assign(1, region);
  selected_[region] = 1;
  dismiss();
}
void BasinNavigation::previewContact(unsigned edge) {
  const auto &e = partition_.contacts.at(edge);
  if (selected(e.a) == selected(e.b)) throw std::invalid_argument("Contact must cross the selection boundary");
  candidate_ = edge;
}
std::optional<unsigned> BasinNavigation::neighbor() const {
  if (!candidate_) return {};
  const auto &e = partition_.contacts.at(*candidate_);
  return selected(e.a) ? e.b : e.a;
}
void BasinNavigation::accept() {
  if (const auto r = neighbor()) {
    selection_.push_back(*r);
    selected_[*r] = 1;
  }
  dismiss();
}
void BasinNavigation::undoAddition() {
  dismiss();
  if (selection_.size() > 1) {
    selected_[selection_.back()] = 0;
    selection_.pop_back();
  }
}
std::optional<int> BasinNavigation::selectionSlice() const {
  if (selection_.empty()) return {};
  if (selection_.size() == 1) return partition_.regions.at(selection_.front()).bestSourceSlice;
  const auto d = partition_.dimensions;
  const auto plane = std::size_t(d.x) * d.y;
  std::vector<unsigned> counts(d.z);
  for (const auto r : selection_) {
    const auto &region = partition_.regions.at(r);
    for (auto j = region.begin; j < region.end; ++j) ++counts.at(partition_.members.at(j) / plane);
  }
  unsigned best = 0;
  for (unsigned i = 1; i < counts.size(); ++i) if (counts[i] > counts[best]) best = i;
  return partition_.offset.z + static_cast<int>(best);
}
} // namespace topology
