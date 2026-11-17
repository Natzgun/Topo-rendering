#pragma once
#include "topology/medical/ContourBranches.hpp"

namespace topology {
struct TrilinearScaleBias {
  double scale = 1, bias = 0;
  double apply(double value) const;
  // This transform, followed by next: (next.s*this.s, next.s*this.b+next.b).
  TrilinearScaleBias then(TrilinearScaleBias next) const;
};
struct TrilinearTubePoint {
  double value = 0;
  glm::dvec3 positionMm{0};
  double radiusMm = 0, replacement = 0;
};
// VII.B table indexed by scalar value, not by path length or voxel ID.
// Points are strictly increasing in value, even for a minimum cancellation.
struct TrilinearCancellationTube {
  unsigned zone = 0;
  double sigma = 2;
  std::vector<TrilinearTubePoint> points;
};
struct TrilinearCancellationOperation {
  unsigned branch = 0;
  // Applied about the saddle by the constructor of a cancellation, and to all
  // descendants. scale=0 is explicit flattening, NOT a smooth tube.
  TrilinearScaleBias transform;
  // Tables are in the POST-transform scalar system of this operation.
  // At most one child tube and one parent tube for this pair.
  std::vector<TrilinearCancellationTube> tubes;
};
struct TrilinearCancellationSample {
  double value = 0, blend = 0;
  int tube = -1;
};
// Numerical reference for VII.B. This evaluates supplied geometric tables;
// it does not claim to construct IV's steepest paths or certify their topology.
// Borrowed hierarchy must outlive this state. Rebuilding it requires new state.
class TrilinearCancellation {
public:
  explicit TrilinearCancellation(const ContourBranches &hierarchy);
  const ContourBranches &hierarchy() const { return *hierarchy_; }
  const std::vector<TrilinearCancellationOperation> &operations() const { return operations_; }
  const std::vector<TrilinearScaleBias> &transforms() const { return transforms_; }
  const std::vector<TrilinearCancellationTube> &tubes() const { return tubes_; }
  void append(TrilinearCancellationOperation operation);
  bool undo(); // Recompile from canonical operations, never divide by a scale.
  TrilinearCancellationSample sample(unsigned zone, glm::dvec3 positionMm,
                                    double originalHu) const;

private:
  const ContourBranches *hierarchy_;
  std::vector<unsigned> parentFirst_;
  std::vector<TrilinearCancellationOperation> operations_;
  std::vector<TrilinearScaleBias> transforms_;
  std::vector<TrilinearCancellationTube> tubes_;
  std::vector<std::vector<unsigned>> zoneTubes_;
  void rebuild(const std::vector<TrilinearCancellationOperation> &operations);
};
} // namespace topology
