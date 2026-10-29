#pragma once
#include <cstddef>
#include <functional>
#include <stdexcept>

namespace topology {
enum class TrilinearBuildStage { Cells, Order, Join, Split, Combine, Ownership, Measures };
struct TrilinearBuildProgress {
  TrilinearBuildStage stage;
  std::size_t completed, total;
};
struct TrilinearBuildCancelled : std::runtime_error {
  TrilinearBuildCancelled() : std::runtime_error("Trilinear construction cancelled") {}
};
struct TrilinearBuildOptions {
  // Bounds on allocated graph containers, not a claim about whole-process RSS.
  std::size_t maxGraphBytes = std::size_t(8)*1024*1024*1024;
  std::size_t maxSweepBytes = std::size_t(16)*1024*1024*1024;
  std::function<bool()> cancelled;
  std::function<void(TrilinearBuildProgress)> progress;
  void checkpoint(TrilinearBuildStage stage, std::size_t completed, std::size_t total) const {
    if (cancelled && cancelled()) throw TrilinearBuildCancelled();
    if (progress) progress({stage, completed, total});
  }
};
} // namespace topology
