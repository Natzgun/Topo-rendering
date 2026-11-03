#pragma once
#include <cstddef>
#include <functional>
#include <stdexcept>

namespace topology {
enum class TrilinearBuildStage { Cells, Order, Join, Split, Combine, Ownership, Measures,
                                CacheKey, CacheRead, CacheWrite };
struct TrilinearBuildProgress {
  TrilinearBuildStage stage;
  std::size_t completed, total;
};
struct TrilinearBuildCancelled : std::runtime_error {
  TrilinearBuildCancelled() : std::runtime_error("Trilinear construction cancelled") {}
};
struct TrilinearKernelProfile {
  std::size_t cells = 0, interiorCells = 0;
  double filterWorkerSeconds = 0, kernelWorkerSeconds = 0;
  double prepareWallSeconds = 0, coordinatorWallSeconds = 0;
};
struct TrilinearBuildOptions {
  // Bounds on allocated graph containers, not a claim about whole-process RSS.
  std::size_t maxGraphBytes = std::size_t(8)*1024*1024*1024;
  std::size_t maxSweepBytes = std::size_t(16)*1024*1024*1024;
  // Combined live graph plus sweep/result containers; source and bigint heap
  // allocations are still separate from this logical container limit.
  std::size_t maxWorkingBytes = std::size_t(16)*1024*1024*1024;
  // Zero selects at most eight hardware threads. Only independent local kernels
  // run concurrently; callbacks and global event insertion remain serialized.
  unsigned kernelThreads = 0;
  std::function<bool()> cancelled;
  std::function<void(TrilinearBuildProgress)> progress;
  // Optional per-batch cumulative profile, dispatched only on the coordinator.
  // Worker-seconds sum across threads; do not compare them to wall time directly.
  std::function<void(TrilinearKernelProfile)> kernelProfile;
  void checkpoint(TrilinearBuildStage stage, std::size_t completed, std::size_t total) const {
    if (cancelled && cancelled()) throw TrilinearBuildCancelled();
    if (progress) progress({stage, completed, total});
  }
};
} // namespace topology
