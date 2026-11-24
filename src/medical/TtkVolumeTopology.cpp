#include "topology/medical/VolumeTopology.hpp"
#include "topology/medical/BasinPartition.hpp"
#ifdef TOPOLOGY_HAVE_TTK_BASINS
#include <ttkMorseSmaleComplex.h>
#include <ttkTopologicalSimplificationByPersistence.h>
#include <ttkMacros.h>
#endif
#include <BaseClass.h>
#include <ttkMergeTree.h>
#include <ttkReebGraph.h>
#include <vtkCellData.h>
#include <vtkFloatArray.h>
#include <vtkImageData.h>
#include <vtkNew.h>
#include <vtkPointData.h>
#include <vtkUnstructuredGrid.h>
#include <algorithm>
#include <cmath>
#include <limits>
#include <mutex>
#include <numeric>
#include <tuple>
#include <type_traits>
#include <stdexcept>
#include <unordered_map>

namespace topology {
namespace {
constexpr char scalarName[] = "AnalysisScalar";

class TtkThreadScope {
  static std::mutex mutex_;
  std::lock_guard<std::mutex> lock_{mutex_};
  const int previous_ = ttk::globalThreadNumber_;
public:
  TtkThreadScope() {
    // FTR's scalar helpers inherit this default, not the wrapper setting.
    // A small grid otherwise produces a zero OpenMP chunk and can hang.
    ttk::globalThreadNumber_ = 1;
  }
  ~TtkThreadScope() { ttk::globalThreadNumber_ = previous_; }
};
std::mutex TtkThreadScope::mutex_;

void require(bool ok, const char *message) {
  if (!ok) throw std::runtime_error(message);
}

vtkDataArray &array(vtkFieldData *data, const char *name, vtkIdType count) {
  auto *values = data->GetArray(name);
  require(values && values->GetNumberOfComponents() == 1 &&
              values->GetNumberOfTuples() == count,
          "Unexpected TTK output array shape");
  return *values;
}

template <class Filter>
Graph compute(const OrganVolume &volume, Filter &filter, const char *arcIdName,
              double threshold = 0, bool descending = false) {
  // Index coordinates make the output skeleton's endpoint coordinates exact
  // crop indices. The renderer keeps the original voxelToPatient transform.
  vtkNew<vtkImageData> image;
  require(volume.dimensions.x > 0 && volume.dimensions.y > 0 && volume.dimensions.z > 0,
          "Invalid dimensions for TTK analysis");
  image->SetDimensions(volume.dimensions.x, volume.dimensions.y, volume.dimensions.z);
  const auto count = image->GetNumberOfPoints();
  require(count > 1 && std::uint64_t(count) <=
              std::uint64_t(std::numeric_limits<ttk::SimplexId>::max()) &&
              std::uint64_t(count) == volume.scalar.size() &&
              volume.scalar.size() == volume.mask.size() &&
              volume.count == volume.mask.size() &&
              std::all_of(volume.mask.begin(), volume.mask.end(), [](auto m) { return m != 0; }) &&
              std::all_of(volume.scalar.begin(), volume.scalar.end(), [](auto f) { return std::isfinite(f); }),
          "TTK requires a finite, filled rectangular analysis grid with at least two samples");
  vtkNew<vtkFloatArray> scalars;
  scalars->SetName(scalarName);
  scalars->SetNumberOfValues(count);
  std::copy(volume.scalar.begin(), volume.scalar.end(), scalars->GetPointer(0));
  image->GetPointData()->SetScalars(scalars);

  vtkImageData *input = image;
#ifdef TOPOLOGY_HAVE_TTK_BASINS
  vtkNew<ttkTopologicalSimplificationByPersistence> simplify;
  vtkNew<ttkSimplexIdTypeArray> order;
  if constexpr (std::is_same_v<Filter, ttkMergeTree>) {
    if (threshold > 0) {
      std::vector<ttk::SimplexId> sorted(count);
      std::iota(sorted.begin(), sorted.end(), ttk::SimplexId(0));
      std::sort(sorted.begin(), sorted.end(), [&](auto a, auto b) {
        return std::tie(volume.scalar[a], a) < std::tie(volume.scalar[b], b);
      });
      constexpr char orderName[] = "AnalysisScalar_Order";
      order->SetName(orderName);
      order->SetNumberOfValues(count);
      for (vtkIdType i = 0; i < count; ++i) order->SetValue(sorted[i], i);
      image->GetPointData()->AddArray(order);
      simplify->SetInputData(image);
      simplify->SetInputArrayToProcess(0, 0, 0, vtkDataObject::FIELD_ASSOCIATION_POINTS, scalarName);
      simplify->SetUseAllCores(false);
      simplify->SetThreadNumber(1);
      simplify->SetDebugLevel(0);
      simplify->SetComputePerturbation(false);
      simplify->SetThresholdIsAbsolute(true);
      simplify->SetPersistenceThreshold(threshold);
      using Pair = ttk::lts::LocalizedTopologicalSimplification::PAIR_TYPE;
      simplify->SetPairType(descending ? Pair::MAXIMUM_SADDLE : Pair::MINIMUM_SADDLE);
      simplify->Update();
      input = vtkImageData::SafeDownCast(simplify->GetOutputDataObject(0));
      require(input && input->GetNumberOfPoints() == count, "Invalid simplified tree grid");
      auto &outOrder = array(input->GetPointData(), orderName, count);
      require(ttkSimplexIdTypeArray::SafeDownCast(&outOrder) && &outOrder != order.GetPointer(),
              "TTK tree simplification did not return a new integer order");
      filter.SetForceInputOffsetScalarField(true);
      filter.SetInputArrayToProcess(1, 0, 0, vtkDataObject::FIELD_ASSOCIATION_POINTS, orderName);
    }
  }
#else
  (void)descending;
  require(threshold == 0, "PL tree simplification is unavailable in this build");
#endif
  auto &fieldValues = array(input->GetPointData(), scalarName, count);
  filter.SetInputData(input);
  filter.SetInputArrayToProcess(0, 0, 0, vtkDataObject::FIELD_ASSOCIATION_POINTS, scalarName);
  filter.SetWithSegmentation(true);
  filter.SetThreadNumber(1);
  filter.SetUseAllCores(false);
  filter.SetDebugLevel(0);
  filter.Update();
  auto *nodes = vtkUnstructuredGrid::SafeDownCast(filter.GetOutputDataObject(0));
  auto *arcs = vtkUnstructuredGrid::SafeDownCast(filter.GetOutputDataObject(1));
  auto *regions = vtkImageData::SafeDownCast(filter.GetOutputDataObject(2));
  require(nodes && nodes->GetNumberOfPoints() && arcs && regions &&
              regions->GetNumberOfPoints() == count,
          "TTK did not return a tree/graph and a matching segmentation grid");

  Graph graph;
  std::unordered_map<unsigned, unsigned> critical;
  auto &vertices = array(nodes->GetPointData(), "VertexId", nodes->GetNumberOfPoints());
  for (vtkIdType i = 0; i < nodes->GetNumberOfPoints(); ++i) {
    const double id = vertices.GetTuple1(i);
    require(id >= 0 && id < count && id == std::floor(id), "Invalid TTK critical vertex");
    const unsigned sample = static_cast<unsigned>(id);
    require(critical.emplace(sample, graph.nodes.size()).second, "Duplicate TTK critical vertex");
    const float f = static_cast<float>(fieldValues.GetTuple1(sample));
    require(std::isfinite(f), "Nonfinite tree value at a critical point");
    graph.nodes.push_back({{0, f}, "Critical point", -1, f, f, {sample}});
  }

  // A degree-two display node makes each superarc selectable by the same
  // region tools as Mapper, even when two superarcs share both endpoints.
  const auto endpoint = [&](vtkIdType point) {
    double xyz[3];
    arcs->GetPoint(point, xyz);
    glm::ivec3 p;
    for (int axis = 0; axis < 3; ++axis) {
      require(xyz[axis] >= 0 && xyz[axis] < volume.dimensions[axis] &&
                  xyz[axis] == std::floor(xyz[axis]), "Invalid TTK arc endpoint");
      p[axis] = static_cast<int>(xyz[axis]);
    }
    const auto found = critical.find(volume.index(p));
    require(found != critical.end(), "TTK arc endpoint is not a critical point");
    return found->second;
  };
  auto &arcIds = array(arcs->GetCellData(), arcIdName, arcs->GetNumberOfCells());
  std::unordered_map<double, unsigned> arcNodes;
  for (vtkIdType i = 0; i < arcs->GetNumberOfCells(); ++i) {
    vtkIdType size = 0;
    const vtkIdType *points = nullptr;
    arcs->GetCellPoints(i, size, points);
    require(size == 2, "TTK arc skeleton must be unsampled");
    unsigned from = endpoint(points[0]), to = endpoint(points[1]);
    if (graph.nodes[from].position.y > graph.nodes[to].position.y) std::swap(from, to);
    const float a = graph.nodes[from].position.y, b = graph.nodes[to].position.y;
    const unsigned id = graph.nodes.size();
    require(arcNodes.emplace(arcIds.GetTuple1(i), id).second, "Duplicate TTK superarc ID");
    graph.nodes.push_back({{0, .5f*a + .5f*b}, "Superarc region",
                           GraphNode::superarcRegionInterval, a, b, {}});
    graph.edges.push_back({from, id, {}});
    graph.edges.push_back({id, to, {}});
  }
  auto &owners = array(regions->GetPointData(), arcIdName, count);
  for (vtkIdType i = 0; i < count; ++i) {
    // Critical vertices have their own selection; TTK may additionally assign
    // them to an incident arc depending on the filter.
    if (critical.count(static_cast<unsigned>(i))) continue;
    const auto owner = arcNodes.find(owners.GetTuple1(i));
    require(owner != arcNodes.end(), "TTK segmentation references an unknown superarc");
    graph.nodes[owner->second].members.push_back(static_cast<unsigned>(i));
  }
  return graph;
}
} // namespace

Graph volumeMergeTree(const OrganVolume &volume, bool descending, double threshold) {
  require(std::isfinite(threshold) && threshold >= 0, "Expected a finite nonnegative PL persistence threshold");
  const TtkThreadScope threads;
  vtkNew<ttkMergeTree> filter;
  filter->SetTreeType(descending ? ttk::ftm::TreeType::Split : ttk::ftm::TreeType::Join);
  filter->SetSuperArcSamplingLevel(0);
  return compute(volume, *filter, "SegmentationId", threshold, descending);
}

Graph volumeContourTreePL(const OrganVolume &volume) {
  const TtkThreadScope threads;
  vtkNew<ttkMergeTree> filter;
  filter->SetTreeType(ttk::ftm::TreeType::Contour);
  filter->SetSuperArcSamplingLevel(0);
  return compute(volume, *filter, "SegmentationId");
}

Graph volumeReebGraph(const OrganVolume &volume) {
  const TtkThreadScope threads;
  vtkNew<ttkReebGraph> filter;
  filter->SetSampling(0);
  return compute(volume, *filter, "ArcId");
}

bool basinBackendAvailable() {
#ifdef TOPOLOGY_HAVE_TTK_BASINS
  return true;
#else
  return false;
#endif
}

BasinPartition minimumBasins(const OrganVolume &volume, double q) {
#ifndef TOPOLOGY_HAVE_TTK_BASINS
  (void)volume; (void)q;
  throw std::runtime_error("TTK basin backend unavailable: requires MorseSmaleComplex and simplification modules");
#else
  require(std::isfinite(q) && q >= 0 && q <= 1, "Invalid basin percentile fraction");
  require(glm::all(glm::greaterThanEqual(volume.dimensions, glm::ivec3(2))), "Basins require a 3D ROI");
  vtkNew<vtkImageData> image;
  image->SetDimensions(volume.dimensions.x, volume.dimensions.y, volume.dimensions.z);
  const auto n = image->GetNumberOfPoints();
  require(n > 0 && std::uint64_t(n) <= std::uint64_t(std::numeric_limits<ttk::SimplexId>::max()) &&
              std::uint64_t(n) == volume.count && volume.scalar.size() == volume.count &&
              volume.sourceIds.size() == volume.count && volume.mask.size() == volume.count &&
              std::is_sorted(volume.sourceIds.begin(), volume.sourceIds.end()) &&
              std::adjacent_find(volume.sourceIds.begin(), volume.sourceIds.end()) == volume.sourceIds.end() &&
              std::all_of(volume.mask.begin(), volume.mask.end(), [](auto m) { return m == 1; }) &&
              std::all_of(volume.scalar.begin(), volume.scalar.end(), [](auto f) { return std::isfinite(f); }),
          "Basins require a finite rectangular grid with ordered, unique source IDs");
  BasinPartition result;
  result.dimensions = volume.dimensions;
  result.offset = volume.offset;
  result.q = q;
  const glm::dmat3 A(volume.voxelToPatient);
  const auto voxelMm3 = std::abs(glm::determinant(A));
  require(std::isfinite(voxelMm3) && voxelMm3 > 0, "Invalid basin grid affine");
  const double area[]{glm::length(glm::cross(A[1], A[2])), glm::length(glm::cross(A[0], A[2])),
                      glm::length(glm::cross(A[0], A[1]))};
  std::vector<unsigned> sorted(volume.count);
  std::iota(sorted.begin(), sorted.end(), 0u);
  std::sort(sorted.begin(), sorted.end(), [&](unsigned a, unsigned b) {
    return std::tie(volume.scalar[a], volume.sourceIds[a]) < std::tie(volume.scalar[b], volume.sourceIds[b]);
  });
  const auto percentile = [&](unsigned p) { return double(volume.scalar[sorted[(std::uint64_t(n) * p + 99) / 100 - 1]]); };
  const auto range = percentile(95) - percentile(5);
  result.threshold = q * range;
  result.zeroPercentileRange = range == 0;
  result.constantField = volume.scalar[sorted.front()] == volume.scalar[sorted.back()];
  if (result.constantField) return result;
  constexpr auto orderName = "AnalysisScalar_Order";
  vtkNew<vtkFloatArray> field;
  field->SetName(scalarName);
  field->SetNumberOfValues(n);
  std::copy(volume.scalar.begin(), volume.scalar.end(), field->GetPointer(0));
  vtkNew<ttkSimplexIdTypeArray> order;
  order->SetName(orderName);
  order->SetNumberOfValues(n);
  for (vtkIdType rank = 0; rank < n; ++rank) order->SetValue(sorted[rank], rank);
  image->GetPointData()->SetScalars(field);
  image->GetPointData()->AddArray(order);
  std::vector<unsigned>().swap(sorted);

  const TtkThreadScope threads;
  const auto configure = [](auto &filter) {
    filter.SetInputArrayToProcess(0, 0, 0, vtkDataObject::FIELD_ASSOCIATION_POINTS, scalarName);
    filter.SetUseAllCores(false);
    filter.SetThreadNumber(1);
    filter.SetDebugLevel(0);
  };
  vtkNew<ttkTopologicalSimplificationByPersistence> simplify;
  vtkImageData *input = image;
  if (result.threshold > 0) {
    configure(*simplify);
    simplify->SetInputData(image);
    simplify->SetComputePerturbation(false);
    simplify->SetThresholdIsAbsolute(true);
    simplify->SetPersistenceThreshold(result.threshold);
    simplify->SetPairType(ttk::lts::LocalizedTopologicalSimplification::PAIR_TYPE::MINIMUM_SADDLE);
    simplify->Update();
    input = vtkImageData::SafeDownCast(simplify->GetOutputDataObject(0));
    require(input && input->GetNumberOfPoints() == n, "Invalid TTK simplification output grid");
    auto &outOrder = array(input->GetPointData(), orderName, n);
    require(ttkSimplexIdTypeArray::SafeDownCast(&outOrder) && &outOrder != order.GetPointer(),
            "TTK simplifier did not return a new integer order");
  }
  auto &relief = array(input->GetPointData(), scalarName, n);
  vtkNew<ttkMorseSmaleComplex> morse;
  configure(*morse);
  morse->SetInputData(input);
  morse->SetForceInputOffsetScalarField(true);
  morse->SetInputArrayToProcess(1, 0, 0, vtkDataObject::FIELD_ASSOCIATION_POINTS, orderName);
  morse->SetComputeCriticalPoints(true);
  morse->SetComputeDescendingSegmentation(true);
  morse->SetComputeAscendingSegmentation(false);
  morse->SetComputeFinalSegmentation(false);
  morse->SetComputeAscendingSeparatrices1(false);
  morse->SetComputeDescendingSeparatrices1(false);
  morse->SetComputeAscendingSeparatrices2(false);
  morse->SetComputeDescendingSeparatrices2(false);
  morse->SetComputeSaddleConnectors(false);
  morse->Update();
  auto *grid = vtkImageData::SafeDownCast(morse->GetOutputDataObject(3));
  auto *critical = vtkDataSet::SafeDownCast(morse->GetOutputDataObject(0));
  require(grid && grid->GetNumberOfPoints() == n && critical && critical->GetNumberOfPoints() > 0,
          "TTK did not return a basin partition and critical points");
  auto &labels = array(grid->GetPointData(), ttk::MorseSmaleDescendingName, n);
  auto *rawOwners = ttkSimplexIdTypeArray::SafeDownCast(&labels);
  require(rawOwners, "TTK basin labels must be an integer point array");
  const auto nCritical = critical->GetNumberOfPoints();
  auto &dimensions = array(critical->GetPointData(), ttk::MorseSmaleCellDimensionName, nCritical);
  auto &cellIds = array(critical->GetPointData(), ttk::MorseSmaleCellIdName, nCritical);
  std::vector<unsigned> minima;
  for (vtkIdType i = 0; i < nCritical; ++i) if (dimensions.GetTuple1(i) == 0) {
    const auto v = cellIds.GetTuple1(i);
    require(v >= 0 && v < n && std::floor(v) == v, "Invalid basin minimum vertex");
    minima.push_back(static_cast<unsigned>(v));
  }
  std::sort(minima.begin(), minima.end());
  require(!minima.empty(), "No basin minima");
  constexpr auto missing = std::numeric_limits<unsigned>::max();
  std::vector<unsigned> labelToRegion(minima.size(), missing), counts(minima.size(), 0u);
  const auto owner = [&](unsigned v) {
    const auto id = rawOwners->GetValue(v);
    require(id >= 0 && std::uint64_t(id) < minima.size(), "TTK returned an unowned sample or invalid basin label");
    return unsigned(id);
  };
  for (unsigned r = 0; r < minima.size(); ++r) {
    const auto label = owner(minima[r]);
    require(labelToRegion[label] == missing, "A basin has multiple destination minima");
    labelToRegion[label] = r;
  }
  result.owner.resize(n);
  for (unsigned i = 0; i < n; ++i) {
    const auto r = labelToRegion[owner(i)];
    result.owner[i] = r;
    ++counts[r];
  }
  unsigned start = 0;
  for (unsigned r = 0; r < minima.size(); ++r) {
    const auto minimum = minima[r];
    result.regions.push_back({volume.sourceIds[minimum], float(relief.GetTuple1(minimum)),
                              start, start + counts[r], 0, voxelMm3 * counts[r]});
    start += counts[r];
    counts[r] = result.regions.back().begin;
  }
  result.members.resize(n);
  const unsigned plane = unsigned(volume.dimensions.x) * volume.dimensions.y;
  const auto slice = [&](unsigned v) { return volume.offset.z + int(v / plane); };
  // Aggregate contacts in one pass. Pack the two dense IDs (never source IDs).
  std::unordered_map<std::uint64_t, unsigned> contacts;
  std::vector<std::unordered_map<int, std::uint64_t>> bySlice;
  for (unsigned i = 0; i < n; ++i) {
    const auto r = result.owner[i];
    result.members[counts[r]++] = i;
    const auto p = volume.coordinates(i);
    for (int axis = 0; axis < 3; ++axis) {
      auto next = p;
      if (++next[axis] == volume.dimensions[axis]) continue;
      const auto j = volume.index(next), neighbor = result.owner[j];
      if (r == neighbor) continue;
      const auto [a, b] = std::minmax(r, neighbor);
      const auto [it, inserted] = contacts.emplace((std::uint64_t(a) << 32) | b, result.contacts.size());
      if (inserted) {
        result.contacts.push_back({a, b, 0, 0, {}});
        bySlice.emplace_back();
      }
      auto &contact = result.contacts[it->second];
      contact.areaMm2 += area[axis];
      contact.faces.push_back({volume.sourceIds[i], volume.sourceIds[j]});
      ++bySlice[it->second][slice(i)];
      ++bySlice[it->second][slice(j)];
    }
  }
  for (auto &r : result.regions) {
    unsigned bestCount = 0;
    for (auto i = r.begin; i < r.end;) {
      const auto k = slice(result.members[i]);
      auto j = i + 1;
      while (j < r.end && slice(result.members[j]) == k) ++j;
      if (j - i > bestCount) { bestCount = j - i; r.bestSourceSlice = k; }
      i = j;
    }
  }
  for (unsigned i = 0; i < result.contacts.size(); ++i) {
    std::uint64_t best = 0;
    for (const auto &[k, count] : bySlice[i])
      if (count > best || (count == best && k < result.contacts[i].bestSourceSlice)) {
        best = count; result.contacts[i].bestSourceSlice = k;
      }
  }
  std::sort(result.contacts.begin(), result.contacts.end(), [](const auto &a, const auto &b) {
    return std::tie(a.a, a.b) < std::tie(b.a, b.b);
  });
  return result;
#endif
}
} // namespace topology
