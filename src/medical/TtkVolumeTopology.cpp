#include "topology/medical/VolumeTopology.hpp"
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
Graph compute(const OrganVolume &volume, Filter &filter, const char *arcIdName) {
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

  filter.SetInputData(image);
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
    const float f = volume.scalar[sample];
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

Graph volumeMergeTree(const OrganVolume &volume, bool descending) {
  const TtkThreadScope threads;
  vtkNew<ttkMergeTree> filter;
  filter->SetTreeType(descending ? ttk::ftm::TreeType::Split : ttk::ftm::TreeType::Join);
  filter->SetSuperArcSamplingLevel(0);
  return compute(volume, *filter, "SegmentationId");
}

Graph volumeReebGraph(const OrganVolume &volume) {
  const TtkThreadScope threads;
  vtkNew<ttkReebGraph> filter;
  filter->SetSampling(0);
  return compute(volume, *filter, "ArcId");
}
} // namespace topology
