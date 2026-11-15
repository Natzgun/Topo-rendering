#include "topology/medical/MedicalTopologyCache.hpp"
#include "topology/medical/VolumeTopology.hpp"
#include <openssl/evp.h>
#include <algorithm>
#include <array>
#include <cmath>
#include <cstdio>
#include <cstring>
#include <limits>
#include <stdexcept>
#include <type_traits>
#include <unistd.h>

namespace topology {
namespace {
// Bump when any algorithm, ownership contract or serialized representation changes.
constexpr char schema[] = "topology-medical-analysis-v1";
using Digest = std::array<unsigned char, 32>;
constexpr std::uint64_t maxFileBytes = std::uint64_t(8) << 30;
constexpr std::uint64_t maxReadAllocation = std::uint64_t(4) << 30;

struct Hash {
  std::unique_ptr<EVP_MD_CTX, decltype(&EVP_MD_CTX_free)> ctx{EVP_MD_CTX_new(), EVP_MD_CTX_free};
  Hash() {
    if (!ctx || EVP_DigestInit_ex(ctx.get(), EVP_sha256(), nullptr) != 1)
      throw std::runtime_error("Cannot initialize cache SHA-256");
  }
  void add(const void *p, std::size_t n) {
    if (n && EVP_DigestUpdate(ctx.get(), p, n) != 1)
      throw std::runtime_error("Cannot hash topology cache");
  }
  Digest finish() {
    Digest value{};
    unsigned size = 0;
    if (EVP_DigestFinal_ex(ctx.get(), value.data(), &size) != 1 || size != value.size())
      throw std::runtime_error("Cannot finalize topology cache hash");
    return value;
  }
  template<class T> void scalar(const T &v) { add(&v, sizeof(v)); }
  template<class T> void vector(const std::vector<T> &v) {
    scalar(std::uint64_t(v.size()));
    add(v.data(), v.size()*sizeof(T));
  }
};

Digest keyFor(const OrganVolume &v, ScalarField field, MedicalTopologyMode mode,
              int intervals, float overlap) {
  Hash h;
  h.add(schema, sizeof(schema));
  // Native representation is deliberate. Different endian/ABI builds miss
  // rather than interpreting incompatible raw scalar/vector encodings.
  h.scalar(std::uint32_t(1));
  for (auto size : {sizeof(int), sizeof(unsigned), sizeof(float), sizeof(glm::vec2),
                    sizeof(ScalarField), sizeof(MedicalTopologyMode), sizeof(ContourRegion::Kind)})
    h.scalar(std::uint64_t(size));
  h.scalar(field); h.scalar(mode);
  if (mode == MedicalTopologyMode::Mapper || mode == MedicalTopologyMode::BandPreview)
    h.scalar(intervals);
  if (mode == MedicalTopologyMode::Mapper) h.scalar(overlap);
  for (int a = 0; a < 3; ++a) { h.scalar(v.dimensions[a]); h.scalar(v.offset[a]); }
  for (int c = 0; c < 4; ++c)
    for (int r = 0; r < 4; ++r) h.scalar(v.voxelToPatient[c][r]);
  h.scalar(v.minimum); h.scalar(v.maximum);
  h.vector(v.scalar); h.vector(v.mask);
  return h.finish();
}
std::string hex(const Digest &digest) {
  std::string text;
  for (auto b : digest) {
    text += "0123456789abcdef"[b >> 4];
    text += "0123456789abcdef"[b & 15];
  }
  return text;
}
struct CloseFile {
  void operator()(FILE *file) const { std::fclose(file); }
};
using File = std::unique_ptr<FILE, CloseFile>;

struct Writer {
  File file;
  std::filesystem::path temporary;
  Hash hash;
  std::uint64_t written = 0;
  explicit Writer(const std::filesystem::path &path) {
    std::filesystem::create_directories(path.parent_path());
    auto pattern = path.string() + ".tmp-XXXXXX";
    std::vector<char> name(pattern.begin(), pattern.end()); name.push_back('\0');
    const int fd = mkstemp(name.data());
    if (fd < 0) throw std::runtime_error("Cannot create topology cache temporary file");
    temporary = name.data();
    file.reset(fdopen(fd, "wb"));
    if (!file) {
      close(fd);
      std::error_code error; std::filesystem::remove(temporary, error);
      throw std::runtime_error("Cannot open topology cache temporary file");
    }
  }
  ~Writer() {
    file.reset();
    if (!temporary.empty()) {
      std::error_code error; std::filesystem::remove(temporary, error);
    }
  }
  void data(void *p, std::size_t n) {
    if (n > maxFileBytes - Digest{}.size() - written)
      throw std::length_error("Topology cache exceeds file budget");
    if (n && std::fwrite(p, 1, n, file.get()) != n)
      throw std::runtime_error("Topology cache write failed");
    written += n; hash.add(p, n);
  }
  void commit(const std::filesystem::path &path) {
    const auto digest = hash.finish();
    if (std::fwrite(digest.data(), 1, digest.size(), file.get()) != digest.size() ||
        std::fflush(file.get()) || fsync(fileno(file.get())))
      throw std::runtime_error("Cannot flush topology cache");
    FILE *raw = file.release();
    if (std::fclose(raw)) throw std::runtime_error("Cannot close topology cache");
    std::filesystem::rename(temporary, path);
    temporary.clear();
  }
};
struct Reader {
  File file;
  std::uint64_t remaining = 0, allocation = 0;
  Reader(const std::filesystem::path &path, std::uint64_t bytes)
      : file(std::fopen(path.c_str(), "rb")), remaining(bytes) {
    if (!file) throw std::runtime_error("Cannot open topology cache");
  }
  void data(void *p, std::size_t n) {
    if (n > remaining || (n && std::fread(p, 1, n, file.get()) != n))
      throw std::runtime_error("Truncated topology cache");
    remaining -= n;
  }
  void charge(std::uint64_t count, std::size_t bytes) {
    if (count > (maxReadAllocation - allocation)/bytes)
      throw std::length_error("Topology cache exceeds allocation budget");
    allocation += count*bytes;
  }
};
template<class IO, class T> void pod(IO &io, T &v) {
  static_assert(std::is_trivially_copyable_v<T>);
  io.data(&v, sizeof(v));
}
template<class IO, class T, class F>
void list(IO &io, std::vector<T> &values, std::size_t minimumBytes, F item) {
  std::uint64_t size = values.size();
  pod(io, size);
  if constexpr (std::is_same_v<IO, Reader>) {
    if (size > io.remaining/minimumBytes || size > values.max_size())
      throw std::runtime_error("Invalid topology cache list length");
    io.charge(size, sizeof(T));
    values.resize(size);
  }
  for (auto &v : values) item(io, v);
}
template<class IO, class T> void vector(IO &io, std::vector<T> &v) {
  std::uint64_t size = v.size();
  pod(io, size);
  if constexpr (std::is_same_v<IO, Reader>) {
    if (size > io.remaining/sizeof(T) || size > v.max_size())
      throw std::runtime_error("Invalid topology cache vector length");
    io.charge(size, sizeof(T));
    v.resize(size);
  }
  if (!v.empty()) io.data(v.data(), v.size()*sizeof(T));
}
template<class IO> void string(IO &io, std::string &v) {
  std::vector<char> bytes;
  if constexpr (std::is_same_v<IO, Writer>) bytes.assign(v.begin(), v.end());
  vector(io, bytes);
  if constexpr (std::is_same_v<IO, Reader>) v.assign(bytes.begin(), bytes.end());
}
template<class IO> void graph(IO &io, Graph &g) {
  list(io, g.nodes, 32, [](auto &s, auto &n) {
    pod(s, n.position); string(s, n.label); pod(s, n.interval);
    pod(s, n.lower); pod(s, n.upper); vector(s, n.members);
  });
  list(io, g.edges, 16, [](auto &s, auto &e) {
    pod(s, e.from); pod(s, e.to); vector(s, e.path);
  });
}
template<class IO> void regions(IO &io, std::vector<ContourRegion> &v) {
  list(io, v, sizeof(ContourRegion::Kind) + sizeof(unsigned), [](auto &s, auto &r) {
    pod(s, r.kind); pod(s, r.index);
  });
}
template<class IO> void nested(IO &io, std::vector<std::vector<unsigned>> &v) {
  list(io, v, 8, [](auto &s, auto &ids) { vector(s, ids); });
}
template<class IO> void payload(IO &io, CachedMedicalTopology &result, bool pl) {
  graph(io, result.graph);
  if (!pl) return;
  if constexpr (std::is_same_v<IO, Reader>) {
    result.segmentation = std::make_shared<ContourSegmentation>();
    result.branches = std::make_shared<ContourBranches>(Graph{});
  }
  auto &s = *result.segmentation;
  pod(io, s.field);
  for (int a = 0; a < 3; ++a) pod(io, s.dimensions[a]);
  regions(io, s.voxelRegions); nested(io, s.nodeVoxels); nested(io, s.arcVoxels);
  vector(io, s.corners); vector(io, s.centers); vector(io, s.values); regions(io, s.vertexRegions);
  auto &b = *result.branches;
  list(io, b.branches, 28, [](auto &out, auto &v) {
    pod(out, v.parent); pod(out, v.depth); pod(out, v.extremum);
    pod(out, v.saddle); pod(out, v.persistence); vector(out, v.arcs);
  });
  vector(io, b.arcBranch); vector(io, b.nodeBranch);
}
void require(bool condition, const char *message) {
  if (!condition) throw std::runtime_error(message);
}
void validate(const CachedMedicalTopology &r, const OrganVolume &v, ScalarField field, bool pl) {
  const auto &g = r.graph;
  for (const auto &n : g.nodes) {
    require(std::isfinite(n.position.x) && std::isfinite(n.position.y) &&
        std::isfinite(n.lower) && std::isfinite(n.upper), "Invalid cached graph scalar");
    for (auto id : n.members)
      require(id < v.mask.size() && v.mask[id], "Cached graph member outside domain");
  }
  for (const auto &e : g.edges) {
    require(e.from < g.nodes.size() && e.to < g.nodes.size(), "Invalid cached graph edge");
    for (auto p : e.path)
      require(std::isfinite(p.x) && std::isfinite(p.y), "Invalid cached graph path");
  }
  if (!pl) return;
  const auto &s = *r.segmentation;
  const auto &b = *r.branches;
  require(s.field == field && s.dimensions == v.dimensions &&
      s.voxelRegions.size() == v.mask.size() && s.centers.size() == v.mask.size() &&
      s.nodeVoxels.size() == g.nodes.size() && s.arcVoxels.size() == g.edges.size() &&
      s.values.size() == s.vertexRegions.size() &&
      b.nodeBranch.size() == g.nodes.size() && b.arcBranch.size() == g.edges.size(),
      "Invalid cached PL metadata");
  const auto corners = std::size_t(v.dimensions.x + 1)*(v.dimensions.y + 1)*(v.dimensions.z + 1);
  require(s.corners.size() == corners, "Invalid cached PL corner grid");
  for (const auto *ids : {&s.corners, &s.centers})
    for (int id : *ids)
      require(id == -1 || (id >= 0 && std::size_t(id) < s.values.size()), "Invalid cached PL vertex");
  for (auto value : s.values) require(std::isfinite(value), "Invalid cached PL value");
  for (const auto *rs : {&s.voxelRegions, &s.vertexRegions})
    for (auto region : *rs)
      require(region.kind == ContourRegion::Kind::Outside ||
          (region.kind == ContourRegion::Kind::Node && region.index < g.nodes.size()) ||
          (region.kind == ContourRegion::Kind::Arc && region.index < g.edges.size()), "Invalid cached owner");
  for (const auto *groups : {&s.nodeVoxels, &s.arcVoxels})
    for (const auto &ids : *groups)
      for (auto id : ids) require(id < v.mask.size() && v.mask[id], "Invalid cached PL member");
  for (const auto *ids : {&b.nodeBranch, &b.arcBranch})
    for (auto id : *ids) require(id < b.branches.size(), "Invalid cached branch owner");
  for (std::size_t i = 0; i < b.branches.size(); ++i) {
    const auto &branch = b.branches[i];
    require(branch.parent == -1 || (branch.parent > int(i) &&
        std::size_t(branch.parent) < b.branches.size()), "Invalid cached branch parent");
    require(branch.extremum < g.nodes.size() && branch.saddle < g.nodes.size() &&
        std::isfinite(branch.persistence) && branch.persistence >= 0, "Invalid cached branch");
    for (auto arc : branch.arcs) require(arc < g.edges.size(), "Invalid cached branch arc");
  }
}
CachedMedicalTopology read(const std::filesystem::path &path, const Digest &key,
                          const OrganVolume &v, ScalarField field, bool pl) {
  const auto size = std::filesystem::file_size(path);
  require(size >= sizeof(schema) + 2*Digest{}.size() && size <= maxFileBytes, "Invalid topology cache size");
  Reader io(path, size);
  Hash h;
  std::array<char, 65536> buffer{};
  auto left = size - Digest{}.size();
  while (left) {
    const auto n = std::min(left, std::uint64_t(buffer.size()));
    io.data(buffer.data(), n); h.add(buffer.data(), n); left -= n;
  }
  Digest stored{}; io.data(stored.data(), stored.size());
  require(stored == h.finish(), "Topology cache checksum mismatch");
  // Keep the verified descriptor: a concurrent atomic replacement cannot change
  // the inode being deserialized.
  require(std::fseek(io.file.get(), 0, SEEK_SET) == 0, "Cannot rewind topology cache");
  io.remaining = size - Digest{}.size();
  std::array<char, sizeof(schema)> version{}; io.data(version.data(), version.size());
  require(std::memcmp(version.data(), schema, sizeof(schema)) == 0, "Obsolete topology cache version");
  Digest actual{}; io.data(actual.data(), actual.size());
  require(actual == key, "Topology cache source mismatch");
  CachedMedicalTopology result;
  payload(io, result, pl);
  require(io.remaining == 0, "Trailing topology cache payload");
  validate(result, v, field, pl);
  if (pl) result.segmentation->graph = result.graph;
  result.hit = true; result.status = "Analysis cache: hit";
  return result;
}
} // namespace

CachedMedicalTopology cachedMedicalTopology(const OrganVolume &v, ScalarField field,
    MedicalTopologyMode mode, int intervals, float overlap,
    const std::filesystem::path &directory, bool rebuild) {
  require(mode >= MedicalTopologyMode::Mapper && mode <= MedicalTopologyMode::ContourPL,
          "Unsupported medical cache mode");
  require(field == ScalarField::Hounsfield || field == ScalarField::SuperiorHeight, "Invalid scalar field");
  std::uint64_t count = 1;
  for (int a = 0; a < 3; ++a) {
    require(v.dimensions[a] > 0 && std::uint64_t(v.dimensions[a]) <=
        std::numeric_limits<unsigned>::max()/count, "Invalid medical volume dimensions");
    count *= v.dimensions[a];
  }
  require(count == v.mask.size() && v.scalar.size() == v.mask.size() && v.count &&
      v.count == std::count_if(v.mask.begin(), v.mask.end(), [](auto x) { return x != 0; }) &&
      std::isfinite(v.minimum) && std::isfinite(v.maximum), "Invalid medical cache domain");
  for (float x : v.scalar) require(std::isfinite(x), "Nonfinite medical cache scalar");
  if (mode == MedicalTopologyMode::Mapper || mode == MedicalTopologyMode::BandPreview)
    require(intervals >= 2 && intervals <= 64, "Expected 2..64 bands");
  if (mode == MedicalTopologyMode::Mapper)
    require(std::isfinite(overlap) && overlap > 0 && overlap < .5f, "Expected overlap in (0, 0.5)");

  CachedMedicalTopology result;
  Digest key{};
  std::filesystem::path path;
  const bool pl = mode == MedicalTopologyMode::ContourPL;
  try {
    if (!directory.empty()) {
      key = keyFor(v, field, mode, intervals, overlap);
      path = directory / (hex(key) + ".topology");
      if (!rebuild && std::filesystem::exists(path)) return read(path, key, v, field, pl);
    }
  } catch (const std::exception &e) { result.status = std::string("Analysis cache rejected: ") + e.what(); }

  switch (mode) {
  case MedicalTopologyMode::Mapper: result.graph = volumeMapper(v, intervals, overlap); break;
  case MedicalTopologyMode::Merge: result.graph = volumeMergeTree(v, false); break;
  case MedicalTopologyMode::Split: result.graph = volumeMergeTree(v, true); break;
  case MedicalTopologyMode::BandPreview: result.graph = volumeBandGraph(v, intervals); break;
  case MedicalTopologyMode::ContourPL:
    result.segmentation = std::make_shared<ContourSegmentation>(volumeContourSegmentation(v, field, true));
    result.branches = std::make_shared<ContourBranches>(result.segmentation->graph);
    result.graph = result.segmentation->graph;
    break;
  }
  if (path.empty()) {
    if (result.status.empty()) result.status = "Analysis cache: disabled";
    return result;
  }
  try {
    Writer out(path);
    auto version = std::array<char, sizeof(schema)>{};
    std::memcpy(version.data(), schema, sizeof(schema));
    out.data(version.data(), version.size()); out.data(key.data(), key.size());
    payload(out, result, pl); out.commit(path);
    result.status = result.status.empty() ? "Analysis cache: built and saved"
                                        : result.status + "; rebuilt and saved";
  } catch (const std::exception &e) { result.status = std::string("Analysis cache write failed: ") + e.what(); }
  return result;
}
} // namespace topology
