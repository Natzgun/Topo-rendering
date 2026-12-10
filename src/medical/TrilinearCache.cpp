#include "topology/medical/TrilinearCache.hpp"
#include "TrilinearLookup.hpp"
#include <openssl/evp.h>
#include <algorithm>
#include <array>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <fstream>
#include <limits>
#include <memory>
#include <stdexcept>
#include <unistd.h>

namespace topology {
namespace {
// Bump whenever construction semantics or the disk layout changes. Deliberately
// independent of Debug/Release so a completed exact tree can be shared by both.
constexpr char schema[] = "topology-trilinear-production-v1";
using Digest = std::array<unsigned char, 32>;
struct Hash {
  std::unique_ptr<EVP_MD_CTX, decltype(&EVP_MD_CTX_free)> ctx{EVP_MD_CTX_new(), EVP_MD_CTX_free};
  Hash() {
    if (!ctx || EVP_DigestInit_ex(ctx.get(), EVP_sha256(), nullptr) != 1)
      throw std::runtime_error("Cannot initialize SHA-256");
  }
  void add(const void *data, std::size_t size) {
    if (EVP_DigestUpdate(ctx.get(), data, size) != 1) throw std::runtime_error("SHA-256 update failed");
  }
  Digest finish() {
    Digest result{};
    unsigned size = 0;
    if (EVP_DigestFinal_ex(ctx.get(), result.data(), &size) != 1 || size != result.size())
      throw std::runtime_error("SHA-256 finalization failed");
    return result;
  }
};
Digest fieldKey(const MedicalVolume &source, const TrilinearBuildOptions &options) {
  Hash hash;
  hash.add(schema, sizeof(schema));
  // Native byte order participates in the key; files on a different-endian
  // machine are never mistaken for the same source representation.
  const std::uint32_t endian = 1;
  hash.add(&endian, sizeof(endian));
  for (int a = 0; a < 3; ++a) hash.add(&source.dimensions[a], sizeof(int));
  for (int c = 0; c < 4; ++c)
    for (int r = 0; r < 4; ++r) hash.add(&source.voxelToPatient[c][r], sizeof(float));
  const auto *bytes = reinterpret_cast<const char *>(source.density.data());
  const auto size = source.density.size() * sizeof(float);
  for (std::size_t at = 0; at < size;) {
    options.checkpoint(TrilinearBuildStage::CacheKey, at, size);
    const auto count = std::min(std::size_t(1 << 20), size - at);
    hash.add(bytes + at, count);
    at += count;
  }
  return hash.finish();
}
std::string hex(const Digest &digest) {
  std::string result;
  for (auto byte : digest) {
    result += "0123456789abcdef"[byte >> 4];
    result += "0123456789abcdef"[byte & 15];
  }
  return result;
}
struct Reader {
  std::ifstream file;
  std::uint64_t remaining;
  Reader(const std::filesystem::path &path, std::uint64_t bytes) : file(path, std::ios::binary), remaining(bytes) {}
  void data(void *out, std::size_t size) {
    if (size > remaining || !file.read(static_cast<char *>(out), size))
      throw std::runtime_error("Truncated tree cache");
    remaining -= size;
  }
  std::uint64_t number(unsigned width = 8) {
    std::array<unsigned char, 8> bytes{};
    data(bytes.data(), width);
    std::uint64_t result = 0;
    for (unsigned i = 0; i < width; ++i) result |= std::uint64_t(bytes[i]) << (8*i);
    return result;
  }
  TrilinearRational rational() {
    const auto size = number(4);
    if (!size || size > (1 << 20) || size > remaining) throw std::runtime_error("Invalid exact cache value");
    std::string text(size, '\0');
    data(text.data(), size);
    return TrilinearRational(text);
  }
};
struct CloseFile {
  void operator()(std::FILE *file) const { std::fclose(file); }
};
struct Writer {
  std::filesystem::path temporary;
  std::unique_ptr<std::FILE, CloseFile> file;
  Hash hash;
  explicit Writer(const std::filesystem::path &path) {
    auto pattern = path.string() + ".tmp.XXXXXX";
    const int fd = mkstemp(pattern.data());
    if (fd < 0) throw std::runtime_error("Cannot create tree cache temporary file");
    temporary = pattern;
    file.reset(fdopen(fd, "wb"));
    if (!file) {
      close(fd);
      std::error_code error;
      std::filesystem::remove(temporary, error);
      throw std::runtime_error("Cannot open tree cache temporary file");
    }
  }
  ~Writer() {
    file.reset();
    std::error_code error;
    std::filesystem::remove(temporary, error);
  }
  void data(const void *value, std::size_t size) {
    if (std::fwrite(value, 1, size, file.get()) != size) throw std::runtime_error("Tree cache write failed");
    hash.add(value, size);
  }
  void number(std::uint64_t value, unsigned width = 8) {
    std::array<unsigned char, 8> bytes{};
    for (unsigned i = 0; i < width; ++i) bytes[i] = (value >> (8*i)) & 255;
    data(bytes.data(), width);
  }
  void rational(const TrilinearRational &value) {
    const auto text = value.str();
    if (text.size() > (1 << 20)) throw std::runtime_error("Exact cache value exceeds string budget");
    number(text.size(), 4);
    data(text.data(), text.size());
  }
  void commit(const std::filesystem::path &path) {
    const auto digest = hash.finish();
    if (std::fwrite(digest.data(), 1, digest.size(), file.get()) != digest.size() ||
        std::fflush(file.get()) || fsync(fileno(file.get())))
      throw std::runtime_error("Cannot flush tree cache");
    if (std::fclose(file.release())) throw std::runtime_error("Cannot close tree cache");
    std::filesystem::rename(temporary, path); // Atomic replacement, never a partial entry.
  }
};
void verify(const std::filesystem::path &path, std::uint64_t bytes, const TrilinearBuildOptions &options) {
  Reader reader(path, bytes);
  Hash hash;
  std::array<char, 1 << 16> buffer{};
  const auto payload = bytes - Digest{}.size();
  for (std::uint64_t at = 0; at < payload;) {
    options.checkpoint(TrilinearBuildStage::CacheRead, at, payload);
    const auto count = std::min(std::uint64_t(buffer.size()), payload - at);
    reader.data(buffer.data(), count);
    hash.add(buffer.data(), count);
    at += count;
  }
  Digest stored{};
  reader.data(stored.data(), stored.size());
  if (stored != hash.finish()) throw std::runtime_error("Tree cache checksum mismatch");
}
void indexTree(TrilinearContourTree &tree, const TrilinearBuildOptions &options) {
  const auto n = tree.nodes.size();
  const auto absent = std::numeric_limits<unsigned>::max();
  std::vector<unsigned> heads(n, absent);
  struct Link { unsigned node, arc, next; };
  std::vector<Link> links;
  links.reserve(2 * tree.arcs.size());
  for (unsigned i = 0; i < tree.arcs.size(); ++i) {
    if (!(i % 4096)) options.checkpoint(TrilinearBuildStage::CacheRead, i, tree.arcs.size());
    const auto edge = tree.arcs[i];
    if (edge.from >= n || edge.to >= n ||
        compareTrilinearCriticalValues(tree.nodes[edge.from].value, tree.nodes[edge.to].value) >= 0)
      throw std::runtime_error("Invalid cached tree arc");
    links.push_back({edge.to, i, heads[edge.from]}); heads[edge.from] = links.size() - 1;
    links.push_back({edge.from, i, heads[edge.to]}); heads[edge.to] = links.size() - 1;
  }
  tree.lookupParent.assign(n, absent);
  tree.lookupParentArc.assign(n, absent);
  tree.lookupDepth.assign(n, 0);
  tree.lookupParent[0] = 0;
  std::vector<unsigned> pending{0};
  std::size_t visited = 0;
  while (!pending.empty()) {
    const auto node = pending.back(); pending.pop_back(); ++visited;
    if (!(visited % 4096)) options.checkpoint(TrilinearBuildStage::CacheRead, visited, n);
    for (auto i = heads[node]; i != absent; i = links[i].next) {
      const auto link = links[i];
      if (tree.lookupParent[link.node] != absent) continue;
      tree.lookupParent[link.node] = node;
      tree.lookupParentArc[link.node] = link.arc;
      tree.lookupDepth[link.node] = tree.lookupDepth[node] + 1;
      pending.push_back(link.node);
    }
  }
  if (visited != n) throw std::runtime_error("Cached tree is disconnected");
  detail::trilinearLookupJumps(tree);
}
TrilinearContourTree readTree(const std::filesystem::path &path, const MedicalVolume &source,
    const Digest &key, const TrilinearBuildOptions &options) {
  const auto bytes = std::filesystem::file_size(path);
  if (bytes < sizeof(schema) + 80 || bytes > options.maxWorkingBytes)
    throw std::runtime_error("Tree cache file exceeds read budget");
  verify(path, bytes, options);
  Reader reader(path, bytes - Digest{}.size());
  std::array<char, sizeof(schema)> magic{};
  Digest stored{};
  reader.data(magic.data(), magic.size()); reader.data(stored.data(), stored.size());
  if (std::memcmp(magic.data(), schema, sizeof(schema)) || stored != key)
    throw std::runtime_error("Tree cache version or source mismatch");
  const auto n = reader.number(), samples = reader.number();
  constexpr std::size_t perNode = sizeof(TrilinearContourComplex::Node) + 96;
  if (!n || n >= std::numeric_limits<unsigned>::max()/2 || samples != source.density.size() ||
      samples > options.maxWorkingBytes/sizeof(ContourRegion) ||
      n > (options.maxWorkingBytes - samples*sizeof(ContourRegion))/perNode ||
      n*31 - 8 + samples*5 > reader.remaining)
    throw std::runtime_error("Invalid tree cache allocation counts");
  TrilinearContourTree tree;
  tree.nativeSource = &source;
  tree.complex.dimensions = source.dimensions;
  tree.nodes.reserve(n);
  for (std::size_t i = 0; i < n; ++i) {
    if (!(i % 4096)) options.checkpoint(TrilinearBuildStage::CacheRead, i, n);
    TrilinearCriticalValue value{reader.rational(), reader.rational(), reader.rational()};
    const auto anchor = reader.number();
    if (value.d < 0 || anchor >= std::numeric_limits<unsigned>::max() ||
        (i && compareTrilinearCriticalValues(tree.nodes.back().value, value) > 0))
      throw std::runtime_error("Invalid exact cached node");
    tree.nodes.push_back({std::move(value), i, std::size_t(anchor)});
  }
  tree.arcs.reserve(n - 1);
  for (std::size_t i = 1; i < n; ++i)
    tree.arcs.push_back({unsigned(reader.number(4)), unsigned(reader.number(4))});
  tree.vertexRegions.resize(samples);
  std::array<unsigned char, 5 * 4096> buffer{};
  for (std::size_t i = 0; i < samples;) {
    options.checkpoint(TrilinearBuildStage::CacheRead, i, samples);
    const auto count = std::min(std::size_t(4096), std::size_t(samples - i));
    reader.data(buffer.data(), count * 5);
    for (std::size_t j = 0; j < count; ++j) {
      const auto *p = buffer.data() + 5*j;
      const unsigned id = unsigned(p[1]) | (unsigned(p[2]) << 8) | (unsigned(p[3]) << 16) | (unsigned(p[4]) << 24);
      if ((p[0] != 1 && p[0] != 2) || id >= (p[0] == 1 ? n : n - 1))
        throw std::runtime_error("Invalid cached native owner");
      tree.vertexRegions[i + j] = {p[0] == 1 ? ContourRegion::Kind::Node : ContourRegion::Kind::Arc, id};
    }
    i += count;
  }
  if (reader.remaining) throw std::runtime_error("Trailing tree cache data");
  for (auto i : {std::size_t(0), std::size_t(n - 1)})
    if (tree.nodes[i].value.b != 0 && tree.nodes[i].value.d != 0)
      throw std::runtime_error("Cached box extrema must be rational");
  tree.complex.cuts = {tree.nodes.front().value.a, tree.nodes.back().value.a};
  indexTree(tree, options);
  return tree;
}
void writeTree(const std::filesystem::path &path, const TrilinearContourTree &tree,
    const Digest &key, const TrilinearBuildOptions &options) {
  std::filesystem::create_directories(path.parent_path());
  Writer writer(path);
  writer.data(schema, sizeof(schema)); writer.data(key.data(), key.size());
  writer.number(tree.nodes.size()); writer.number(tree.vertexRegions.size());
  for (std::size_t i = 0; i < tree.nodes.size(); ++i) {
    if (!(i % 4096)) options.checkpoint(TrilinearBuildStage::CacheWrite, i, tree.nodes.size());
    const auto &node = tree.nodes[i];
    writer.rational(node.value.a); writer.rational(node.value.b); writer.rational(node.value.d);
    writer.number(node.anchor);
  }
  for (const auto &arc : tree.arcs) { writer.number(arc.from, 4); writer.number(arc.to, 4); }
  std::array<unsigned char, 5 * 4096> buffer{};
  for (std::size_t i = 0; i < tree.vertexRegions.size();) {
    options.checkpoint(TrilinearBuildStage::CacheWrite, i, tree.vertexRegions.size());
    const auto count = std::min(std::size_t(4096), tree.vertexRegions.size() - i);
    for (std::size_t j = 0; j < count; ++j) {
      const auto owner = tree.vertexRegions[i + j];
      auto *p = buffer.data() + 5*j;
      p[0] = owner.kind == ContourRegion::Kind::Node ? 1 : 2;
      for (unsigned b = 0; b < 4; ++b) p[b + 1] = (owner.index >> (8*b)) & 255;
    }
    writer.data(buffer.data(), count * 5);
    i += count;
  }
  options.checkpoint(TrilinearBuildStage::CacheWrite, 1, 1);
  writer.commit(path);
}
} // namespace

TrilinearCachedTree cachedTrilinearProductionTree(const MedicalVolume &source,
    const std::filesystem::path &directory, const TrilinearBuildOptions &options, bool rebuild) {
  const TrilinearField field(source); // Validate before considering a cached result.
  TrilinearCachedTree result;
  Digest key{};
  std::filesystem::path path;
  try {
    if (!directory.empty()) {
      key = fieldKey(source, options);
      path = directory / (hex(key) + ".ctree");
      if (!rebuild && std::filesystem::exists(path)) {
        result.tree = readTree(path, source, key, options);
        result.hit = true;
        result.status = "Tree cache: hit";
        return result;
      }
    }
  } catch (const TrilinearBuildCancelled &) { throw; }
  catch (const std::exception &e) { result.status = std::string("Tree cache rejected: ") + e.what(); }
  result.tree = trilinearProductionTree(source, options);
  if (path.empty()) {
    if (result.status.empty()) result.status = "Tree cache: disabled";
    return result;
  }
  try {
    writeTree(path, result.tree, key, options);
    result.status = result.status.empty() ? "Tree cache: built and saved" : result.status + "; rebuilt and saved";
  } catch (const TrilinearBuildCancelled &) { throw; }
  catch (const std::exception &e) { result.status = std::string("Tree cache write failed: ") + e.what(); }
  return result;
}
} // namespace topology
