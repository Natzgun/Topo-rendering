#include "topology/medical/TrilinearEventSchedule.hpp"
#include <iostream>
#include <stdexcept>

using namespace topology;
namespace {
void require(bool condition, const char *message) {
  if (!condition)
    throw std::runtime_error(message);
}
template <class F> MedicalVolume volume(glm::ivec3 dims, F f) {
  MedicalVolume result;
  result.dimensions = dims;
  for (int z = 0; z < dims.z; ++z)
    for (int y = 0; y < dims.y; ++y)
      for (int x = 0; x < dims.x; ++x)
        result.density.push_back(f(glm::dvec3(x, y, z)));
  return result;
}
void sharedFaces() {
  const auto source = volume({3, 2, 2}, [](glm::dvec3 p) {
    return (p.y - .5)*(p.z - .5) + 2*(p.x - 1);
  });
  const auto schedule = trilinearEventSchedule(TrilinearField(source));
  unsigned faces = 0, shared = 0, bodies = 0;
  for (const auto &event : schedule.occurrences) {
    if (event.kind == TrilinearEventOccurrence::Kind::FaceStationary) {
      ++faces;
      require(event.axis == 0 && !event.continuum, "Wrong face provenance");
      if (event.lower.x == 1) {
        ++shared;
        require(compareTrilinearCriticalValues(event.value, {0, 0, 0}) == 0,
                "Shared face event height is incorrect");
      }
    }
    bodies += event.kind == TrilinearEventOccurrence::Kind::BodyStationary;
  }
  require(faces == 3 && shared == 1 && bodies == 0 && schedule.occurrences.size() == 15 &&
              schedule.offsets.size() == 10, "Face events were lost or duplicated");
}
void tiesAndRadicals() {
  const auto plateau = volume({2, 2, 2}, [](glm::dvec3) { return 7; });
  const auto tied = trilinearEventSchedule(TrilinearField(plateau));
  require(tied.occurrences.size() == 15 && tied.offsets == std::vector<std::size_t>{0, 15},
          "Constant cell was symbolically perturbed instead of batched");
  const auto thirds = volume({2, 2, 2}, [](glm::dvec3 p) {
    return p.y + p.z - 3*p.y*p.z;
  });
  const auto rational = trilinearEventSchedule(TrilinearField(thirds));
  unsigned thirdEvents = 0;
  using Rational = boost::multiprecision::cpp_rational;
  for (const auto &event : rational.occurrences)
    if (compareTrilinearCriticalValues(event.value, {Rational(1, 3), 0, 0}) == 0)
      ++thirdEvents;
  require(thirdEvents == 3 && rational.offsets.size() == 5,
          "Non-dyadic rational face/body heights were rounded or split");
  const auto source = volume({2, 2, 2}, [](glm::dvec3 p) {
    p -= .5; return p.x*p.y*p.z - .125*(p.x + p.y + p.z);
  });
  const auto schedule = trilinearEventSchedule(TrilinearField(source));
  unsigned bodies = 0;
  for (const auto &event : schedule.occurrences)
    if (event.kind == TrilinearEventOccurrence::Kind::BodyStationary) {
      ++bodies;
      require(event.value.b != 0 && event.value.d != 0, "Irrational event was rounded");
    }
  require(bodies == 2, "Two irrational body values should be retained");
  for (std::size_t batch = 0; batch + 1 < schedule.offsets.size(); ++batch) {
    const auto begin = schedule.offsets[batch], end = schedule.offsets[batch + 1];
    for (std::size_t i = begin; i < end; ++i)
      require(compareTrilinearCriticalValues(schedule.occurrences[begin].value,
                                              schedule.occurrences[i].value) == 0,
              "Unequal heights share a batch");
    if (end < schedule.occurrences.size())
      require(compareTrilinearCriticalValues(schedule.occurrences[begin].value,
                                              schedule.occurrences[end].value) < 0,
              "Event batches are not strictly ordered");
  }
  for (std::size_t limit : {7u, 8u}) {
    bool refused = false;
    try { trilinearEventSchedule(TrilinearField(plateau), limit); }
    catch (const std::length_error &) { refused = true; }
    require(refused, "Event occurrence budget was ignored");
  }
}
} // namespace
int main() {
  try {
    sharedFaces();
    tiesAndRadicals();
    std::cout << "PASS exact event heights, canonical faces, tied batches and budgets\n";
  } catch (const std::exception &error) {
    std::cerr << "FAIL: " << error.what() << '\n';
    return 1;
  }
}
