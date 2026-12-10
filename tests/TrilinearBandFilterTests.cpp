// The floating-point filter of the band connectivity must never change a result:
// every output is compared with the all-rational evaluation.
#include "medical/TrilinearCellKernel.hpp"
#include "medical/TrilinearExact.hpp"
#include "medical/TrilinearFilter.hpp"
#include "topology/medical/TrilinearBand.hpp"
#include "topology/medical/TrilinearStationaryValues.hpp"
#include <algorithm>
#include <cmath>
#include <iostream>
#include <random>
#include <string>

using namespace topology;
using namespace topology::detail;
namespace {
int failures = 0;
void check(bool condition, const std::string &message) {
  if (!condition && ++failures < 12) std::cerr << "FAIL: " << message << '\n';
}

void enclosures() {
  std::mt19937_64 random(7);
  const auto contains = [](const Rational &r, const std::string &what) {
    const Interval i = enclose(r);
    const bool below = !std::isfinite(i.low) || binary(i.low) <= r;
    const bool above = !std::isfinite(i.high) || binary(i.high) >= r;
    check(below && above && i.low <= i.high, "enclosure misses " + what);
    if (r != 0 && std::isfinite(i.low) && std::isfinite(i.high) && std::abs(i.low) > 1e-300)
      check(i.high - i.low <= std::abs(i.high) * 1e-14 + std::abs(i.low) * 1e-14, "enclosure too wide for " + what);
  };
  contains(0, "zero");
  contains(Rational(1, 3), "1/3");
  contains(Rational(-1000, 7), "-1000/7");
  for (int i = 0; i < 4000; ++i) {
    const long long n = static_cast<long long>(random() >> (random() % 60)) - (1ll << 20);
    const long long d = static_cast<long long>(random() >> (1 + random() % 62)) + 1;
    contains(Rational(n, d), "a machine fraction");
  }
  Integer big = 1;
  for (int i = 0; i < 40; ++i) {
    big = big * 1000003 + i;
    contains(Rational(big, 997), "a large numerator");
    contains(Rational(-997, big), "a large denominator");
    contains(Rational(big + 1, big), "two large integers");
  }
}

void arithmetic() {
  std::mt19937 random(11);
  std::uniform_int_distribution<int> value(-5000, 5000);
  for (int i = 0; i < 20000; ++i) {
    const Rational a(value(random), 1 + std::abs(value(random))), b(value(random), 1 + std::abs(value(random)));
    const auto contains = [&](const Interval &x, const Rational &exact) {
      check(binary(x.low) <= exact && exact <= binary(x.high), "interval arithmetic loses the exact value");
      if (const auto s = x.sign()) check(*s == sign(exact), "interval sign differs from the exact sign");
    };
    contains(enclose(a) + enclose(b), a + b);
    contains(enclose(a) - enclose(b), a - b);
    contains(enclose(a) * enclose(b), a * b);
    const Rational radicand = a * a;
    const Interval r = squareRoot(enclose(radicand));
    check(binary(r.low) <= abs(a) && abs(a) <= binary(r.high), "square root enclosure");
  }
}

std::string describe(const TrilinearBandConnectivity &r) {
  std::string s = std::to_string(r.count) + " " + std::to_string(r.pointEdge) + ":";
  for (int c : r.component) s += std::to_string(c) + ",";
  return s;
}
template <class F> std::string outcome(F call) {
  try { return describe(call()); } catch (const std::exception &e) { return std::string("throws ") + e.what(); }
}

unsigned long long compareCell(const std::array<float, 8> &values, std::mt19937 &random) {
  std::array<double, 8> doubles;
  std::copy(values.begin(), values.end(), doubles.begin());
  const TrilinearCell cell(doubles);
  // Exact event levels (corner, face and body values) and rationals between them.
  std::vector<TrilinearCriticalValue> heights;
  for (float v : values) heights.push_back({binary(v), 0, 0});
  for (int face = 0; face < 6; ++face)
    if (const auto h = trilinearCellFaceValue(values, face)) heights.push_back(*h);
  for (const auto &e : trilinearBodyStationaryValues(cell)) heights.push_back(e.value);
  std::sort(heights.begin(), heights.end(), [](const auto &a, const auto &b) { return compare(a, b) < 0; });
  heights.erase(std::unique(heights.begin(), heights.end(),
      [](const auto &a, const auto &b) { return compare(a, b) == 0; }), heights.end());
  std::vector<TrilinearRational> cuts{heights.front().a};
  for (unsigned i = 1; i < heights.size(); ++i) cuts.push_back(trilinearBetweenValues(heights[i - 1], heights[i]));
  cuts.push_back(heights.back().a);
  std::vector<std::pair<TrilinearRational, TrilinearRational>> bands;
  for (unsigned i = 0; i + 1 < cuts.size(); ++i) bands.emplace_back(cuts[i], cuts[i + 1]);
  for (const auto &h : heights)
    if (h.b == 0 || h.d == 0) bands.emplace_back(h.a, h.a); // Degenerate band exactly at an event.
  unsigned long long compared = 0;
  for (const auto &[low, high] : bands) {
    const int axis = int(random() % 3);
    std::optional<glm::dvec3> query;
    if (random() % 2) query = glm::dvec3(int(random() % 5) / 4.0, int(random() % 5) / 4.0, int(random() % 5) / 4.0);
    const auto exact = outcome([&] { return trilinearBandConnectivityExact(cell, low, high, axis, query); });
    const auto filtered = outcome([&] { return trilinearBandConnectivity(cell, low, high, axis, query); });
    std::string input;
    for (float v : values) input += std::to_string(v) + " ";
    check(exact == filtered, "band differs: " + exact + " vs " + filtered + " for " + input);
    ++compared;
  }
  return compared;
}

void differential() {
  std::mt19937 random(2026);
  unsigned long long compared = 0;
  const auto cells = [&](unsigned count, auto draw) {
    unsigned done = 0;
    for (unsigned tries = 0; done < count && tries < count * 200; ++tries) {
      std::array<float, 8> values;
      for (auto &v : values) v = draw();
      if (!trilinearCellNeedsInterior(values) && tries % 8) continue; // Mostly the cells that cost.
      compared += compareCell(values, random);
      ++done;
    }
  };
  cells(60, [&] { return float(int(random() % 3)); });           // Many ties and plateaus.
  cells(60, [&] { return float(int(random() % 9) - 4); });       // Symmetric, many shared roots.
  cells(120, [&] { return float(int(random() % 4000) - 1000); }); // CT range.
  cells(30, [&] { return float(int(random() % 131071) - 65535); });
  cells(30, [&] { return float(int(random() % 200000)) / 997.f; }); // Fractional fields.
  cells(10, [&] { return float(int(random() % 100) - 50) * 1e30f; });
  cells(10, [&] { return float(int(random() % 100) - 50) * 1e-30f; });
  compared += compareCell({0, 0, 0, 0, 0, 0, 0, 0}, random);
  compared += compareCell({0, 1, 1, 0, 1, 0, 0, 1}, random);
  check(compared > 2000, "too few bands were compared");
  std::cout << "compared " << compared << " bands\n";
}
} // namespace

int main() {
  enclosures();
  arithmetic();
  differential();
  if (failures) { std::cerr << failures << " failures\n"; return 1; }
  std::cout << "PASS trilinear band filter: enclosures, interval signs, identical connectivity\n";
  return 0;
}
