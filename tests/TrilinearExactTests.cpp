#include "../src/medical/TrilinearExact.hpp"
#include <algorithm>
#include <iostream>
#include <limits>

using namespace topology::detail;
namespace {
void require(bool condition, const char *message) {
  if (!condition)
    throw std::runtime_error(message);
}
} // namespace
int main() {
  try {
    require(binary(std::nextafter(1., 2.)) - 1 == Rational(1, Integer(1) << 52),
            "Binary input conversion rounded adjacent doubles");
    require(binary(std::numeric_limits<double>::denorm_min()) ==
                Rational(1, Integer(1) << 1074) && binary(-.125) == Rational(-1, 8),
            "Binary input conversion lost subnormals/sign");
    const ExactRoot sqrt2{0, 1, 2}, sqrt3{0, 1, 3};
    require(compare(sqrt2, sqrt3) < 0 && compare(sqrt3, sqrt2) > 0 &&
                compare(sqrt2, {0, Rational(1, 2), 8}) == 0,
            "Different radical representations have incorrect order/equality");
    require(compare({1, 1, 2}, {0, 1, 6}) < 0 &&
                compare({-1, -1, 2}, {0, -1, 6}) > 0 &&
                compare({3, -2, 2}, {0, 0, 0}) > 0,
            "Opposite-sign radical comparison failed");
    for (const Polynomial p : {Polynomial{-2, 0, 1}, Polynomial{1, -2, 1},
                                Polynomial{2, -3, 0}, Polynomial{0, 0, 1}})
      for (const auto &root : roots(p))
        require(polynomialSign(p, root) == 0, "Analytical root is not exact");
    require(roots({1, 0, 1}).empty() && roots({0, 0, 0}).empty(),
            "Complex roots or zero polynomials invented isolated roots");
    const auto irrational = roots({Rational(-1, 8), 0, 1});
    const ExactRoot zero{0, 0, 0}, positive = irrational[0];
    const auto middle = separator(zero, positive);
    require(compare({middle, 0, 0}, zero) > 0 &&
                compare({middle, 0, 0}, positive) < 0,
            "Rational section separator is outside its exact interval");
    const ExactRoot tiny{binary(std::numeric_limits<double>::denorm_min()), 0, 0};
    require(separator(zero, tiny) > 0, "Tiny exact interval collapsed to zero");
    bool rejected = false;
    try {
      binary(std::numeric_limits<double>::infinity());
    } catch (const std::invalid_argument &) {
      rejected = true;
    }
    require(rejected, "Nonfinite exact input must be rejected");
    std::cout << "PASS binary rationals and exact quadratic radical predicates\n";
  } catch (const std::exception &error) {
    std::cerr << "FAIL: " << error.what() << '\n';
    return 1;
  }
}
