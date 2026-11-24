// WP0: the medical viewer offers only the contour tree (trilinear) and the
// TTK merge/split trees. Mapper and Reeb remain in the teaching surfaces.
#include "topology/medical/MedicalModes.hpp"
#include <iostream>
#include <stdexcept>
#include <string>

using namespace topology;
namespace {
int failures = 0;
void check(bool condition, const std::string &message) {
  if (!condition) {
    ++failures;
    std::cerr << "FAIL: " << message << '\n';
  }
}
std::string rejection(const std::string &text) {
  try {
    parseMedicalMode(text);
  } catch (const std::invalid_argument &e) {
    return e.what();
  }
  return {};
}
} // namespace

int main() {
  check(medicalModeOptions.size() == 4, "exactly four medical algorithms are offered");
  check(medicalModeOptions[0].mode == 5 && medicalModeOptions[1].mode == 4 && medicalModeOptions[2].mode == 1 &&
            medicalModeOptions[3].mode == 2,
        "offered modes keep their historical numbers: trilinear (Weber) 5, TTK contour tree 4, merge 1, split 2");
  for (const auto &option : medicalModeOptions)
    check(parseMedicalMode(option.cli) == option.mode, std::string("CLI round trip for ") + option.cli);

  for (const char *removed : {"mapper", "reeb", "reeb-preview"}) {
    const auto message = rejection(removed);
    check(message.find("removed from the medical viewer") != std::string::npos,
          std::string("explicit removal message for ") + removed + ": '" + message + "'");
  }
  check(rejection("bogus").find("Expected --medical-mode merge|split|contour|trilinear") != std::string::npos,
        "unknown modes list only the supported medical algorithms");
  check(parseMedicalMode("contour") == 4, "the TTK PL contour tree is offered again as mode 4");

  for (int mode : {1, 2, 4, 5}) check(medicalModeSupported(mode), "supported mode " + std::to_string(mode));
  for (int mode : {-1, 0, 3, 6}) check(!medicalModeSupported(mode), "unsupported mode " + std::to_string(mode));
  check(medicalModeLabel(5) == std::string("Contour tree (trilinear, Weber)"), "label of the Weber trilinear mode");
  check(medicalModeLabel(4) == std::string("Contour tree (TTK, PL)"), "label of the TTK contour tree");

  if (failures) return 1;
  std::cout << "PASS medical modes: trilinear (Weber), TTK contour tree, merge and split\n";
  return 0;
}
