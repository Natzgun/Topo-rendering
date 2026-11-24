#include "topology/medical/MedicalModes.hpp"
#include <stdexcept>
#include <string>

namespace topology {

bool medicalModeSupported(int mode) {
  for (const auto &option : medicalModeOptions)
    if (option.mode == mode) return true;
  return false;
}

const char *medicalModeLabel(int mode) {
  for (const auto &option : medicalModeOptions)
    if (option.mode == mode) return option.label;
  throw std::invalid_argument("Unsupported medical topology mode " + std::to_string(mode));
}

int parseMedicalMode(std::string_view text) {
  for (const auto &option : medicalModeOptions)
    if (text == option.cli) return option.mode;
  if (text == "mapper" || text == "reeb" || text == "reeb-preview")
    throw std::invalid_argument("Mapper and the Reeb graph were removed from the medical viewer; "
                                "use --medical-mode merge|split|contour|trilinear (they remain in --mode for surfaces)");
  throw std::invalid_argument("Expected --medical-mode merge|split|contour|trilinear");
}

} // namespace topology
