#pragma once
#include <array>
#include <string_view>

namespace topology {

// Medical topology algorithms offered by the viewer. The numbers are historical
// and appear in cache keys and tests, so they are never renumbered: 0 (Mapper)
// and 3 (Reeb graph) were removed from the medical viewer; 4 is TTK's PL contour tree.
struct MedicalModeOption {
  int mode;
  const char *cli, *label;
};
inline constexpr std::array<MedicalModeOption, 4> medicalModeOptions{{
    {5, "trilinear", "Contour tree (trilinear, Weber)"},
    {4, "contour", "Contour tree (TTK, PL)"},
    {1, "merge", "Merge tree (TTK)"},
    {2, "split", "Split tree (TTK)"},
}};

bool medicalModeSupported(int mode);
// Label of a supported mode; throws std::invalid_argument otherwise.
const char *medicalModeLabel(int mode);
// Parses a --medical-mode value. Mapper and Reeb get an explicit removal message.
int parseMedicalMode(std::string_view text);

} // namespace topology
