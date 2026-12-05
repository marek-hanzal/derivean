#pragma once

#include "game/type/Game.hpp"

#include <string>
#include <string_view>

namespace derivean::app {

// Formats a planetary age in years as a compact human-readable label (e.g. "5 Myr", "4.60 Gyr").
std::string formatEpochLabel(double ageYears);

// Escapes `&`, `<`, `>` for safe insertion into RmlUi InnerRML.
std::string escapeRml(std::string_view text);

// Formats a live `@engine::Inspection` vector into grouped, RmlUi-safe monospace markup.
std::string formatInspectionRml(const derivean::Inspection& record);

// Formats a copy-pasteable single-line `terra probe` diagnostic locator command.
// Always includes full-precision `--age` and `--at` so an older nearest checkpoint advances to exact target age.
std::string formatDiagnosticLocator(uint64_t seed, double ageYears, double latDeg, double lonDeg,
                                    std::string_view checkpointPath = {});

} // namespace derivean::app
