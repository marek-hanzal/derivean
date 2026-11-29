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

} // namespace derivean::app
