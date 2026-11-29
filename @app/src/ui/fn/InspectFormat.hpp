#pragma once

#include "game/type/Game.hpp"

#include <array>
#include <cstdint>
#include <string>
#include <string_view>

namespace derivean::app {

struct EpochPreset {
    const char* shortLabel;
    const char* fullLabel;
    double ageYears;
};

inline constexpr std::array<EpochPreset, 5> kEpochPresets{{
    {"5 Myr", "Hadean Magma (5 Myr)", 5.0e6},
    {"80 Myr", "Early Ocean (80 Myr)", 80.0e6},
    {"1.5 Gyr", "Archean (1.5 Gyr)", 1.5e9},
    {"3.0 Gyr", "Proterozoic (3.0 Gyr)", 3.0e9},
    {"4.6 Gyr", "Present Earth (4.6 Gyr)", 4.6e9},
}};

// Formats a planetary age in years as a compact human-readable label (e.g. "5 Myr", "4.6 Gyr").
std::string formatEpochLabel(double ageYears);

// Parses user seed input: numeric seeds map directly (0 -> 1); arbitrary text hashes deterministically.
uint64_t parseSeedInput(std::string_view text, uint64_t fallback = 42);

// Parses user planetary age input (default unit Gyr, supports Myr/Gyr/kyr/yr suffixes and ',' decimal separator).
double parseAgeYearsInput(std::string_view text, double fallbackYears = 4.6e9);

// Returns the index [0..4] of the preset closest to `ageYears` in log-time space.
int nearestEpochPreset(double ageYears);

// Escapes `&`, `<`, `>` for safe insertion into RmlUi InnerRML.
std::string escapeRml(std::string_view text);

// Formats a live `@engine::Inspection` vector into grouped, RmlUi-safe monospace markup.
std::string formatInspectionRml(const derivean::Inspection& record);

} // namespace derivean::app
