#pragma once

#include <cstdint>
#include <string_view>

namespace derivean::app {

// Shared planetary age bounds (matches runtime world loader).
inline constexpr double kMinWorldAgeYears = 0.0;
inline constexpr double kMaxWorldAgeYears = 5.0e9;

// Parses user seed input: numeric seeds map directly (0 -> 1); arbitrary text hashes deterministically.
uint64_t parseSeedInput(std::string_view text, uint64_t fallback = 42);

// Parses user planetary age input (default unit Gyr, supports Gyr/Myr/kyr/yr suffixes and a single ',' decimal).
// Rejects unknown trailing units or malformed numbers by returning `fallbackYears`.
double parseAgeYearsInput(std::string_view text, double fallbackYears = 4.6e9);

} // namespace derivean::app
