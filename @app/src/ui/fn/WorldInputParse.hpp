#pragma once

#include <cstdint>
#include <functional>
#include <optional>
#include <string>
#include <string_view>

namespace derivean::app {

// Shared planetary age bounds (matches runtime world loader; extends to TRGB
// planetary remelting at ~12.2 Gyr per Schröder & Connon Smith 2008).
inline constexpr double kMinWorldAgeYears = 0.0;
inline constexpr double kMaxWorldAgeYears = 12.2e9;

enum class SeedParseError : uint8_t {
    None = 0,
    Empty,
};

struct SeedParseResult {
    bool ok{false};
    uint64_t seed{0};
    SeedParseError error{SeedParseError::None};
    std::string message;
};

enum class AgeParseError : uint8_t {
    None = 0,
    Empty,
    InvalidNumber,
    Negative,
    InvalidUnit,
    TrailingTokens,
    OutOfRange,
};

struct AgeParseResult {
    bool ok{false};
    double ageYears{0.0};
    AgeParseError error{AgeParseError::None};
    std::string message;
};

// Parses user seed input strictly: numeric seeds map directly (0 -> 1); arbitrary non-empty text
// hashes deterministically via 64-bit FNV-1a; empty/whitespace-only input returns an error instead
// of silently substituting a fallback seed.
SeedParseResult parseSeedInput(std::string_view text);

// Parses user planetary age input strictly (default unit Gyr; supports Gyr/Myr/kyr/yr suffixes and
// a single ',' decimal). Rejects empty strings, malformed/non-finite/hex numbers, negative values,
// unknown units, extra trailing tokens (e.g. "500 Myr foo"), and out-of-range ages (> 12.2 Gyr).
AgeParseResult parseAgeYearsInput(std::string_view text);

// Authoritative startup/pause world-form validation state shared by GameUi and unit tests.
struct WorldFormState {
    uint64_t stagedSeed{42};
    double stagedAgeYears{4.6e9};
    std::string seedError;
    std::string ageError;
    bool open{false};
};

// Opens or resets the world form to the active session's seed/age and clears any stale field errors.
void resetWorldForm(WorldFormState& form, uint64_t seed, double ageYears, bool open = true);

// Applies an age preset button (100 Myr, 500 Myr, 1 Gyr, 4.6 Gyr) and clears ageError.
void applyWorldFormAgePreset(WorldFormState& form, double ageYears);

// Applies a generated seed (e.g. Randomize button) and clears seedError.
void applyWorldFormSeed(WorldFormState& form, uint64_t seed);

// Live edit handlers: clear field errors as soon as valid input is entered (or keep visible until fixed).
void onWorldFormSeedChanged(WorldFormState& form, std::string_view seedText);
std::optional<double> onWorldFormAgeChanged(WorldFormState& form, std::string_view ageText);

// Validates both inputs and fires `onBuildWorld(seed, ageYears)` only when both are valid.
// On invalid input, keeps `form.open` true, populates `seedError`/`ageError`, preserves staged
// values without silently substituting them, and returns false without calling `onBuildWorld`.
bool submitWorldForm(WorldFormState& form, std::string_view seedText, std::string_view ageText,
                     const std::function<void(uint64_t, double)>& onBuildWorld);

} // namespace derivean::app
