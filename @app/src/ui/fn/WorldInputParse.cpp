#include "ui/fn/WorldInputParse.hpp"

#include <algorithm>
#include <cctype>
#include <cmath>
#include <cstdlib>
#include <limits>
#include <string>

namespace derivean::app {
namespace {

std::string_view trimAscii(std::string_view text) {
    size_t b = 0, e = text.size();
    while (b < e && std::isspace(static_cast<unsigned char>(text[b]))) ++b;
    while (e > b && std::isspace(static_cast<unsigned char>(text[e - 1]))) --e;
    return text.substr(b, e - b);
}

bool hasHexFloatPrefix(std::string_view s) {
    size_t i = 0;
    if (i < s.size() && (s[i] == '+' || s[i] == '-')) ++i;
    return (i + 1 < s.size()) && s[i] == '0' && (s[i + 1] == 'x' || s[i + 1] == 'X');
}

} // namespace

SeedParseResult parseSeedInput(std::string_view text) {
    const std::string_view trimmed = trimAscii(text);
    if (trimmed.empty()) {
        return {false, 0, SeedParseError::Empty, "Enter a seed or click Randomize."};
    }

    bool allDigits = true;
    uint64_t val = 0;
    for (char ch : trimmed) {
        if (ch < '0' || ch > '9') {
            allDigits = false;
            break;
        }
        const uint64_t digit = uint64_t(ch - '0');
        if (val > (std::numeric_limits<uint64_t>::max() - digit) / 10ULL) {
            allDigits = false;
            break;
        }
        val = val * 10ULL + digit;
    }
    if (allDigits) {
        return {true, val == 0 ? 1 : val, SeedParseError::None, {}};
    }

    // Deterministic 64-bit FNV-1a hash for arbitrary text seeds.
    uint64_t h = 14695981039346656037ULL;
    for (char ch : trimmed) {
        h ^= uint64_t(static_cast<unsigned char>(ch));
        h *= 1099511628211ULL;
    }
    return {true, h == 0 ? 1 : h, SeedParseError::None, {}};
}

AgeParseResult parseAgeYearsInput(std::string_view text) {
    const std::string_view trimmed = trimAscii(text);
    if (trimmed.empty()) {
        return {false, 0.0, AgeParseError::Empty, "Enter a planetary age (0 yr to 12.2 Gyr)."};
    }

    std::string norm(trimmed);
    // Allow at most a single decimal comma (reject thousand-grouped "1,000,000", mixed "1,000.5", or "1.2.3").
    size_t commaCount = 0;
    size_t dotCount = 0;
    for (char ch : norm) {
        if (ch == ',') ++commaCount;
        else if (ch == '.') ++dotCount;
    }
    if (dotCount > 1 || commaCount > 1 || (commaCount == 1 && dotCount > 0) || hasHexFloatPrefix(norm)) {
        return {false, 0.0, AgeParseError::InvalidNumber, "Enter a valid number (e.g. 500 Myr or 4.6 Gyr)."};
    }
    if (commaCount == 1) {
        for (char& ch : norm) {
            if (ch == ',') {
                ch = '.';
                break;
            }
        }
    }

    char* endPtr = nullptr;
    const double num = std::strtod(norm.c_str(), &endPtr);
    if (endPtr == norm.c_str() || !std::isfinite(num)) {
        return {false, 0.0, AgeParseError::InvalidNumber, "Enter a valid number (e.g. 500 Myr or 4.6 Gyr)."};
    }
    if (num < 0.0 || norm[0] == '-') {
        return {false, 0.0, AgeParseError::Negative, "Age cannot be negative (0 yr to 12.2 Gyr)."};
    }

    while (*endPtr && std::isspace(static_cast<unsigned char>(*endPtr))) ++endPtr;
    std::string unit;
    while (*endPtr && !std::isspace(static_cast<unsigned char>(*endPtr))) {
        unit.push_back(char(std::tolower(static_cast<unsigned char>(*endPtr))));
        ++endPtr;
    }
    while (*endPtr && std::isspace(static_cast<unsigned char>(*endPtr))) ++endPtr;

    double scale = 1.0e9; // Default unit is Gyr (e.g. "4.6" -> 4.6 Gyr).
    if (!unit.empty()) {
        if (unit == "g" || unit == "ga" || unit == "gy" || unit == "gyr" || unit == "gyrs") scale = 1.0e9;
        else if (unit == "m" || unit == "ma" || unit == "my" || unit == "myr" || unit == "myrs") scale = 1.0e6;
        else if (unit == "k" || unit == "ka" || unit == "ky" || unit == "kyr" || unit == "kyrs") scale = 1.0e3;
        else if (unit == "y" || unit == "a" || unit == "yr" || unit == "yrs") scale = 1.0;
        else {
            return {false, 0.0, AgeParseError::InvalidUnit, "Unknown age unit. Use Gyr, Myr, kyr, or yr."};
        }
    }
    if (*endPtr != '\0') {
        return {false, 0.0, AgeParseError::TrailingTokens, "Unexpected extra text after age (e.g. 500 Myr)."};
    }

    const double totalYears = num * scale;
    if (!std::isfinite(totalYears) || totalYears < kMinWorldAgeYears || totalYears > kMaxWorldAgeYears) {
        return {false, 0.0, AgeParseError::OutOfRange, "Age must be between 0 yr and 12.2 Gyr."};
    }
    return {true, totalYears, AgeParseError::None, {}};
}

void resetWorldForm(WorldFormState& form, uint64_t seed, double ageYears, bool open) {
    form.stagedSeed = seed == 0 ? 1 : seed;
    form.stagedAgeYears = std::isfinite(ageYears)
        ? std::clamp(ageYears, kMinWorldAgeYears, kMaxWorldAgeYears)
        : 4.6e9;
    form.seedError.clear();
    form.ageError.clear();
    form.open = open;
}

void applyWorldFormAgePreset(WorldFormState& form, double ageYears) {
    form.stagedAgeYears = std::clamp(ageYears, kMinWorldAgeYears, kMaxWorldAgeYears);
    form.ageError.clear();
}

void applyWorldFormSeed(WorldFormState& form, uint64_t seed) {
    form.stagedSeed = seed == 0 ? 1 : seed;
    form.seedError.clear();
}

void onWorldFormSeedChanged(WorldFormState& form, std::string_view seedText) {
    if (form.seedError.empty()) return;
    const SeedParseResult res = parseSeedInput(seedText);
    if (res.ok) form.seedError.clear();
    else form.seedError = res.message;
}

std::optional<double> onWorldFormAgeChanged(WorldFormState& form, std::string_view ageText) {
    const AgeParseResult res = parseAgeYearsInput(ageText);
    if (!form.ageError.empty()) {
        if (res.ok) form.ageError.clear();
        else form.ageError = res.message;
    }
    return res.ok ? std::optional<double>(res.ageYears) : std::nullopt;
}

bool submitWorldForm(WorldFormState& form, std::string_view seedText, std::string_view ageText,
                     const std::function<void(uint64_t, double)>& onBuildWorld) {
    if (!form.open) return false;
    const SeedParseResult seedRes = parseSeedInput(seedText);
    const AgeParseResult ageRes = parseAgeYearsInput(ageText);
    form.seedError = seedRes.ok ? std::string{} : seedRes.message;
    form.ageError = ageRes.ok ? std::string{} : ageRes.message;
    if (!seedRes.ok || !ageRes.ok) {
        return false;
    }
    form.stagedSeed = seedRes.seed;
    form.stagedAgeYears = ageRes.ageYears;
    if (onBuildWorld) onBuildWorld(form.stagedSeed, form.stagedAgeYears);
    return true;
}

} // namespace derivean::app
