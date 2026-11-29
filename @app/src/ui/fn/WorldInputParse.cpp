#include "ui/fn/WorldInputParse.hpp"

#include <algorithm>
#include <cctype>
#include <cmath>
#include <cstdlib>
#include <limits>
#include <string>

namespace derivean::app {

uint64_t parseSeedInput(std::string_view text, uint64_t fallback) {
    size_t b = 0, e = text.size();
    while (b < e && std::isspace(static_cast<unsigned char>(text[b]))) ++b;
    while (e > b && std::isspace(static_cast<unsigned char>(text[e - 1]))) --e;
    if (b == e) return fallback == 0 ? 1 : fallback;
    const std::string_view trimmed = text.substr(b, e - b);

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
    if (allDigits) return val == 0 ? 1 : val;

    // Deterministic 64-bit FNV-1a hash for arbitrary text seeds.
    uint64_t h = 14695981039346656037ULL;
    for (char ch : trimmed) {
        h ^= uint64_t(static_cast<unsigned char>(ch));
        h *= 1099511628211ULL;
    }
    return h == 0 ? 1 : h;
}

double parseAgeYearsInput(std::string_view text, double fallbackYears) {
    size_t b = 0, e = text.size();
    while (b < e && std::isspace(static_cast<unsigned char>(text[b]))) ++b;
    while (e > b && std::isspace(static_cast<unsigned char>(text[e - 1]))) --e;
    if (b == e) return fallbackYears;

    std::string norm(text.substr(b, e - b));
    // Allow at most a single decimal comma (reject thousand-grouped "1,000,000" or mixed "1,000.5").
    size_t commaCount = 0;
    size_t dotCount = 0;
    for (char ch : norm) {
        if (ch == ',') ++commaCount;
        else if (ch == '.') ++dotCount;
    }
    if (commaCount > 1 || (commaCount == 1 && dotCount > 0)) return fallbackYears;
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
    if (endPtr == norm.c_str() || !std::isfinite(num) || num < 0.0) return fallbackYears;

    while (*endPtr && std::isspace(static_cast<unsigned char>(*endPtr))) ++endPtr;
    std::string unit;
    while (*endPtr && !std::isspace(static_cast<unsigned char>(*endPtr))) {
        unit.push_back(char(std::tolower(static_cast<unsigned char>(*endPtr))));
        ++endPtr;
    }
    while (*endPtr && std::isspace(static_cast<unsigned char>(*endPtr))) ++endPtr;
    if (*endPtr != '\0') return fallbackYears; // Reject extra trailing tokens.

    double scale = 1.0e9; // Default unit is Gyr (e.g. "4.6" -> 4.6 Gyr).
    if (!unit.empty()) {
        if (unit == "g" || unit == "ga" || unit == "gy" || unit == "gyr" || unit == "gyrs") scale = 1.0e9;
        else if (unit == "m" || unit == "ma" || unit == "my" || unit == "myr" || unit == "myrs") scale = 1.0e6;
        else if (unit == "k" || unit == "ka" || unit == "ky" || unit == "kyr" || unit == "kyrs") scale = 1.0e3;
        else if (unit == "y" || unit == "a" || unit == "yr" || unit == "yrs") scale = 1.0;
        else return fallbackYears;
    }
    return std::clamp(num * scale, kMinWorldAgeYears, kMaxWorldAgeYears);
}

} // namespace derivean::app
