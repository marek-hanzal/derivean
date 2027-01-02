#pragma once

#include <algorithm>
#include <cctype>
#include <cerrno>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>

namespace derivean::render::device {

[[nodiscard]] inline bool parseStrictSignedLong(const char* rawText, const char* logPrefix, const char* flagName,
                                                long& parsedOut) noexcept {
    if (rawText == nullptr || rawText[0] == '\0') {
        std::fprintf(stderr, "%s Invalid empty integer for %s.\n", logPrefix, flagName);
        return false;
    }
    errno = 0;
    char* endPointer = nullptr;
    const long parsedValue = std::strtol(rawText, &endPointer, 10);
    if (errno != 0 || endPointer == rawText || *endPointer != '\0') {
        std::fprintf(stderr, "%s Invalid integer for %s: %s\n", logPrefix, flagName, rawText);
        return false;
    }
    parsedOut = parsedValue;
    return true;
}

[[nodiscard]] inline bool parseStrictUnsignedInteger64(const char* rawText, const char* logPrefix, const char* flagName,
                                                       std::uint64_t& parsedOut) noexcept {
    if (rawText == nullptr || rawText[0] == '\0' || !std::isdigit(static_cast<unsigned char>(rawText[0]))) {
        std::fprintf(stderr, "%s Invalid unsigned integer for %s: %s\n", logPrefix, flagName,
                     rawText != nullptr ? rawText : "");
        return false;
    }
    errno = 0;
    char* endPointer = nullptr;
    const unsigned long long parsedValue = std::strtoull(rawText, &endPointer, 10);
    if (errno != 0 || endPointer == rawText || *endPointer != '\0') {
        std::fprintf(stderr, "%s Invalid unsigned integer for %s: %s\n", logPrefix, flagName, rawText);
        return false;
    }
    parsedOut = static_cast<std::uint64_t>(parsedValue);
    return true;
}

[[nodiscard]] inline bool parseStrictFiniteFloat(const char* rawText, const char* logPrefix, const char* flagName,
                                                 float& parsedOut) noexcept {
    if (rawText == nullptr || rawText[0] == '\0') {
        std::fprintf(stderr, "%s Invalid empty number for %s.\n", logPrefix, flagName);
        return false;
    }
    errno = 0;
    char* endPointer = nullptr;
    const float parsedValue = std::strtof(rawText, &endPointer);
    if (errno != 0 || endPointer == rawText || *endPointer != '\0' || !std::isfinite(parsedValue)) {
        std::fprintf(stderr, "%s Invalid finite number for %s: %s\n", logPrefix, flagName, rawText);
        return false;
    }
    parsedOut = parsedValue;
    return true;
}

[[nodiscard]] inline bool parseClampedViewportDimension(const char* rawText, const char* logPrefix,
                                                        const char* flagName, long minimumPixels,
                                                        std::uint32_t& dimensionOut) noexcept {
    long parsedPixels = 0;
    if (!parseStrictSignedLong(rawText, logPrefix, flagName, parsedPixels)) {
        return false;
    }
    dimensionOut = static_cast<std::uint32_t>(std::max(minimumPixels, parsedPixels));
    return true;
}

} // namespace derivean::render::device
