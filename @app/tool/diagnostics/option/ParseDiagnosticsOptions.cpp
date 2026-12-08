#include "diagnostics/option/ParseDiagnosticsOptions.hpp"

#include <cerrno>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <limits>
#include <string_view>
#include <utility>

namespace derivean::application::tool {

namespace {

bool parseStrictDouble(const char* token, double& outputValue) noexcept {
    if (token == nullptr || *token == '\0') {
        return false;
    }
    errno = 0;
    char* endPointer = nullptr;
    const double parsed = std::strtod(token, &endPointer);
    if (errno == ERANGE || endPointer == token || *endPointer != '\0' || !std::isfinite(parsed)) {
        return false;
    }
    outputValue = parsed;
    return true;
}

bool parseStrictUnsigned64(const char* token, std::uint64_t& outputValue) noexcept {
    if (token == nullptr || *token == '\0' || token[0] == '-' || token[0] == '+') {
        return false;
    }
    errno = 0;
    char* endPointer = nullptr;
    const unsigned long long parsed = std::strtoull(token, &endPointer, 10);
    if (errno == ERANGE || endPointer == token || *endPointer != '\0') {
        return false;
    }
    outputValue = static_cast<std::uint64_t>(parsed);
    return true;
}

} // namespace

std::optional<DiagnosticsOptions> parseDiagnosticsOptions(int argumentCount, char** argumentValues) {
    DiagnosticsOptions options;
    for (int argumentIndex = 1; argumentIndex < argumentCount; ++argumentIndex) {
        const std::string_view argument(argumentValues[argumentIndex]);
        auto requireValue = [&](const char* optionName) -> const char* {
            if (argumentIndex + 1 >= argumentCount) {
                std::fprintf(stderr, "[diagnostics] Missing value for %s.\n", optionName);
                return nullptr;
            }
            return argumentValues[++argumentIndex];
        };

        if (argument == "--steps") {
            const char* rawValue = requireValue("--steps");
            if (rawValue == nullptr || !parseStrictUnsigned64(rawValue, options.liveStepCount)) {
                std::fprintf(stderr, "[diagnostics] Invalid --steps value: %s\n", rawValue != nullptr ? rawValue : "<missing>");
                return std::nullopt;
            }
        } else if (argument == "--step-seconds") {
            const char* rawValue = requireValue("--step-seconds");
            if (rawValue == nullptr || !parseStrictDouble(rawValue, options.stepDeltaSeconds)) {
                std::fprintf(stderr, "[diagnostics] Invalid --step-seconds value: %s\n", rawValue != nullptr ? rawValue : "<missing>");
                return std::nullopt;
            }
        } else if (argument == "--jump-days") {
            const char* rawValue = requireValue("--jump-days");
            if (rawValue == nullptr || !parseStrictDouble(rawValue, options.jumpDurationDays)) {
                std::fprintf(stderr, "[diagnostics] Invalid --jump-days value: %s\n", rawValue != nullptr ? rawValue : "<missing>");
                return std::nullopt;
            }
        } else if (argument == "--spacing-km") {
            const char* rawValue = requireValue("--spacing-km");
            if (rawValue == nullptr || !parseStrictDouble(rawValue, options.targetCellSpacingKilometers)) {
                std::fprintf(stderr, "[diagnostics] Invalid --spacing-km value: %s\n", rawValue != nullptr ? rawValue : "<missing>");
                return std::nullopt;
            }
        } else if (argument == "--lloyd") {
            std::uint64_t parsedLloyd = 0ULL;
            const char* rawValue = requireValue("--lloyd");
            if (rawValue == nullptr || !parseStrictUnsigned64(rawValue, parsedLloyd) ||
                parsedLloyd > std::numeric_limits<std::uint32_t>::max()) {
                std::fprintf(stderr, "[diagnostics] Invalid --lloyd value: %s\n", rawValue != nullptr ? rawValue : "<missing>");
                return std::nullopt;
            }
            options.lloydRelaxationIterations = static_cast<std::uint32_t>(parsedLloyd);
        } else if (argument == "--seed") {
            const char* rawValue = requireValue("--seed");
            if (rawValue == nullptr || !parseStrictUnsigned64(rawValue, options.randomSeed)) {
                std::fprintf(stderr, "[diagnostics] Invalid --seed value: %s\n", rawValue != nullptr ? rawValue : "<missing>");
                return std::nullopt;
            }
        } else if (argument == "--latitude") {
            const char* rawValue = requireValue("--latitude");
            if (rawValue == nullptr || !parseStrictDouble(rawValue, options.probeLatitudeDegrees)) {
                std::fprintf(stderr, "[diagnostics] Invalid --latitude value: %s\n", rawValue != nullptr ? rawValue : "<missing>");
                return std::nullopt;
            }
        } else if (argument == "--longitude") {
            const char* rawValue = requireValue("--longitude");
            if (rawValue == nullptr || !parseStrictDouble(rawValue, options.probeLongitudeDegrees)) {
                std::fprintf(stderr, "[diagnostics] Invalid --longitude value: %s\n", rawValue != nullptr ? rawValue : "<missing>");
                return std::nullopt;
            }
        } else if (argument == "--ab-experiment") {
            options.runAblationExperiment = true;
        } else if (argument == "--duration-years") {
            const char* rawValue = requireValue("--duration-years");
            if (rawValue == nullptr || !parseStrictDouble(rawValue, options.durationYears) || options.durationYears < 0.0) {
                std::fprintf(stderr, "[diagnostics] Invalid --duration-years value: %s\n", rawValue != nullptr ? rawValue : "<missing>");
                return std::nullopt;
            }
        } else if (argument == "--toggle") {
            const char* rawValue = requireValue("--toggle");
            PhysicsToggleOverride parsedToggle{};
            if (rawValue == nullptr || !parseToggleAssignmentToken(rawValue, parsedToggle)) {
                std::fprintf(
                    stderr,
                    "[diagnostics] Invalid --toggle assignment (expected <name>=<0|1>): %s\n",
                    rawValue != nullptr ? rawValue : "<missing>"
                );
                return std::nullopt;
            }
            options.toggleOverrides.push_back(std::move(parsedToggle));
        } else {
            std::fprintf(stderr, "[diagnostics] Unknown CLI option: %.*s\n", static_cast<int>(argument.size()), argument.data());
            return std::nullopt;
        }
    }

    constexpr double kSecondsPerDay = 86400.0;
    constexpr double kMaximumSupportedJumpDays = 36525000000.0; // 100 Myr geological span
    options.jumpDurationSeconds = options.jumpDurationDays * kSecondsPerDay;
    if (!std::isfinite(options.stepDeltaSeconds) || (options.liveStepCount > 0ULL && options.stepDeltaSeconds <= 0.0) ||
        !std::isfinite(options.jumpDurationDays) || options.jumpDurationDays < 0.0 ||
        !std::isfinite(options.jumpDurationSeconds) || options.jumpDurationDays > kMaximumSupportedJumpDays ||
        !std::isfinite(options.targetCellSpacingKilometers) || options.targetCellSpacingKilometers <= 0.0 ||
        !std::isfinite(options.probeLatitudeDegrees) || std::abs(options.probeLatitudeDegrees) > 90.0 ||
        !std::isfinite(options.probeLongitudeDegrees)) {
        std::fprintf(
            stderr,
            "[diagnostics] Invalid CLI parameters: --step-seconds > 0, 0 <= --jump-days <= %.0f (finite seconds), --spacing-km > 0, |latitude| <= 90.\n",
            kMaximumSupportedJumpDays
        );
        return std::nullopt;
    }

    return options;
}

} // namespace derivean::application::tool
