#pragma once

#include "performance-benchmark/schema/BenchmarkConfiguration.hpp"

#include <charconv>
#include <cstdint>
#include <expected>
#include <span>
#include <string>
#include <string_view>

namespace derivean::application::benchmark {

namespace detail {

[[nodiscard]] inline std::expected<std::uint32_t, std::string> parsePositiveUnsignedInteger(std::string_view rawValue,
                                                                                            std::string_view flagName) {
    std::uint32_t parsed = 0U;
    const char* const beginPointer = rawValue.data();
    const char* const endPointer = rawValue.data() + rawValue.size();
    const auto [stopPointer, errorCode] = std::from_chars(beginPointer, endPointer, parsed);
    if (errorCode != std::errc{} || stopPointer != endPointer || parsed == 0U) {
        return std::unexpected("Flag '" + std::string(flagName) + "' requires a positive integer value.");
    }
    return parsed;
}

[[nodiscard]] inline std::expected<std::uint32_t, std::string> parseNonNegativeUnsignedInteger(
    std::string_view rawValue, std::string_view flagName) {
    std::uint32_t parsed = 0U;
    const char* const beginPointer = rawValue.data();
    const char* const endPointer = rawValue.data() + rawValue.size();
    const auto [stopPointer, errorCode] = std::from_chars(beginPointer, endPointer, parsed);
    if (errorCode != std::errc{} || stopPointer != endPointer) {
        return std::unexpected("Flag '" + std::string(flagName) + "' requires a non-negative integer value.");
    }
    return parsed;
}

} // namespace detail

// Parses command-line arguments for the standalone headless performance benchmark binary.
[[nodiscard]] inline std::expected<BenchmarkConfiguration, std::string> parseBenchmarkArguments(
    std::span<const std::string_view> arguments) {
    BenchmarkConfiguration configuration{};
    for (std::size_t argumentIndex = 0U; argumentIndex < arguments.size(); ++argumentIndex) {
        const std::string_view argument = arguments[argumentIndex];
        const auto requireNextValue = [&](std::string_view flagName) -> std::expected<std::string_view, std::string> {
            if (argumentIndex + 1U >= arguments.size()) {
                return std::unexpected("Missing value for flag '" + std::string(flagName) + "'.");
            }
            return arguments[++argumentIndex];
        };

        if (argument == "--help" || argument == "-h") {
            configuration.showHelpAndExit = true;
            return configuration;
        }
        if (argument == "--output") {
            auto value = requireNextValue(argument);
            if (!value) {
                return std::unexpected(value.error());
            }
            configuration.outputReportPath = std::filesystem::path(*value);
        } else if (argument == "--baseline") {
            auto value = requireNextValue(argument);
            if (!value) {
                return std::unexpected(value.error());
            }
            configuration.baselinePath = std::filesystem::path(*value);
        } else if (argument == "--archive") {
            auto value = requireNextValue(argument);
            if (!value) {
                return std::unexpected(value.error());
            }
            configuration.archivePath = std::filesystem::path(*value);
        } else if (argument == "--width") {
            auto value = requireNextValue(argument);
            if (!value) {
                return std::unexpected(value.error());
            }
            auto parsed = detail::parsePositiveUnsignedInteger(*value, argument);
            if (!parsed) {
                return std::unexpected(parsed.error());
            }
            configuration.resolutionWidthPixels = *parsed;
        } else if (argument == "--height") {
            auto value = requireNextValue(argument);
            if (!value) {
                return std::unexpected(value.error());
            }
            auto parsed = detail::parsePositiveUnsignedInteger(*value, argument);
            if (!parsed) {
                return std::unexpected(parsed.error());
            }
            configuration.resolutionHeightPixels = *parsed;
        } else if (argument == "--frames") {
            auto value = requireNextValue(argument);
            if (!value) {
                return std::unexpected(value.error());
            }
            auto parsed = detail::parsePositiveUnsignedInteger(*value, argument);
            if (!parsed) {
                return std::unexpected(parsed.error());
            }
            configuration.measuredFrameCount = *parsed;
        } else if (argument == "--warmup") {
            auto value = requireNextValue(argument);
            if (!value) {
                return std::unexpected(value.error());
            }
            auto parsed = detail::parseNonNegativeUnsignedInteger(*value, argument);
            if (!parsed) {
                return std::unexpected(parsed.error());
            }
            configuration.warmupFrameCount = *parsed;
        } else if (argument == "--no-gate") {
            configuration.enforceRegressionGate = false;
        } else if (argument == "--update-baseline") {
            configuration.updateBaselineFile = true;
            configuration.enforceRegressionGate = false;
        } else {
            return std::unexpected("Unknown benchmark argument: '" + std::string(argument) + "'.");
        }
    }
    return configuration;
}

} // namespace derivean::application::benchmark
