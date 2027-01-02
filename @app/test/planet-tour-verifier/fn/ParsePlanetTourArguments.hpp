#pragma once

#include "planet-tour-verifier/schema/PlanetTourConfiguration.hpp"

#include <charconv>
#include <cstdint>
#include <expected>
#include <filesystem>
#include <span>
#include <string>
#include <string_view>
#include <utility>

namespace derivean::application::planetTour {

namespace detail {

[[nodiscard]] inline std::expected<std::uint64_t, std::string> parseUnsignedIntegerArgument(
    std::string_view flagName, std::string_view valueText, std::uint64_t minimumValue, std::uint64_t maximumValue) {
    std::uint64_t parsedValue = 0U;
    const char* const beginPointer = valueText.data();
    const char* const endPointer = valueText.data() + valueText.size();
    const auto [parseEndPointer, errorCode] = std::from_chars(beginPointer, endPointer, parsedValue);
    if (errorCode != std::errc{} || parseEndPointer != endPointer || parsedValue < minimumValue ||
        parsedValue > maximumValue) {
        return std::unexpected("Invalid value for " + std::string(flagName) + ": '" + std::string(valueText) +
                               "' (expected integer in [" + std::to_string(minimumValue) + ", " +
                               std::to_string(maximumValue) + "]).");
    }
    return parsedValue;
}

} // namespace detail

[[nodiscard]] inline std::expected<PlanetTourConfiguration, std::string> parsePlanetTourArguments(
    std::span<const std::string_view> arguments) {
    PlanetTourConfiguration configuration{};
    for (std::size_t argumentIndex = 0U; argumentIndex < arguments.size(); ++argumentIndex) {
        const std::string_view argument = arguments[argumentIndex];
        const auto requireValue = [&](std::string_view flagName) -> std::expected<std::string_view, std::string> {
            if (argumentIndex + 1U >= arguments.size()) {
                return std::unexpected("Missing value after " + std::string(flagName));
            }
            ++argumentIndex;
            return arguments[argumentIndex];
        };

        if (argument == "--help" || argument == "-h") {
            configuration.showHelpAndExit = true;
            return configuration;
        }
        if (argument == "--output-sheet") {
            auto value = requireValue(argument);
            if (!value) {
                return std::unexpected(std::move(value.error()));
            }
            configuration.outputContactSheetPath = std::filesystem::path(*value);
            continue;
        }
        if (argument == "--output-json") {
            auto value = requireValue(argument);
            if (!value) {
                return std::unexpected(std::move(value.error()));
            }
            configuration.outputReportPath = std::filesystem::path(*value);
            continue;
        }
        if (argument == "--save-tiles-dir") {
            auto value = requireValue(argument);
            if (!value) {
                return std::unexpected(std::move(value.error()));
            }
            configuration.individualTilesDirectoryPath = std::filesystem::path(*value);
            continue;
        }
        if (argument == "--archive") {
            auto value = requireValue(argument);
            if (!value) {
                return std::unexpected(std::move(value.error()));
            }
            configuration.archivePath = std::filesystem::path(*value);
            continue;
        }
        if (argument == "--seed") {
            auto value = requireValue(argument);
            if (!value) {
                return std::unexpected(std::move(value.error()));
            }
            auto parsed = detail::parseUnsignedIntegerArgument(argument, *value, 1U, 0xFFFFFFFFFFFFFFFFULL);
            if (!parsed) {
                return std::unexpected(std::move(parsed.error()));
            }
            configuration.planetSeed = *parsed;
            continue;
        }
        if (argument == "--surface-refinements") {
            auto value = requireValue(argument);
            if (!value) {
                return std::unexpected(std::move(value.error()));
            }
            auto parsed = detail::parseUnsignedIntegerArgument(argument, *value, 3U, 7U);
            if (!parsed) {
                return std::unexpected(std::move(parsed.error()));
            }
            configuration.surfaceRefinements = static_cast<unsigned>(*parsed);
            continue;
        }
        if (argument == "--tile-width") {
            auto value = requireValue(argument);
            if (!value) {
                return std::unexpected(std::move(value.error()));
            }
            auto parsed = detail::parseUnsignedIntegerArgument(argument, *value, 160U, 3840U);
            if (!parsed) {
                return std::unexpected(std::move(parsed.error()));
            }
            configuration.tileWidthPixels = static_cast<std::uint32_t>(*parsed);
            continue;
        }
        if (argument == "--tile-height") {
            auto value = requireValue(argument);
            if (!value) {
                return std::unexpected(std::move(value.error()));
            }
            auto parsed = detail::parseUnsignedIntegerArgument(argument, *value, 90U, 2160U);
            if (!parsed) {
                return std::unexpected(std::move(parsed.error()));
            }
            configuration.tileHeightPixels = static_cast<std::uint32_t>(*parsed);
            continue;
        }
        if (argument == "--warmup") {
            auto value = requireValue(argument);
            if (!value) {
                return std::unexpected(std::move(value.error()));
            }
            auto parsed = detail::parseUnsignedIntegerArgument(argument, *value, 1U, 240U);
            if (!parsed) {
                return std::unexpected(std::move(parsed.error()));
            }
            configuration.warmupFrameCount = static_cast<std::uint32_t>(*parsed);
            continue;
        }
        if (argument == "--no-gpu-validation") {
            configuration.enableGpuValidation = false;
            continue;
        }
        return std::unexpected("Unknown planet tour argument: '" + std::string(argument) + "'");
    }
    return configuration;
}

} // namespace derivean::application::planetTour
