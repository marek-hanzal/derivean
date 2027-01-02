#include "planet-generation/fn/ParsePlanetGenerationArguments.hpp"

#include "planet-persistence/constant/PlanetArchiveConstants.hpp"

#include <cctype>
#include <charconv>
#include <cmath>
#include <cstddef>
#include <cstdlib>
#include <format>

namespace derivean::application::planetGeneration {
namespace {

constexpr double sandboxShowcaseDefaultPotentialTemperatureKelvin = 1620.0;

template <typename UnsignedInteger>
[[nodiscard]] std::optional<UnsignedInteger> parseUnsignedInteger(std::string_view text) noexcept {
    if (text.empty()) {
        return std::nullopt;
    }
    UnsignedInteger parsed = 0U;
    const auto result = std::from_chars(text.data(), text.data() + text.size(), parsed);
    if (result.ec != std::errc{} || result.ptr != text.data() + text.size()) {
        return std::nullopt;
    }
    return parsed;
}

[[nodiscard]] std::optional<double> parseFiniteDouble(std::string_view text) {
    if (text.empty() || std::isspace(static_cast<unsigned char>(text.front())) != 0) {
        return std::nullopt;
    }
    std::string owned(text);
    char* endPointer = nullptr;
    const double parsed = std::strtod(owned.c_str(), &endPointer);
    if (endPointer != owned.c_str() + owned.size() || !std::isfinite(parsed)) {
        return std::nullopt;
    }
    return parsed;
}

} // namespace

void printPlanetGenerationUsage(std::FILE* outputStream) {
    std::fprintf(
        outputStream,
        "Usage:\n"
        "  derivean --generate-planet --out <file.drvplanet> [options]\n"
        "  derivean --generate-planet --inspect <file.drvplanet> [--verify-step <step>] [--no-verify-load]\n\n"
        "Generation options:\n"
        "  --seed <uint64>                Planetary seed (default: 42)\n"
        "  --refinements <1..9>           Icosahedral Voronoi subdivision level (default: 6 -> 40,962 columns)\n"
        "  --step-count <uint64>          Total Deep Time steps (default: 4568 -> 4.568 Gyr)\n"
        "  --target-step <uint64>         Final generated step (default: equals --step-count)\n"
        "  --checkpoint-myr <uint64>      Periodic Deep Time checkpoint interval in Myr, 0=final only (default: 250)\n"
        "  --mixing-amplitude <double>    Initial thermal mixing amplitude in [0, 1] (default: 0.05)\n"
        "  --mass-kg <double>             Planetary mass in kg (default: 5.97217e24)\n"
        "  --iron-fraction <double>       Core iron mass fraction in [0.05, 0.75] (default: 0.30)\n"
        "  --temperature-kelvin <double>  Initial mantle potential temperature in K (default: 2400)\n"
        "  --compression-level <1..19>    Zstandard compression level (default: 3)\n"
        "  --threads <uint32>             Worker thread count (default: matches desktop Deep Time workers)\n"
        "  --no-atmosphere                Disable coupled atmosphere evolution\n"
        "  --no-biosphere                 Disable coupled biosphere evolution\n"
        "  --sandbox                      Generate deterministic Sandbox showcase planet\n"
        "  --quiet                        Suppress per-checkpoint progress output\n");
}

std::expected<PlanetGenerationCommand, std::string> parsePlanetGenerationArguments(
    std::span<const std::string_view> arguments) {
    using namespace engine::planetPersistence;

    PlanetGenerationCommand command{};
    command.generationRequest.printProgress = true;
    bool explicitTargetStep = false;
    bool explicitPotentialTemperature = false;

    for (std::size_t argumentIndex = 0U; argumentIndex < arguments.size(); ++argumentIndex) {
        const std::string_view argument = arguments[argumentIndex];
        auto requireValue = [&](std::string_view optionName) -> std::expected<std::string_view, std::string> {
            if (argumentIndex + 1U >= arguments.size()) {
                return std::unexpected(std::format("Missing value for {}", optionName));
            }
            return arguments[++argumentIndex];
        };
        auto parseUnsignedOption =
            [&]<typename UnsignedInteger>(std::string_view optionName,
                                          UnsignedInteger& target) -> std::expected<void, std::string> {
            auto value = requireValue(optionName);
            if (!value) {
                return std::unexpected(std::move(value.error()));
            }
            auto parsed = parseUnsignedInteger<UnsignedInteger>(*value);
            if (!parsed) {
                return std::unexpected(std::format("Invalid {} value '{}'", optionName, *value));
            }
            target = *parsed;
            return {};
        };
        auto parseDoubleOption = [&](std::string_view optionName, double& target) -> std::expected<void, std::string> {
            auto value = requireValue(optionName);
            if (!value) {
                return std::unexpected(std::move(value.error()));
            }
            auto parsed = parseFiniteDouble(*value);
            if (!parsed) {
                return std::unexpected(std::format("Invalid {} value '{}'", optionName, *value));
            }
            target = *parsed;
            return {};
        };

        if (argument == "--help" || argument == "-h") {
            command.showHelp = true;
            return command;
        }
        if (argument == "--inspect") {
            auto value = requireValue(argument);
            if (!value) {
                return std::unexpected(std::move(value.error()));
            }
            command.inspectArchivePath = std::filesystem::path(*value);
        } else if (argument == "--verify-step") {
            std::uint64_t stepValue = 0U;
            if (auto status = parseUnsignedOption(argument, stepValue); !status) {
                return std::unexpected(std::move(status.error()));
            }
            command.verifyCheckpointStep = stepValue;
        } else if (argument == "--no-verify-load") {
            command.benchmarkLoad = false;
        } else if (argument == "--out") {
            auto value = requireValue(argument);
            if (!value) {
                return std::unexpected(std::move(value.error()));
            }
            command.generationRequest.outputArchivePath = std::filesystem::path(*value);
        } else if (argument == "--seed") {
            if (auto status = parseUnsignedOption(argument, command.generationRequest.configuration.seed); !status) {
                return std::unexpected(std::move(status.error()));
            }
        } else if (argument == "--refinements") {
            if (auto status = parseUnsignedOption(argument, command.generationRequest.configuration.surfaceRefinements);
                !status) {
                return std::unexpected(std::move(status.error()));
            }
        } else if (argument == "--step-count") {
            if (auto status = parseUnsignedOption(argument, command.generationRequest.configuration.stepCount);
                !status) {
                return std::unexpected(std::move(status.error()));
            }
        } else if (argument == "--target-step") {
            if (auto status = parseUnsignedOption(argument, command.generationRequest.configuration.targetStep);
                !status) {
                return std::unexpected(std::move(status.error()));
            }
            explicitTargetStep = true;
        } else if (argument == "--checkpoint-myr") {
            if (auto status = parseUnsignedOption(argument, command.generationRequest.checkpointIntervalMegayears);
                !status) {
                return std::unexpected(std::move(status.error()));
            }
        } else if (argument == "--mixing-amplitude") {
            if (auto status = parseDoubleOption(argument, command.generationRequest.configuration.mixingAmplitude);
                !status) {
                return std::unexpected(std::move(status.error()));
            }
        } else if (argument == "--mass-kg") {
            if (auto status = parseDoubleOption(argument, command.generationRequest.configuration.massKilograms);
                !status) {
                return std::unexpected(std::move(status.error()));
            }
        } else if (argument == "--iron-fraction") {
            if (auto status = parseDoubleOption(argument, command.generationRequest.configuration.ironMassFraction);
                !status) {
                return std::unexpected(std::move(status.error()));
            }
        } else if (argument == "--temperature-kelvin") {
            if (auto status =
                    parseDoubleOption(argument, command.generationRequest.configuration.potentialTemperatureKelvin);
                !status) {
                return std::unexpected(std::move(status.error()));
            }
            explicitPotentialTemperature = true;
        } else if (argument == "--compression-level") {
            unsigned compressionLevel = 0U;
            if (auto status = parseUnsignedOption(argument, compressionLevel); !status) {
                return std::unexpected(std::move(status.error()));
            }
            if (compressionLevel < static_cast<unsigned>(minimumArchiveCompressionLevel) ||
                compressionLevel > static_cast<unsigned>(maximumArchiveCompressionLevel)) {
                return std::unexpected("Invalid --compression-level value (expected 1..19)");
            }
            command.generationRequest.compressionLevel = static_cast<int>(compressionLevel);
        } else if (argument == "--threads") {
            if (auto status = parseUnsignedOption(argument, command.generationRequest.workerThreadCount); !status) {
                return std::unexpected(std::move(status.error()));
            }
            if (command.generationRequest.workerThreadCount == 0U) {
                return std::unexpected("--threads must be at least 1");
            }
        } else if (argument == "--no-atmosphere") {
            command.generationRequest.configuration.enableAtmosphere = false;
        } else if (argument == "--no-biosphere") {
            command.generationRequest.configuration.enableBiosphere = false;
        } else if (argument == "--sandbox") {
            command.generationRequest.configuration.initializationMode =
                engine::planetRun::PlanetInitializationMode::SandboxShowcase;
        } else if (argument == "--quiet") {
            command.generationRequest.printProgress = false;
        } else {
            return std::unexpected(std::format("Unknown option '{}'", argument));
        }
    }

    if (command.inspectArchivePath.has_value() && !command.generationRequest.outputArchivePath.empty()) {
        return std::unexpected("Specify either --out or --inspect, not both");
    }
    if (command.verifyCheckpointStep.has_value() && !command.inspectArchivePath.has_value()) {
        return std::unexpected("--verify-step requires --inspect");
    }
    if (command.generationRequest.configuration.initializationMode ==
            engine::planetRun::PlanetInitializationMode::SandboxShowcase &&
        !explicitPotentialTemperature) {
        command.generationRequest.configuration.potentialTemperatureKelvin =
            sandboxShowcaseDefaultPotentialTemperatureKelvin;
    }
    if (!command.inspectArchivePath.has_value() && !explicitTargetStep) {
        command.generationRequest.configuration.targetStep = command.generationRequest.configuration.stepCount;
    }
    return command;
}

} // namespace derivean::application::planetGeneration
