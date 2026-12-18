// Cohesive Lighthouse profile runner and run.json manifest writer (303 lines): resolves git HEAD revision,
// orchestrates parallel seed exports, validates cross-seed grid parity, and writes the run manifest.
#include "lighthouse/LighthouseExporter.hpp"

#include "crustal-surface/RealPlanetTectonicPlatesTests.hpp"
#include "spherical-multigrid/fn/AcquireSphericalGridHierarchy.hpp"
#include "work-queue/service/WorkQueue.hpp"

#include <algorithm>
#include <charconv>
#include <cmath>
#include <cstdlib>
#include <fstream>
#include <sstream>
#include <string_view>
#include <thread>
#include <utility>

namespace derivean::simulation::test {
namespace {

[[nodiscard]] std::string trimAsciiWhitespace(std::string text) {
    const auto isSpace = [](unsigned char character) noexcept {
        return character == ' ' || character == '\t' || character == '\r' || character == '\n';
    };
    while (!text.empty() && isSpace(static_cast<unsigned char>(text.back()))) {
        text.pop_back();
    }
    std::size_t leadingCount = 0U;
    while (leadingCount < text.size() && isSpace(static_cast<unsigned char>(text[leadingCount]))) {
        ++leadingCount;
    }
    return text.substr(leadingCount);
}

[[nodiscard]] std::optional<std::string> readFirstLineFromFile(const std::filesystem::path& filePath) {
    std::ifstream inputStream(filePath);
    if (!inputStream.is_open()) {
        return std::nullopt;
    }
    std::string line;
    if (!std::getline(inputStream, line)) {
        return std::nullopt;
    }
    return trimAsciiWhitespace(std::move(line));
}

[[nodiscard]] std::string escapeJsonString(const std::string& inputText) {
    std::string escaped;
    escaped.reserve(inputText.size());
    for (const char character : inputText) {
        if (character == '\\' || character == '"') {
            escaped.push_back('\\');
        }
        escaped.push_back(character);
    }
    return escaped;
}

[[nodiscard]] std::vector<std::uint64_t> resolveSeedSelection(const std::vector<std::uint64_t>& defaultSeeds) {
    const char* seedEnvironmentValue = std::getenv("DERIVEAN_LIGHTHOUSE_SEED");
    if (seedEnvironmentValue == nullptr || seedEnvironmentValue[0] == '\0') {
        return defaultSeeds;
    }
    std::vector<std::uint64_t> parsedSeeds;
    std::string_view remaining(seedEnvironmentValue);
    while (!remaining.empty()) {
        const std::size_t commaPosition = remaining.find(',');
        const std::string_view token =
            (commaPosition == std::string_view::npos) ? remaining : remaining.substr(0U, commaPosition);
        std::uint64_t parsedValue = 0ULL;
        const auto [parseEnd, parseError] = std::from_chars(token.data(), token.data() + token.size(), parsedValue);
        if (parseError == std::errc{} && parseEnd == token.data() + token.size()) {
            parsedSeeds.push_back(parsedValue);
        }
        if (commaPosition == std::string_view::npos) {
            break;
        }
        remaining.remove_prefix(commaPosition + 1U);
    }
    return parsedSeeds.empty() ? defaultSeeds : parsedSeeds;
}

} // namespace

std::string resolveLighthouseGitRevision() {
    if (const char* revisionEnvironment = std::getenv("DERIVEAN_LIGHTHOUSE_REVISION");
        revisionEnvironment != nullptr && revisionEnvironment[0] != '\0') {
        return std::string(revisionEnvironment);
    }
    std::error_code pathError;
    std::filesystem::path searchDirectory = std::filesystem::current_path(pathError);
    while (!pathError && !searchDirectory.empty()) {
        const std::filesystem::path gitEntry = searchDirectory / ".git";
        if (std::filesystem::exists(gitEntry, pathError)) {
            std::filesystem::path gitDirectory = gitEntry;
            if (std::filesystem::is_regular_file(gitEntry, pathError)) {
                const auto gitDirectoryLine = readFirstLineFromFile(gitEntry);
                constexpr std::string_view gitDirectoryPrefix = "gitdir: ";
                if (!gitDirectoryLine || !gitDirectoryLine->starts_with(gitDirectoryPrefix)) {
                    return "unknown";
                }
                gitDirectory = gitDirectoryLine->substr(gitDirectoryPrefix.size());
                if (gitDirectory.is_relative()) {
                    gitDirectory = (searchDirectory / gitDirectory).lexically_normal();
                }
            }
            const auto headLine = readFirstLineFromFile(gitDirectory / "HEAD");
            if (!headLine) {
                return "unknown";
            }
            constexpr std::string_view referencePrefix = "ref: ";
            if (!headLine->starts_with(referencePrefix)) {
                return *headLine;
            }
            const std::string referenceName = headLine->substr(referencePrefix.size());
            if (const auto directHash = readFirstLineFromFile(gitDirectory / referenceName)) {
                return *directHash;
            }
            std::filesystem::path commonDirectory = gitDirectory;
            if (const auto commonDirectoryLine = readFirstLineFromFile(gitDirectory / "commondir")) {
                commonDirectory = (gitDirectory / *commonDirectoryLine).lexically_normal();
            }
            if (const auto commonHash = readFirstLineFromFile(commonDirectory / referenceName)) {
                return *commonHash;
            }
            std::ifstream packedReferences(commonDirectory / "packed-refs");
            std::string packedLine;
            while (std::getline(packedReferences, packedLine)) {
                if (packedLine.empty() || packedLine[0] == '#' || packedLine[0] == '^') {
                    continue;
                }
                const std::size_t spacePosition = packedLine.find(' ');
                if (spacePosition != std::string::npos &&
                    trimAsciiWhitespace(packedLine.substr(spacePosition + 1U)) == referenceName) {
                    return packedLine.substr(0U, spacePosition);
                }
            }
            return "unknown";
        }
        const std::filesystem::path parentDirectory = searchDirectory.parent_path();
        if (parentDirectory == searchDirectory) {
            break;
        }
        searchDirectory = parentDirectory;
    }
    return "unknown";
}

bool writeLighthouseRunManifestJson(const std::filesystem::path& outputRootDirectory,
                                    const LighthouseManifestData& manifestData) {
    std::error_code directoryError;
    std::filesystem::create_directories(outputRootDirectory, directoryError);
    if (directoryError) {
        return false;
    }
    std::ostringstream jsonStream;
    jsonStream << "{\n";
    jsonStream << "  \"revision\": \"" << escapeJsonString(manifestData.revision) << "\",\n";
    jsonStream << "  \"seeds\": [";
    for (std::size_t seedIndex = 0U; seedIndex < manifestData.seeds.size(); ++seedIndex) {
        if (seedIndex > 0U) {
            jsonStream << ", ";
        }
        jsonStream << manifestData.seeds[seedIndex];
    }
    jsonStream << "],\n";
    jsonStream << "  \"duration_myr\": " << manifestData.durationMillionYears << ",\n";
    jsonStream << "  \"conditions\": {\n";
    jsonStream << "    \"mantle_level\": " << manifestData.mantleSubdivisionLevel << ",\n";
    jsonStream << "    \"surface_level\": " << manifestData.surfaceSubdivisionLevel << ",\n";
    const double roundedStep = std::round(manifestData.stepDurationMillionYears);
    if (std::abs(manifestData.stepDurationMillionYears - roundedStep) < 1.0e-12) {
        jsonStream << "    \"step_myr\": " << static_cast<std::int64_t>(roundedStep) << ",\n";
    } else {
        jsonStream << "    \"step_myr\": " << manifestData.stepDurationMillionYears << ",\n";
    }
    jsonStream << "    \"water\": \"dry\",\n";
    jsonStream << "    \"cells\": " << manifestData.surfaceCellCount << ",\n";
    jsonStream << "    \"grid_sha256\": \"" << escapeJsonString(manifestData.gridSha256Hexadecimal) << "\",\n";
    jsonStream << "    \"fixture\": \"" << escapeJsonString(manifestData.fixtureName) << "\"\n";
    jsonStream << "  }\n";
    jsonStream << "}\n";

    std::ofstream outputStream(outputRootDirectory / "run.json", std::ios::binary | std::ios::trunc);
    if (!outputStream.is_open()) {
        return false;
    }
    const std::string payload = jsonStream.str();
    outputStream.write(payload.data(), static_cast<std::streamsize>(payload.size()));
    return outputStream.good();
}

int runLighthouseProfileExport(const LighthouseProfileConfiguration& profileConfiguration) {
    const char* outputEnvironment = std::getenv("DERIVEAN_LIGHTHOUSE_OUT");
    const std::filesystem::path outputRootDirectory =
        (outputEnvironment != nullptr && outputEnvironment[0] != '\0')
            ? std::filesystem::path(outputEnvironment)
            : (std::filesystem::path(".out") / "lighthouse" / profileConfiguration.profileName);

    const std::vector<std::uint64_t> selectedSeeds = resolveSeedSelection(profileConfiguration.defaultSeeds);
    const std::uint32_t surfaceSubdivisionLevel =
        crustalSurface::computeCrustalSurfaceSubdivisionLevel(profileConfiguration.mantleSubdivisionLevel);

    // Pre-warm immutable spherical grids and mantle-to-surface transfer caches before parallel seed execution.
    (void)sphericalMultigrid::acquireSphericalGridHierarchy(profileConfiguration.mantleSubdivisionLevel);
    (void)sphericalMultigrid::acquireSphericalGridHierarchy(surfaceSubdivisionLevel);
    (void)sphericalMultigrid::acquireMantleToSurfaceGridMapping(profileConfiguration.mantleSubdivisionLevel,
                                                                surfaceSubdivisionLevel);

    struct SeedExportOutcome {
        int failures = 0;
        bool succeeded = false;
        std::uint64_t observedSeed = 0ULL;
        std::uint32_t observedSurfaceLevel = 0U;
        std::uint32_t observedCellCount = 0U;
        std::string gridSha256Hexadecimal;
        std::size_t exportedMilestoneCount = 0U;
    };

    const std::size_t hardwareThreads = std::max<std::size_t>(1U, std::thread::hardware_concurrency());
    const std::size_t workerThreadsPerSeed =
        (selectedSeeds.size() > 1U) ? std::clamp<std::size_t>(hardwareThreads / selectedSeeds.size(), 2U, 4U)
                                    : std::clamp<std::size_t>(hardwareThreads, 2U, 8U);

    std::vector<SeedExportOutcome> outcomes(selectedSeeds.size());
    const auto runSingleSeed = [&](std::size_t seedPosition) {
        const std::uint64_t planetSeed = selectedSeeds[seedPosition];
        auto& outcome = outcomes[seedPosition];
        core::WorkQueue workQueue{workerThreadsPerSeed};
        LighthouseSeedRunExporter exporter(outputRootDirectory / std::to_string(planetSeed),
                                           profileConfiguration.milestoneAgesMillionYears);
        const auto metrics = evolveSeed42RealPlanet(profileConfiguration.mantleSubdivisionLevel,
                                                    profileConfiguration.durationMillionYears, false, false, workQueue,
                                                    outcome.failures, profileConfiguration.stepDurationMillionYears,
                                                    nullptr, nullptr, nullptr, planetSeed, &exporter, nullptr);
        const bool evolutionSucceeded = metrics.has_value() && outcome.failures == 0;
        const bool finalizedOk = exporter.finalize(evolutionSucceeded, outcome.failures);
        outcome.succeeded = evolutionSucceeded && finalizedOk && exporter.observedPlanetSeed() == planetSeed;
        outcome.observedSeed = exporter.observedPlanetSeed().value_or(0ULL);
        outcome.observedSurfaceLevel = exporter.observedSurfaceSubdivisionLevel();
        outcome.observedCellCount = exporter.observedSurfaceCellCount();
        outcome.gridSha256Hexadecimal = exporter.gridSha256Hexadecimal();
        outcome.exportedMilestoneCount = exporter.exportedMilestoneAges().size();
    };

    if (selectedSeeds.size() > 1U) {
        std::vector<std::thread> seedThreads;
        seedThreads.reserve(selectedSeeds.size());
        for (std::size_t seedPosition = 0U; seedPosition < selectedSeeds.size(); ++seedPosition) {
            seedThreads.emplace_back(runSingleSeed, seedPosition);
        }
        for (std::thread& thread : seedThreads) {
            thread.join();
        }
    } else if (!selectedSeeds.empty()) {
        runSingleSeed(0U);
    }

    int totalFailures = 0;
    std::vector<std::uint64_t> recordedSeeds;
    recordedSeeds.reserve(selectedSeeds.size());
    std::string sharedGridDigest;
    std::uint32_t sharedSurfaceLevel = surfaceSubdivisionLevel;
    std::uint32_t sharedCellCount = 0U;
    for (std::size_t seedPosition = 0U; seedPosition < outcomes.size(); ++seedPosition) {
        const auto& outcome = outcomes[seedPosition];
        totalFailures += outcome.failures;
        requireSimulationCondition(totalFailures, outcome.succeeded, "Lighthouse seed export succeeded cleanly");
        requireSimulationCondition(
            totalFailures, outcome.exportedMilestoneCount == profileConfiguration.milestoneAgesMillionYears.size(),
            "Lighthouse exported every configured milestone age");
        if (seedPosition == 0U) {
            sharedGridDigest = outcome.gridSha256Hexadecimal;
            sharedSurfaceLevel = outcome.observedSurfaceLevel;
            sharedCellCount = outcome.observedCellCount;
        } else {
            requireSimulationCondition(totalFailures,
                                       outcome.gridSha256Hexadecimal == sharedGridDigest &&
                                           outcome.observedCellCount == sharedCellCount,
                                       "All Lighthouse seeds share identical surface grid geometry");
        }
        recordedSeeds.push_back(outcome.observedSeed);
    }

    if (totalFailures == 0) {
        const LighthouseManifestData manifest{
            .revision = resolveLighthouseGitRevision(),
            .seeds = std::move(recordedSeeds),
            .durationMillionYears = profileConfiguration.durationMillionYears,
            .mantleSubdivisionLevel = profileConfiguration.mantleSubdivisionLevel,
            .surfaceSubdivisionLevel = sharedSurfaceLevel,
            .stepDurationMillionYears = profileConfiguration.stepDurationMillionYears,
            .surfaceCellCount = sharedCellCount,
            .gridSha256Hexadecimal = sharedGridDigest,
        };
        requireSimulationCondition(totalFailures, writeLighthouseRunManifestJson(outputRootDirectory, manifest),
                                   "Lighthouse run.json manifest writes cleanly");
    }
    return totalFailures;
}

} // namespace derivean::simulation::test
