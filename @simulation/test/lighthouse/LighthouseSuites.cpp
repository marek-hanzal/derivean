// Cohesive Lighthouse explicit profile suites and fast core acceptance tests (321 lines): validates strict bitwise
// observer passivity, seed independence, binary/log/manifest round-trip integrity, L5 adjacency parity against
// reference/edges.csv, and milestone physical-time matching.
#include "SimulationTestSupport.hpp"
#include "crustal-surface/RealPlanetTectonicPlatesTests.hpp"
#include "lighthouse/LighthouseBitwiseVerification.hpp"
#include "lighthouse/LighthouseExporter.hpp"
#include "lighthouse/LighthouseSha256.hpp"
#include "spherical-multigrid/fn/AcquireSphericalGridHierarchy.hpp"
#include "work-queue/service/WorkQueue.hpp"

#include <chrono>
#include <cmath>
#include <cstdio>
#include <filesystem>
#include <fstream>
#include <numbers>
#include <sstream>
#include <string>
#include <vector>

namespace derivean::simulation::test {
namespace {

class ScopedTemporaryDirectoryCleanup {
  public:
    explicit ScopedTemporaryDirectoryCleanup(std::filesystem::path directoryPath)
        : directoryPath_(std::move(directoryPath)) {
    }

    ~ScopedTemporaryDirectoryCleanup() {
        std::error_code removeError;
        std::filesystem::remove_all(directoryPath_, removeError);
    }

    ScopedTemporaryDirectoryCleanup(const ScopedTemporaryDirectoryCleanup&) = delete;
    ScopedTemporaryDirectoryCleanup& operator=(const ScopedTemporaryDirectoryCleanup&) = delete;

  private:
    std::filesystem::path directoryPath_;
};

[[nodiscard]] bool readBinaryDoubles(const std::filesystem::path& filePath, std::size_t expectedDoubleCount,
                                     std::vector<double>& valuesOut) {
    std::error_code sizeError;
    const std::uintmax_t byteSize = std::filesystem::file_size(filePath, sizeError);
    if (sizeError || byteSize != expectedDoubleCount * sizeof(double)) {
        return false;
    }
    valuesOut.resize(expectedDoubleCount);
    std::FILE* fileHandle = std::fopen(filePath.string().c_str(), "rb");
    if (fileHandle == nullptr) {
        return false;
    }
    const std::size_t readCount = std::fread(valuesOut.data(), sizeof(double), expectedDoubleCount, fileHandle);
    const int closeStatus = std::fclose(fileHandle);
    return readCount == expectedDoubleCount && closeStatus == 0;
}

[[nodiscard]] bool readEntireTextFile(const std::filesystem::path& filePath, std::string& contentOut) {
    std::ifstream inputStream(filePath);
    if (!inputStream.is_open()) {
        return false;
    }
    std::ostringstream bufferStream;
    bufferStream << inputStream.rdbuf();
    contentOut = bufferStream.str();
    return true;
}

} // namespace

int runLighthouseShortSuite() {
    const LighthouseProfileConfiguration shortConfiguration{
        .profileName = "short",
        .mantleSubdivisionLevel = 3U,
        .durationMillionYears = 200U,
        .stepDurationMillionYears = 1.0,
        .defaultSeeds = {42ULL, 7ULL, 137ULL},
        .milestoneAgesMillionYears = {50U, 100U, 150U, 200U},
    };
    return runLighthouseProfileExport(shortConfiguration);
}

int runLighthouseLongSuite() {
    const LighthouseProfileConfiguration longConfiguration{
        .profileName = "long",
        .mantleSubdivisionLevel = 3U,
        .durationMillionYears = 500U,
        .stepDurationMillionYears = 1.0,
        .defaultSeeds = {42ULL, 7ULL, 137ULL},
        .milestoneAgesMillionYears = {50U, 100U, 150U, 200U, 500U},
    };
    return runLighthouseProfileExport(longConfiguration);
}

int runLighthouseAcceptanceTests() {
    int failures = 0;

    // SHA-256 NIST test vectors + milestone physical-time matching checks.
    const std::string emptyDigest = computeSha256HexadecimalFromBytes({});
    const std::array<std::uint8_t, 3> abcBytes{'a', 'b', 'c'};
    const std::string abcDigest = computeSha256HexadecimalFromBytes(abcBytes);
    requireSimulationCondition(failures,
                               emptyDigest == "e3b0c44298fc1c149afbf4c8996fb92427ae41e4649b934ca495991b7852b855" &&
                                   abcDigest == "ba7816bf8f01cfea414140de5dae2223b00361a396177a9cb410ff61f20015ad",
                               "Lighthouse SHA-256 matches NIST FIPS 180-4 test vectors");

    const std::array<std::uint32_t, 5> longMilestones{50U, 100U, 150U, 200U, 500U};
    requireSimulationCondition(
        failures,
        matchLighthouseMilestoneAge(200.0, longMilestones) == std::optional<std::uint32_t>{200U} &&
            matchLighthouseMilestoneAge(500.0, longMilestones) == std::optional<std::uint32_t>{500U} &&
            !matchLighthouseMilestoneAge(49.75, longMilestones).has_value(),
        "Lighthouse milestone schedule captures 200 Myr and 500 Myr without snapping off-grid ages");

    const std::filesystem::path temporaryRoot = std::filesystem::path(".out") / "lighthouse" / "test_passivity";
    std::error_code cleanError;
    std::filesystem::remove_all(temporaryRoot, cleanError);
    ScopedTemporaryDirectoryCleanup cleanupGuard(temporaryRoot);

    // Test 1: Strict Bitwise Passivity (2 steps of L=3/L=5 Seed 42 with observer OFF vs ON).
    core::WorkQueue workQueue{4U};
    RealPlanetFinalStateSnapshot snapshotWithoutObserver{};
    const auto baselineStart = std::chrono::steady_clock::now();
    const auto metricsWithoutObserver =
        evolveSeed42RealPlanet(3U, 2U, false, false, workQueue, failures, 1.0, nullptr, nullptr, nullptr, 42ULL,
                               nullptr, &snapshotWithoutObserver);
    const double baselineMilliseconds =
        std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - baselineStart).count();

    RealPlanetFinalStateSnapshot snapshotWithObserver{};
    LighthouseSeedRunExporter seed42Exporter(temporaryRoot / "42", {1U, 2U});
    const auto observedStart = std::chrono::steady_clock::now();
    const auto metricsWithObserver =
        evolveSeed42RealPlanet(3U, 2U, false, false, workQueue, failures, 1.0, nullptr, nullptr, nullptr, 42ULL,
                               &seed42Exporter, &snapshotWithObserver);
    const bool seed42Finalized = seed42Exporter.finalize(metricsWithObserver.has_value() && failures == 0, failures);
    const double observedMilliseconds =
        std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - observedStart).count();

    requireSimulationCondition(failures,
                               metricsWithoutObserver.has_value() && metricsWithObserver.has_value() && seed42Finalized,
                               "Test 1: 2-step L=3/L=5 Seed 42 evolution completes with observer OFF and ON");
    if (metricsWithoutObserver && metricsWithObserver) {
        const bool fieldsBitwiseEqual =
            areMaterialFieldsBitwiseEqual(snapshotWithoutObserver.fields, snapshotWithObserver.fields);
        const bool statesBitwiseEqual =
            areThermodynamicStatesBitwiseEqual(snapshotWithoutObserver.states, snapshotWithObserver.states);
        const bool surfaceBitwiseEqual = areCrustalSurfaceStatesBitwiseEqual(snapshotWithoutObserver.surfaceState,
                                                                             snapshotWithObserver.surfaceState);
        requireSimulationCondition(
            failures, fieldsBitwiseEqual && statesBitwiseEqual && surfaceBitwiseEqual,
            "Test 1: Observer ON matches observer OFF bitwise across fields, states, surfaceState, "
            "and step-2 continuation");
    }

    // Test 2: Seed Independence (Seed 7 vs Seed 42 on step 1 + run.json actual seed recording).
    RealPlanetFinalStateSnapshot snapshotSeed7{};
    LighthouseSeedRunExporter seed7Exporter(temporaryRoot / "7", {1U});
    const auto metricsSeed7 = evolveSeed42RealPlanet(3U, 1U, false, false, workQueue, failures, 1.0, nullptr, nullptr,
                                                     nullptr, 7ULL, &seed7Exporter, &snapshotSeed7);
    const bool seed7Finalized = seed7Exporter.finalize(metricsSeed7.has_value() && failures == 0, failures);
    requireSimulationCondition(failures,
                               metricsSeed7.has_value() && seed7Finalized && snapshotSeed7.initializedSeed == 7ULL &&
                                   seed7Exporter.observedPlanetSeed() == std::optional<std::uint64_t>{7ULL} &&
                                   seed42Exporter.observedPlanetSeed() == std::optional<std::uint64_t>{42ULL},
                               "Test 2: Seed 7 and Seed 42 initialize and record exact distinct seeds");

    constexpr std::uint32_t expectedSurfaceCellCount = 10242U;
    std::vector<double> seed42Step1Fields;
    std::vector<double> seed7Step1Fields;
    const bool readSeed42Step1 =
        readBinaryDoubles(temporaryRoot / "42" / "fields1.bin", expectedSurfaceCellCount * 6U, seed42Step1Fields);
    const bool readSeed7Step1 =
        readBinaryDoubles(temporaryRoot / "7" / "fields1.bin", expectedSurfaceCellCount * 6U, seed7Step1Fields);
    requireSimulationCondition(failures, readSeed42Step1 && readSeed7Step1 && seed42Step1Fields != seed7Step1Fields,
                               "Test 2: Seed 7 produces distinct step-1 physical surface fields from Seed 42");

    // Test 3: Exporter Round-Trip & Format Integrity (grid0.bin, fields2.bin, data.log, run.json).
    std::vector<double> gridValues;
    std::vector<double> fieldsStep2Values;
    const bool readGridOk =
        readBinaryDoubles(temporaryRoot / "42" / "grid0.bin", expectedSurfaceCellCount * 10U, gridValues);
    const bool readFields2Ok =
        readBinaryDoubles(temporaryRoot / "42" / "fields2.bin", expectedSurfaceCellCount * 6U, fieldsStep2Values);
    requireSimulationCondition(failures, readGridOk && readFields2Ok,
                               "Test 3: grid0.bin (10242x10xf64) and fields2.bin (10242x6xf64) have exact byte sizes");

    const auto fileGridDigest = computeSha256HexadecimalFromFile(temporaryRoot / "42" / "grid0.bin");
    requireSimulationCondition(failures,
                               fileGridDigest.has_value() &&
                                   *fileGridDigest == seed42Exporter.gridSha256Hexadecimal() &&
                                   seed7Exporter.gridSha256Hexadecimal() == seed42Exporter.gridSha256Hexadecimal(),
                               "Test 3: grid0.bin SHA-256 matches exporter digest across seeds");

    // Verify engine L5 adjacency matches frozen reference/edges.csv byte-for-byte and cell-0 geometry matches within
    // cross-platform IEEE-754 FMA tolerance (< 1e-13).
    const auto surfaceHierarchy = sphericalMultigrid::acquireSphericalGridHierarchy(5U);
    std::string serializedEdges;
    if (surfaceHierarchy && !surfaceHierarchy->gridsByLevel.empty()) {
        const auto& surfaceGrid = *surfaceHierarchy->gridsByLevel.back();
        serializedEdges.reserve(surfaceGrid.edges.size() * 12U);
        for (const auto& edge : surfaceGrid.edges) {
            serializedEdges += std::to_string(edge.firstCellIndex);
            serializedEdges.push_back(',');
            serializedEdges += std::to_string(edge.secondCellIndex);
            serializedEdges.push_back('\n');
        }
    }
    const std::string engineEdgesDigest = computeSha256HexadecimalFromBytes(std::span<const std::uint8_t>(
        reinterpret_cast<const std::uint8_t*>(serializedEdges.data()), serializedEdges.size()));
    requireSimulationCondition(failures,
                               engineEdgesDigest == "21c422b90b1add2eed216be28db646c4a5e06f3e9bd3125826bdfb193ada19f6",
                               "Test 3: Engine L5 Voronoi adjacency matches frozen reference/edges.csv SHA-256");

    if (readGridOk && readFields2Ok) {
        const bool cellZeroMatchesReference = std::abs(gridValues[0] - (-0.64496805585709416)) < 1.0e-13 &&
                                              std::abs(gridValues[1] - (-0.56463231354175047)) < 1.0e-13 &&
                                              std::abs(gridValues[2] - (-0.51498209427941333)) < 1.0e-13 &&
                                              std::abs(gridValues[3] - 0.0013829818551530893) < 1.0e-15;
        requireSimulationCondition(failures, cellZeroMatchesReference,
                                   "Test 3: L5 grid0.bin cell-0 direction and solid angle match frozen reference");
        bool allGridFiniteAndValid = true;
        double solidAngleTotal = 0.0;
        for (std::uint32_t cellIndex = 0U; cellIndex < expectedSurfaceCellCount; ++cellIndex) {
            const std::size_t base = static_cast<std::size_t>(cellIndex) * 10U;
            for (std::size_t column = 0U; column < 10U; ++column) {
                allGridFiniteAndValid = allGridFiniteAndValid && std::isfinite(gridValues[base + column]);
            }
            const double directionNorm =
                std::sqrt(gridValues[base] * gridValues[base] + gridValues[base + 1U] * gridValues[base + 1U] +
                          gridValues[base + 2U] * gridValues[base + 2U]);
            const double solidAngle = gridValues[base + 3U];
            solidAngleTotal += solidAngle;
            allGridFiniteAndValid =
                allGridFiniteAndValid && std::abs(directionNorm - 1.0) < 1.0e-12 && solidAngle > 0.0;
        }
        allGridFiniteAndValid = allGridFiniteAndValid && std::abs(solidAngleTotal - 4.0 * std::numbers::pi) < 1.0e-6;

        bool allFieldsFiniteAndNonNegative = true;
        double weightedSpeedSquared = 0.0;
        for (std::uint32_t cellIndex = 0U; cellIndex < expectedSurfaceCellCount; ++cellIndex) {
            const std::size_t base = static_cast<std::size_t>(cellIndex) * 6U;
            for (std::size_t column = 0U; column < 6U; ++column) {
                allFieldsFiniteAndNonNegative =
                    allFieldsFiniteAndNonNegative && std::isfinite(fieldsStep2Values[base + column]);
            }
            allFieldsFiniteAndNonNegative = allFieldsFiniteAndNonNegative && fieldsStep2Values[base + 3U] >= 0.0 &&
                                            fieldsStep2Values[base + 4U] >= 0.0 && fieldsStep2Values[base + 5U] >= 0.0;
            const double solidAngle = gridValues[static_cast<std::size_t>(cellIndex) * 10U + 3U];
            const double eastSpeed = fieldsStep2Values[base + 1U];
            const double northSpeed = fieldsStep2Values[base + 2U];
            weightedSpeedSquared += solidAngle * (eastSpeed * eastSpeed + northSpeed * northSpeed);
        }
        const double binaryRootMeanSquareSpeed = std::sqrt(weightedSpeedSquared / solidAngleTotal);
        requireSimulationCondition(
            failures, allGridFiniteAndValid && allFieldsFiniteAndNonNegative,
            "Test 3: grid0.bin and fields2.bin contain finite, physically valid IEEE-754 doubles");

        std::string logText;
        const bool readLogOk = readEntireTextFile(temporaryRoot / "42" / "data.log", logText);
        std::vector<std::string> logLines;
        std::istringstream logStream(logText);
        std::string currentLine;
        while (std::getline(logStream, currentLine)) {
            if (!currentLine.empty()) {
                logLines.push_back(currentLine);
            }
        }
        bool logValid = readLogOk && logLines.size() == 3U && logLines.back() == "END 1 0";
        double loggedStep2Speed = -1.0;
        for (std::size_t rowIndex = 0U; logValid && rowIndex < 2U; ++rowIndex) {
            std::istringstream rowStream(logLines[rowIndex]);
            std::string tag;
            rowStream >> tag;
            logValid = logValid && tag == "D";
            std::array<double, 12> columns{};
            for (double& columnValue : columns) {
                logValid = logValid && static_cast<bool>(rowStream >> columnValue) && std::isfinite(columnValue);
            }
            logValid = logValid && columns[0] == static_cast<double>(rowIndex + 1U);
            if (rowIndex == 1U) {
                loggedStep2Speed = columns[3];
            }
        }
        requireSimulationCondition(failures,
                                   logValid && std::abs(loggedStep2Speed - binaryRootMeanSquareSpeed) < 1.0e-6,
                                   "Test 3: data.log parses D 1, D 2, END 1 0 and matches fields2.bin RMS speed");
    }

    const LighthouseManifestData manifest{
        .revision = resolveLighthouseGitRevision(),
        .seeds = {seed42Exporter.observedPlanetSeed().value_or(0ULL),
                  seed7Exporter.observedPlanetSeed().value_or(0ULL)},
        .durationMillionYears = 2U,
        .mantleSubdivisionLevel = 3U,
        .surfaceSubdivisionLevel = seed42Exporter.observedSurfaceSubdivisionLevel(),
        .stepDurationMillionYears = 1.0,
        .surfaceCellCount = seed42Exporter.observedSurfaceCellCount(),
        .gridSha256Hexadecimal = seed42Exporter.gridSha256Hexadecimal(),
    };
    const bool manifestWritten = writeLighthouseRunManifestJson(temporaryRoot, manifest);
    std::string manifestText;
    const bool manifestRead = manifestWritten && readEntireTextFile(temporaryRoot / "run.json", manifestText);
    requireSimulationCondition(
        failures,
        manifestRead && manifestText.find("\"seeds\": [42, 7]") != std::string::npos &&
            manifestText.find("\"cells\": 10242") != std::string::npos &&
            manifestText.find("\"grid_sha256\": \"" + seed42Exporter.gridSha256Hexadecimal() + "\"") !=
                std::string::npos,
        "Test 3: run.json writes valid manifest with actual seeds [42, 7], cells=10242, and exact grid_sha256");

    if (currentTest.verbose) {
        std::printf("[lighthouseAcceptance] 2-step L=3/L=5 observer OFF=%.1f ms ON=%.1f ms | grid_sha256=%s\n",
                    baselineMilliseconds, observedMilliseconds, seed42Exporter.gridSha256Hexadecimal().c_str());
    }
    return failures;
}

} // namespace derivean::simulation::test
