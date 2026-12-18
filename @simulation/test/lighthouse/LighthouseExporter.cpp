#include "lighthouse/LighthouseExporter.hpp"

#include "chronology/constant/JulianTime.hpp"
#include "lighthouse/LighthouseSha256.hpp"

#include <algorithm>
#include <bit>
#include <cmath>
#include <utility>

namespace derivean::simulation::test {
namespace {

static_assert(std::endian::native == std::endian::little && sizeof(double) == 8U,
              "Lighthouse binary export requires IEEE-754 little-endian 64-bit doubles.");

} // namespace

std::optional<std::uint32_t> matchLighthouseMilestoneAge(
    double elapsedAgeMillionYears, std::span<const std::uint32_t> milestoneAgesMillionYears) noexcept {
    constexpr double milestoneToleranceMillionYears = 1.0e-6;
    for (const std::uint32_t milestoneAge : milestoneAgesMillionYears) {
        if (std::abs(elapsedAgeMillionYears - static_cast<double>(milestoneAge)) <= milestoneToleranceMillionYears) {
            return milestoneAge;
        }
    }
    return std::nullopt;
}

LighthouseSeedRunExporter::LighthouseSeedRunExporter(std::filesystem::path seedOutputDirectory,
                                                     std::vector<std::uint32_t> milestoneAgesMillionYears)
    : seedOutputDirectory_(std::move(seedOutputDirectory)),
      milestoneAgesMillionYears_(std::move(milestoneAgesMillionYears)) {
}

LighthouseSeedRunExporter::~LighthouseSeedRunExporter() {
    if (logFileHandle_ != nullptr) {
        std::fclose(logFileHandle_);
        logFileHandle_ = nullptr;
    }
}

bool LighthouseSeedRunExporter::ensureLogFileOpened() {
    if (logFileHandle_ != nullptr) {
        return true;
    }
    std::error_code directoryError;
    std::filesystem::create_directories(seedOutputDirectory_, directoryError);
    if (directoryError) {
        return false;
    }
    const std::filesystem::path logFilePath = seedOutputDirectory_ / "data.log";
    logFileHandle_ = std::fopen(logFilePath.string().c_str(), "wb");
    return logFileHandle_ != nullptr;
}

bool LighthouseSeedRunExporter::writeGridBinaryFile(const LighthouseStepObservation& observation) {
    const auto& surfaceGrid = observation.surfaceGrid;
    const std::uint32_t cellCount = observation.surfaceState.cellCount;
    if (cellCount == 0U || surfaceGrid.totalCellCount != cellCount) {
        return false;
    }
    std::vector<double> gridRows;
    gridRows.resize(static_cast<std::size_t>(cellCount) * 10U);
    for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        const auto& unitDirection = surfaceGrid.cellDirections[cellIndex];
        const auto& eastTangent = surfaceGrid.cellEastTangents[cellIndex];
        const auto& northTangent = surfaceGrid.cellNorthTangents[cellIndex];
        const std::size_t rowOffset = static_cast<std::size_t>(cellIndex) * 10U;
        gridRows[rowOffset + 0U] = unitDirection.coordinateX;
        gridRows[rowOffset + 1U] = unitDirection.coordinateY;
        gridRows[rowOffset + 2U] = unitDirection.coordinateZ;
        gridRows[rowOffset + 3U] = surfaceGrid.cellSolidAnglesSteradians[cellIndex];
        gridRows[rowOffset + 4U] = eastTangent.coordinateX;
        gridRows[rowOffset + 5U] = eastTangent.coordinateY;
        gridRows[rowOffset + 6U] = eastTangent.coordinateZ;
        gridRows[rowOffset + 7U] = northTangent.coordinateX;
        gridRows[rowOffset + 8U] = northTangent.coordinateY;
        gridRows[rowOffset + 9U] = northTangent.coordinateZ;
    }
    const std::filesystem::path gridFilePath = seedOutputDirectory_ / "grid0.bin";
    std::FILE* gridFileHandle = std::fopen(gridFilePath.string().c_str(), "wb");
    if (gridFileHandle == nullptr) {
        return false;
    }
    const std::size_t writtenCount = std::fwrite(gridRows.data(), sizeof(double), gridRows.size(), gridFileHandle);
    const int closeStatus = std::fclose(gridFileHandle);
    if (writtenCount != gridRows.size() || closeStatus != 0) {
        return false;
    }
    const auto rawBytes = std::as_bytes(std::span<const double>(gridRows));
    gridSha256Hexadecimal_ = computeSha256HexadecimalFromBytes(
        std::span<const std::uint8_t>(reinterpret_cast<const std::uint8_t*>(rawBytes.data()), rawBytes.size()));
    return true;
}

bool LighthouseSeedRunExporter::writeSnapshotFieldsBinaryFile(const LighthouseStepObservation& observation,
                                                              std::uint32_t milestoneAgeMillionYears) const {
    const auto& surfaceState = observation.surfaceState;
    const std::uint32_t cellCount = surfaceState.cellCount;
    const bool hasDepletedKeelField = surfaceState.depletedMantleKeelThicknessMeters.size() == cellCount;
    const double secondsPerJulianYear = chronology::secondsPerJulianYear;
    const double ambientMantleDensity = observation.speciesLookup.defaultMantleDensityKilogramsPerCubicMeter;

    std::vector<double> fieldRows;
    fieldRows.resize(static_cast<std::size_t>(cellCount) * 6U);
    for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        const double elevationMeters = static_cast<double>(surfaceState.surfaceElevationMeters[cellIndex]);
        const double velocityEastCentimetersPerYear =
            static_cast<double>(surfaceState.plateVelocityEastMetersPerSecond[cellIndex]) * 100.0 *
            secondsPerJulianYear;
        const double velocityNorthCentimetersPerYear =
            static_cast<double>(surfaceState.plateVelocityNorthMetersPerSecond[cellIndex]) * 100.0 *
            secondsPerJulianYear;
        const double strainRatePerMillionYears =
            static_cast<double>(surfaceState.strainRateInvariantPerSecond[cellIndex]) * 1.0e6 * secondsPerJulianYear;
        const double buoyantDifferentiatedThicknessMeters =
            crustalSurface::computeCellBuoyantDifferentiatedThicknessMeters(surfaceState, observation.speciesLookup,
                                                                            cellIndex, ambientMantleDensity);
        const double depletedMantleKeelMeters =
            hasDepletedKeelField ? static_cast<double>(surfaceState.depletedMantleKeelThicknessMeters[cellIndex]) : 0.0;

        const std::size_t rowOffset = static_cast<std::size_t>(cellIndex) * 6U;
        fieldRows[rowOffset + 0U] = elevationMeters;
        fieldRows[rowOffset + 1U] = velocityEastCentimetersPerYear;
        fieldRows[rowOffset + 2U] = velocityNorthCentimetersPerYear;
        fieldRows[rowOffset + 3U] = strainRatePerMillionYears;
        fieldRows[rowOffset + 4U] = buoyantDifferentiatedThicknessMeters;
        fieldRows[rowOffset + 5U] = depletedMantleKeelMeters;
    }

    const std::filesystem::path fieldsFilePath =
        seedOutputDirectory_ / ("fields" + std::to_string(milestoneAgeMillionYears) + ".bin");
    std::FILE* fieldsFileHandle = std::fopen(fieldsFilePath.string().c_str(), "wb");
    if (fieldsFileHandle == nullptr) {
        return false;
    }
    const std::size_t writtenCount = std::fwrite(fieldRows.data(), sizeof(double), fieldRows.size(), fieldsFileHandle);
    const int closeStatus = std::fclose(fieldsFileHandle);
    return writtenCount == fieldRows.size() && closeStatus == 0;
}

bool LighthouseSeedRunExporter::observeStep(const LighthouseStepObservation& observation) {
    if (finalized_ || !ensureLogFileOpened()) {
        return false;
    }
    const auto& surfaceState = observation.surfaceState;
    const auto& surfaceGrid = observation.surfaceGrid;
    const std::uint32_t cellCount = surfaceState.cellCount;
    if (cellCount == 0U || surfaceGrid.totalCellCount != cellCount) {
        return false;
    }
    if (observedPlanetSeed_.has_value() && *observedPlanetSeed_ != observation.planetSeed) {
        return false;
    }
    observedPlanetSeed_ = observation.planetSeed;
    observedSurfaceSubdivisionLevel_ = observation.surfaceSubdivisionLevel;
    observedSurfaceCellCount_ = cellCount;
    ++observedStepCount_;

    if (observation.stepIndex == 1U && !writeGridBinaryFile(observation)) {
        return false;
    }
    if (const auto matchedMilestone =
            matchLighthouseMilestoneAge(observation.elapsedAgeMillionYears, milestoneAgesMillionYears_);
        matchedMilestone.has_value() &&
        std::ranges::find(exportedMilestoneAges_, *matchedMilestone) == exportedMilestoneAges_.end()) {
        if (!writeSnapshotFieldsBinaryFile(observation, *matchedMilestone)) {
            return false;
        }
        exportedMilestoneAges_.push_back(*matchedMilestone);
    }

    const double secondsPerJulianYear = chronology::secondsPerJulianYear;
    double weightedSpeedSquaredSum = 0.0;
    double weightedStrainRateSum = 0.0;
    double totalSolidAngleSteradians = 0.0;
    for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        const double solidAngleSteradians = surfaceGrid.cellSolidAnglesSteradians[cellIndex];
        const double velocityEastCentimetersPerYear =
            static_cast<double>(surfaceState.plateVelocityEastMetersPerSecond[cellIndex]) * 100.0 *
            secondsPerJulianYear;
        const double velocityNorthCentimetersPerYear =
            static_cast<double>(surfaceState.plateVelocityNorthMetersPerSecond[cellIndex]) * 100.0 *
            secondsPerJulianYear;
        const double strainRatePerMillionYears =
            static_cast<double>(surfaceState.strainRateInvariantPerSecond[cellIndex]) * 1.0e6 * secondsPerJulianYear;
        weightedSpeedSquaredSum +=
            solidAngleSteradians * (velocityEastCentimetersPerYear * velocityEastCentimetersPerYear +
                                    velocityNorthCentimetersPerYear * velocityNorthCentimetersPerYear);
        weightedStrainRateSum += solidAngleSteradians * strainRatePerMillionYears;
        totalSolidAngleSteradians += solidAngleSteradians;
    }
    if (!(totalSolidAngleSteradians > 0.0)) {
        return false;
    }

    double totalInternalEnergyJoules = 0.0;
    for (const double cellInternalEnergy : observation.fields.internalEnergyJoules) {
        totalInternalEnergyJoules += cellInternalEnergy;
    }

    const auto& ledger = observation.tectonicsResult.ledger;
    const double rootMeanSquareSpeedCentimetersPerYear = std::sqrt(weightedSpeedSquaredSum / totalSolidAngleSteradians);
    const double meanStrainRatePerMillionYears = weightedStrainRateSum / totalSolidAngleSteradians;
    const int charactersWritten =
        std::fprintf(logFileHandle_, "D %u %.12g %.12g %.12g %.12g %.12g %.12g %.12g %.12g %.15g %.12g %.12g\n",
                     observation.stepIndex, ledger.crustalPlatenessMetric, ledger.crustalRigidInteriorAreaFraction,
                     rootMeanSquareSpeedCentimetersPerYear, meanStrainRatePerMillionYears,
                     observation.tectonicsResult.subductedCrustMassKilograms,
                     observation.tectonicsResult.arcEmplacedCrustMassKilograms, ledger.convectiveHeatTransportWatts,
                     ledger.viscousDissipationEnergyJoules, totalInternalEnergyJoules, ledger.balanceResidualJoules,
                     ledger.maximumConvectiveVelocityMetersPerSecond);
    return charactersWritten > 0;
}

bool LighthouseSeedRunExporter::finalize(bool evolutionSucceeded, int failureCount) {
    if (finalized_) {
        return true;
    }
    finalized_ = true;
    if (logFileHandle_ == nullptr) {
        return false;
    }
    const int written = std::fprintf(logFileHandle_, "END %d %d\n", evolutionSucceeded ? 1 : 0, failureCount);
    const int flushStatus = std::fflush(logFileHandle_);
    const int closeStatus = std::fclose(logFileHandle_);
    logFileHandle_ = nullptr;
    return written > 0 && flushStatus == 0 && closeStatus == 0;
}

} // namespace derivean::simulation::test
