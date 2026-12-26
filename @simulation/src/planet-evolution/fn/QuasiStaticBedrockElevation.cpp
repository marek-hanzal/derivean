#include "planet-evolution/fn/QuasiStaticBedrockElevation.hpp"

#include "matter/fn/MaterialTotals.hpp"
#include "planet-columns/constant/PlanetColumnConstants.hpp"
#include "planet-columns/fn/DeterministicColumnChunks.hpp"

#include <cstddef>
#include <cstdint>
#include <span>

namespace derivean::simulation::planetEvolution::detail {
namespace {

constexpr double inverseBasaltDensity = 1.0 / planetColumns::referenceBasaltDensityKilogramsPerCubicMeter;
constexpr double inverseFelsicDensity = 1.0 / planetColumns::referenceFelsicDensityKilogramsPerCubicMeter;
constexpr double inverseIronDensity = 1.0 / planetColumns::referenceIronDensityKilogramsPerCubicMeter;
constexpr double inverseWaterDensity = 1.0 / planetColumns::referenceWaterDensityKilogramsPerCubicMeter;
constexpr double basaltAiryBuoyancyFactor = (planetColumns::referenceMantleDensityKilogramsPerCubicMeter -
                                             planetColumns::referenceBasaltDensityKilogramsPerCubicMeter) /
                                            planetColumns::referenceMantleDensityKilogramsPerCubicMeter;
constexpr double felsicAiryBuoyancyFactor = (planetColumns::referenceMantleDensityKilogramsPerCubicMeter -
                                             planetColumns::referenceFelsicDensityKilogramsPerCubicMeter) /
                                            planetColumns::referenceMantleDensityKilogramsPerCubicMeter;
constexpr double ironAiryBuoyancyFactor = (planetColumns::referenceMantleDensityKilogramsPerCubicMeter -
                                           planetColumns::referenceIronDensityKilogramsPerCubicMeter) /
                                          planetColumns::referenceMantleDensityKilogramsPerCubicMeter;
constexpr double waterAiryLoadFactor = planetColumns::referenceWaterDensityKilogramsPerCubicMeter /
                                       planetColumns::referenceMantleDensityKilogramsPerCubicMeter;

struct ColumnAiryThicknessSample {
    double basaltThicknessMeters = 0.0;
    double felsicThicknessMeters = 0.0;
    double waterThicknessMeters = 0.0;
    double crustalAiryMeters = 0.0;
};

[[nodiscard]] ColumnAiryThicknessSample sampleColumnAiryThicknesses(const planetColumns::PlanetColumns& columns,
                                                                    const world::voronoiSphere::VoronoiSphereGrid& grid,
                                                                    std::size_t columnIndex, bool hasInverseAreas,
                                                                    const double* inverseAreas) noexcept {
    const double inverseArea =
        hasInverseAreas
            ? inverseAreas[columnIndex]
            : (grid.cellAreasSquareMeters[columnIndex] > 0.0 ? (1.0 / grid.cellAreasSquareMeters[columnIndex]) : 0.0);
    const double basaltThickness = columns.basaltMassKilograms[columnIndex] * inverseArea * inverseBasaltDensity;
    const double felsicThickness = columns.felsicMassKilograms[columnIndex] * inverseArea * inverseFelsicDensity;
    const double ironThickness = columns.surfaceIronMassKilograms[columnIndex] * inverseArea * inverseIronDensity;
    const double waterThickness = columns.waterMassKilograms[columnIndex] * inverseArea * inverseWaterDensity;
    return ColumnAiryThicknessSample{
        .basaltThicknessMeters = basaltThickness,
        .felsicThicknessMeters = felsicThickness,
        .waterThicknessMeters = waterThickness,
        .crustalAiryMeters = basaltAiryBuoyancyFactor * basaltThickness + felsicAiryBuoyancyFactor * felsicThickness +
                             ironAiryBuoyancyFactor * ironThickness,
    };
}

} // namespace

QuasiStaticBedrockSnapshot captureQuasiStaticBedrockSnapshot(const planetColumns::PlanetColumns& columns,
                                                             core::WorkQueue* workQueue) {
    QuasiStaticBedrockSnapshot snapshot{};
    if (!columns.grid || columns.columnCount() == 0U) {
        return snapshot;
    }
    const auto& grid = *columns.grid;
    const std::uint32_t cellCount = columns.columnCount();
    snapshot.flexuralDeflectionMeters = columns.flexuralDeflectionMeters;
    snapshot.unloadedBedrockElevationMeters.resize(cellCount, 0.0);
    snapshot.crustalAiryContributionMeters.resize(cellCount, 0.0);

    const std::size_t chunkSize = planetColumns::chooseDeterministicColumnChunkSize(cellCount);
    const std::size_t chunkCount = planetColumns::computeDeterministicChunkCount(cellCount, chunkSize);
    planetColumns::DeterministicChunkBuffer<std::uint8_t> chunkHasFlexureBuffer(chunkCount, 0U);
    std::uint8_t* chunkHasFlexure = chunkHasFlexureBuffer.data();
    double* unloadedElevationData = snapshot.unloadedBedrockElevationMeters.data();
    double* crustalAiryData = snapshot.crustalAiryContributionMeters.data();
    const bool hasInverseAreas = grid.cellInverseAreasPerSquareMeter.size() == cellCount;
    const double* inverseAreas = grid.cellInverseAreasPerSquareMeter.data();

    planetColumns::dispatchDeterministicChunks(
        cellCount, chunkSize, workQueue,
        [&](std::size_t chunkIndex, std::size_t beginIndex, std::size_t endIndex) noexcept {
            std::uint8_t localHasFlexure = 0U;
            for (std::size_t columnIndex = beginIndex; columnIndex < endIndex; ++columnIndex) {
                const ColumnAiryThicknessSample sample =
                    sampleColumnAiryThicknesses(columns, grid, columnIndex, hasInverseAreas, inverseAreas);
                crustalAiryData[columnIndex] = sample.crustalAiryMeters;
                unloadedElevationData[columnIndex] =
                    columns.elevationMeters[columnIndex] + waterAiryLoadFactor * sample.waterThicknessMeters;
                if (columns.flexuralDeflectionMeters[columnIndex] != 0.0) {
                    localHasFlexure = 1U;
                }
            }
            chunkHasFlexure[chunkIndex] = localHasFlexure;
        });

    for (std::size_t chunkIndex = 0U; chunkIndex < chunkCount; ++chunkIndex) {
        if (chunkHasFlexure[chunkIndex] != 0U) {
            snapshot.hasNonZeroFlexure = true;
            break;
        }
    }
    return snapshot;
}

void refreshQuasiStaticBedrockElevation(planetColumns::PlanetColumns& columns,
                                        const QuasiStaticBedrockSnapshot& snapshot, core::WorkQueue* workQueue) {
    if (!columns.grid || columns.columnCount() == 0U) {
        return;
    }
    const auto& grid = *columns.grid;
    const std::uint32_t cellCount = columns.columnCount();
    if (snapshot.unloadedBedrockElevationMeters.size() != cellCount ||
        snapshot.crustalAiryContributionMeters.size() != cellCount ||
        snapshot.flexuralDeflectionMeters.size() != cellCount) {
        return;
    }
    columns.basaltThicknessMeters.resize(cellCount, 0.0);
    columns.felsicThicknessMeters.resize(cellCount, 0.0);
    columns.flexuralDeflectionMeters.resize(cellCount, 0.0);
    columns.elevationMeters.resize(cellCount, 0.0);

    const std::size_t chunkSize = planetColumns::chooseDeterministicColumnChunkSize(cellCount);
    const std::size_t chunkCount = planetColumns::computeDeterministicChunkCount(cellCount, chunkSize);
    planetColumns::DeterministicChunkBuffer<double> chunkWeightedElevationBuffer(chunkCount, 0.0);
    planetColumns::DeterministicChunkBuffer<double> chunkSolidAngleBuffer(chunkCount, 0.0);
    double* chunkWeightedElevation = chunkWeightedElevationBuffer.data();
    double* chunkSolidAngle = chunkSolidAngleBuffer.data();
    const double* unloadedElevationData = snapshot.unloadedBedrockElevationMeters.data();
    const double* priorAiryData = snapshot.crustalAiryContributionMeters.data();
    const double* preservedFlexureData = snapshot.flexuralDeflectionMeters.data();
    const bool hasInverseAreas = grid.cellInverseAreasPerSquareMeter.size() == cellCount;
    const double* inverseAreas = grid.cellInverseAreasPerSquareMeter.data();

    planetColumns::dispatchDeterministicChunks(
        cellCount, chunkSize, workQueue,
        [&](std::size_t chunkIndex, std::size_t beginIndex, std::size_t endIndex) noexcept {
            world::CompensatedSum localWeightedElevation{};
            world::CompensatedSum localSolidAngle{};
            for (std::size_t columnIndex = beginIndex; columnIndex < endIndex; ++columnIndex) {
                const ColumnAiryThicknessSample sample =
                    sampleColumnAiryThicknesses(columns, grid, columnIndex, hasInverseAreas, inverseAreas);
                columns.basaltThicknessMeters[columnIndex] = sample.basaltThicknessMeters;
                columns.felsicThicknessMeters[columnIndex] = sample.felsicThicknessMeters;
                columns.flexuralDeflectionMeters[columnIndex] = preservedFlexureData[columnIndex];

                const double unshiftedElevation = unloadedElevationData[columnIndex] +
                                                  (sample.crustalAiryMeters - priorAiryData[columnIndex]) -
                                                  waterAiryLoadFactor * sample.waterThicknessMeters;
                columns.elevationMeters[columnIndex] = unshiftedElevation;

                const double solidAngle = grid.cellSolidAnglesSteradians[columnIndex];
                world::accumulate(localWeightedElevation, solidAngle * unshiftedElevation);
                world::accumulate(localSolidAngle, solidAngle);
            }
            chunkWeightedElevation[chunkIndex] = world::combined(localWeightedElevation);
            chunkSolidAngle[chunkIndex] = world::combined(localSolidAngle);
        });

    const double totalSolidAngle =
        planetColumns::sumDeterministicChunkTotals(std::span<const double>(chunkSolidAngle, chunkCount));
    const double meanElevationMeters =
        totalSolidAngle > 0.0
            ? (planetColumns::sumDeterministicChunkTotals(std::span<const double>(chunkWeightedElevation, chunkCount)) /
               totalSolidAngle)
            : 0.0;
    planetColumns::dispatchDeterministicChunks(
        cellCount, chunkSize, workQueue, [&](std::size_t, std::size_t beginIndex, std::size_t endIndex) noexcept {
            for (std::size_t columnIndex = beginIndex; columnIndex < endIndex; ++columnIndex) {
                columns.elevationMeters[columnIndex] -= meanElevationMeters;
            }
        });
}

} // namespace derivean::simulation::planetEvolution::detail
