#include "planet-evolution/fn/QuasiStaticBedrockElevation.hpp"

#include "matter/fn/MaterialTotals.hpp"
#include "planet-columns/constant/PlanetColumnConstants.hpp"
#include "planet-columns/fn/ColumnIsostasy.hpp"
#include "planet-columns/fn/DeterministicColumnChunks.hpp"
#include "planet-columns/fn/SyncBiogenicCarbonateSubpartition.hpp"

#include <algorithm>
#include <cstddef>
#include <cstdint>
#include <span>

namespace derivean::simulation::planetEvolution::detail {
namespace {

constexpr double inverseBasaltDensity = 1.0 / planetColumns::referenceBasaltDensityKilogramsPerCubicMeter;
constexpr double inverseFelsicDensity = 1.0 / planetColumns::referenceFelsicDensityKilogramsPerCubicMeter;
constexpr double inverseIronDensity = 1.0 / planetColumns::referenceIronDensityKilogramsPerCubicMeter;
constexpr double inverseCarbonateDensity = 1.0 / planetColumns::carbonateRockDensityKilogramsPerCubicMeter;
constexpr double basaltAiryBuoyancyFactor = (planetColumns::referenceMantleDensityKilogramsPerCubicMeter -
                                             planetColumns::referenceBasaltDensityKilogramsPerCubicMeter) /
                                            planetColumns::referenceMantleDensityKilogramsPerCubicMeter;
constexpr double felsicAiryBuoyancyFactor = (planetColumns::referenceMantleDensityKilogramsPerCubicMeter -
                                             planetColumns::referenceFelsicDensityKilogramsPerCubicMeter) /
                                            planetColumns::referenceMantleDensityKilogramsPerCubicMeter;
constexpr double ironAiryBuoyancyFactor = (planetColumns::referenceMantleDensityKilogramsPerCubicMeter -
                                           planetColumns::referenceIronDensityKilogramsPerCubicMeter) /
                                          planetColumns::referenceMantleDensityKilogramsPerCubicMeter;
constexpr double carbonateAiryBuoyancyFactor = (planetColumns::referenceMantleDensityKilogramsPerCubicMeter -
                                                planetColumns::carbonateRockDensityKilogramsPerCubicMeter) /
                                               planetColumns::referenceMantleDensityKilogramsPerCubicMeter;

[[nodiscard]] double sampleColumnCrustalAiryMeters(const planetColumns::PlanetColumns& columns,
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
    const double carbonateThickness = std::max(0.0, columns.crustCarbonateCarbonDioxideMassKilograms[columnIndex]) *
                                      planetColumns::stoichiometricCarbonateMassPerCarbonDioxideMass * inverseArea *
                                      inverseCarbonateDensity;
    return basaltAiryBuoyancyFactor * basaltThickness + felsicAiryBuoyancyFactor * felsicThickness +
           ironAiryBuoyancyFactor * ironThickness + carbonateAiryBuoyancyFactor * carbonateThickness;
}

} // namespace

void captureQuasiStaticBedrockSnapshotInto(const planetColumns::PlanetColumns& columns, core::WorkQueue* workQueue,
                                           QuasiStaticBedrockSnapshot& snapshot) {
    snapshot.captured = false;
    if (!columns.grid || columns.columnCount() == 0U) {
        snapshot.flexuralDeflectionMeters.clear();
        snapshot.unflexedLoadedBedrockElevationMeters.clear();
        snapshot.crustalAiryContributionMeters.clear();
        return;
    }
    const auto& grid = *columns.grid;
    const std::uint32_t cellCount = columns.columnCount();
    snapshot.flexuralDeflectionMeters.assign(columns.flexuralDeflectionMeters.begin(),
                                             columns.flexuralDeflectionMeters.end());
    snapshot.unflexedLoadedBedrockElevationMeters.resize(cellCount);
    snapshot.crustalAiryContributionMeters.resize(cellCount);
    snapshot.captured = true;

    const std::size_t chunkSize = planetColumns::chooseDeterministicColumnChunkSize(cellCount);
    double* unflexedLoadedElevationData = snapshot.unflexedLoadedBedrockElevationMeters.data();
    double* crustalAiryData = snapshot.crustalAiryContributionMeters.data();
    const double* priorFlexureData = snapshot.flexuralDeflectionMeters.data();
    const bool hasInverseAreas = grid.cellInverseAreasPerSquareMeter.size() == cellCount;
    const double* inverseAreas = grid.cellInverseAreasPerSquareMeter.data();

    planetColumns::dispatchDeterministicChunks(
        cellCount, chunkSize, workQueue, [&](std::size_t, std::size_t beginIndex, std::size_t endIndex) noexcept {
            for (std::size_t columnIndex = beginIndex; columnIndex < endIndex; ++columnIndex) {
                crustalAiryData[columnIndex] =
                    sampleColumnCrustalAiryMeters(columns, grid, columnIndex, hasInverseAreas, inverseAreas);
                // Retain pre-step water-load Airy depression alongside Pratt depth under retention =
                // exp(-dt/tau_asthen) so short Day-Time water-depth fluctuations relax over tau_asthen (~5 kyr) instead
                // of depressing the lithosphere instantaneously, while Deep-Time steps (retention -> 0) converge to
                // exact full Airy loading.
                unflexedLoadedElevationData[columnIndex] =
                    columns.elevationMeters[columnIndex] - priorFlexureData[columnIndex];
            }
        });
}

QuasiStaticBedrockSnapshot captureQuasiStaticBedrockSnapshot(const planetColumns::PlanetColumns& columns,
                                                             core::WorkQueue* workQueue) {
    QuasiStaticBedrockSnapshot snapshot{};
    captureQuasiStaticBedrockSnapshotInto(columns, workQueue, snapshot);
    return snapshot;
}

void refreshQuasiStaticBedrockElevation(planetColumns::PlanetColumns& columns,
                                        const QuasiStaticBedrockSnapshot& snapshot, double priorBaselineRetentionFactor,
                                        core::WorkQueue* workQueue) {
    if (!columns.grid || columns.columnCount() == 0U) {
        return;
    }
    const auto& grid = *columns.grid;
    const std::uint32_t cellCount = columns.columnCount();
    const double retention = std::clamp(priorBaselineRetentionFactor, 0.0, 1.0);
    if (!(retention > 1.0e-12) || !snapshot.captured ||
        snapshot.unflexedLoadedBedrockElevationMeters.size() != cellCount ||
        snapshot.crustalAiryContributionMeters.size() != cellCount ||
        snapshot.flexuralDeflectionMeters.size() != cellCount) {
        planetColumns::refreshColumnIsostasyPreservingFlexure(columns, workQueue);
        return;
    }
    // Restore snapshot flexure before evaluating equilibrium unflexed isostasy so submarine flexed trench water is
    // excluded via unflexed water depth (no 1.435x trench double-counting during quasi-static Day-Time relaxation).
    columns.flexuralDeflectionMeters = snapshot.flexuralDeflectionMeters;
    planetColumns::refreshColumnIsostasyPreservingFlexure(columns, workQueue);

    const std::size_t chunkSize = planetColumns::chooseDeterministicColumnChunkSize(cellCount);
    const std::size_t chunkCount = planetColumns::computeDeterministicChunkCount(cellCount, chunkSize);
    planetColumns::DeterministicChunkBuffer<double> chunkWeightedElevationBuffer(chunkCount, 0.0);
    planetColumns::DeterministicChunkBuffer<double> chunkSolidAngleBuffer(chunkCount, 0.0);
    double* chunkWeightedElevation = chunkWeightedElevationBuffer.data();
    double* chunkSolidAngle = chunkSolidAngleBuffer.data();
    const double* unflexedLoadedElevationData = snapshot.unflexedLoadedBedrockElevationMeters.data();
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
                const double currentCrustalAiryMeters =
                    sampleColumnCrustalAiryMeters(columns, grid, columnIndex, hasInverseAreas, inverseAreas);
                const double quasiStaticUnflexedElevation =
                    unflexedLoadedElevationData[columnIndex] + (currentCrustalAiryMeters - priorAiryData[columnIndex]);
                const double equilibriumUnflexedElevation =
                    columns.elevationMeters[columnIndex] - preservedFlexureData[columnIndex];
                const double blendedUnflexedElevation =
                    equilibriumUnflexedElevation +
                    retention * (quasiStaticUnflexedElevation - equilibriumUnflexedElevation);
                columns.elevationMeters[columnIndex] = blendedUnflexedElevation;

                const double solidAngle = grid.cellSolidAnglesSteradians[columnIndex];
                world::accumulate(localWeightedElevation, solidAngle * blendedUnflexedElevation);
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
                const double preservedFlexure = preservedFlexureData[columnIndex];
                columns.flexuralDeflectionMeters[columnIndex] = preservedFlexure;
                columns.elevationMeters[columnIndex] =
                    (columns.elevationMeters[columnIndex] - meanElevationMeters) + preservedFlexure;
            }
        });
}

} // namespace derivean::simulation::planetEvolution::detail
