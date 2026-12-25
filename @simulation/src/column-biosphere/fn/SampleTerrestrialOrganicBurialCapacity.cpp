#include "column-biosphere/fn/EvolveColumnTerrestrialBiosphere.hpp"

#include "column-biosphere/constant/ColumnBiosphereConstants.hpp"
#include "column-biosphere/fn/EvaluateColumnVegetationTraits.hpp"
#include "column-biosphere/fn/EvaluateTerrestrialFloraLaws.hpp"
#include "column-biosphere/fn/InternalTerrestrialBiosphereHelpers.hpp"
#include "math/fn/Smoothstep.hpp"
#include "matter/fn/MaterialTotals.hpp"
#include "planet-columns/fn/DeterministicColumnChunks.hpp"

#include <algorithm>
#include <cstddef>

namespace derivean::simulation::columnBiosphere::detail {
namespace {

struct BurialCapacityChunk {
    double burialRate = 0.0;
    double weightedAridity = 0.0;
};

} // namespace

TerrestrialBurialCapacitySample sampleTerrestrialOrganicBurialCapacity(
    const planetColumns::PlanetColumns& columns, const columnHydrosphere::HydrosphereErosionClimateContext* climate,
    core::WorkQueue* workQueue) {
    TerrestrialBurialCapacitySample sample{};
    if (!columns.grid || columns.columnCount() == 0U || climate == nullptr || !climate->valid) {
        return sample;
    }
    const auto& grid = *columns.grid;
    const std::size_t cellCount = columns.columnCount();
    const std::size_t chunkSize = planetColumns::chooseDeterministicColumnChunkSize(cellCount);
    const std::size_t chunkCount = planetColumns::computeDeterministicChunkCount(cellCount, chunkSize);
    planetColumns::DeterministicChunkBuffer<BurialCapacityChunk> chunkBuffer(chunkCount);
    BurialCapacityChunk* chunks = chunkBuffer.data();
    const double carbonDioxidePascals = std::max(0.0, columns.atmosphere.carbonDioxidePartialPressurePascals);

    planetColumns::dispatchDeterministicChunks(
        cellCount, chunkSize, workQueue,
        [&](std::size_t chunkIndex, std::size_t beginIndex, std::size_t endIndex) noexcept {
            world::CompensatedSum burialRateSum{};
            world::CompensatedSum weightedAriditySum{};
            for (std::size_t index = beginIndex; index < endIndex; ++index) {
                const double vegetationMass = columns.vegetationCarbonMassKilograms[index];
                if (!(vegetationMass > 0.0) || columns.waterMassKilograms[index] > 0.0) {
                    continue;
                }
                const double area = std::max(grid.cellAreasSquareMeters[index], 1.0);
                double grossPrecipitation = 0.0;
                double cryosphereFraction = 0.0;
                bool isSubBoiling = false;
                const double aridity =
                    readTerrestrialColumnClimate(climate, index, grossPrecipitation, cryosphereFraction, isSubBoiling);
                if (!isSubBoiling || !(grossPrecipitation > 0.0)) {
                    continue;
                }
                const double solidGate =
                    1.0 - math::evaluateSmoothStep(0.0, moltenCrustCutoffLiquidFraction,
                                                   std::clamp(columns.surfaceLiquidFraction[index], 0.0, 1.0));
                if (!(solidGate > 0.0)) {
                    continue;
                }
                const ColumnVegetationTraits traits = evaluateColumnVegetationTraits(vegetationMass / area);
                const double climateProductivity = evaluateTerrestrialClimateProductivityFactor(
                    columns.surfaceTemperatureKelvin[index], grossPrecipitation, aridity, carbonDioxidePascals,
                    cryosphereFraction);
                const double localBurialRate = area *
                                               maximumTerrestrialNetPrimaryProductivityKilogramsPerSquareMeterPerYear *
                                               terrestrialOrganicBurialFractionOfProductivity * solidGate *
                                               traits.canopyCoverFraction * climateProductivity;
                if (localBurialRate > 0.0) {
                    world::accumulate(burialRateSum, localBurialRate);
                    world::accumulate(weightedAriditySum, localBurialRate * aridity);
                }
            }
            chunks[chunkIndex] = BurialCapacityChunk{
                .burialRate = world::combined(burialRateSum),
                .weightedAridity = world::combined(weightedAriditySum),
            };
        });

    world::CompensatedSum totalBurialRate{};
    world::CompensatedSum totalWeightedAridity{};
    for (std::size_t chunkIndex = 0U; chunkIndex < chunkCount; ++chunkIndex) {
        world::accumulate(totalBurialRate, chunks[chunkIndex].burialRate);
        world::accumulate(totalWeightedAridity, chunks[chunkIndex].weightedAridity);
    }
    sample.baseBurialRateCarbonKilogramsPerYear = world::combined(totalBurialRate);
    sample.weightedMeanAridityIndex =
        sample.baseBurialRateCarbonKilogramsPerYear > 0.0
            ? (world::combined(totalWeightedAridity) / sample.baseBurialRateCarbonKilogramsPerYear)
            : 1.0;
    return sample;
}

} // namespace derivean::simulation::columnBiosphere::detail
