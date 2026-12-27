#include "column-hydrosphere/fn/EvolveColumnHydrosphere.hpp"

#include "column-atmosphere/fn/ColumnAtmosphereSurfaceCoupling.hpp"
#include "column-hydrosphere/constant/ColumnHydrosphereConstants.hpp"
#include "column-hydrosphere/fn/BuildDepressionMergeTree.hpp"
#include "column-hydrosphere/fn/EvaluateHydrologicBoilingMask.hpp"
#include "column-hydrosphere/fn/RouteBasinFillSpillMerge.hpp"
#include "column-hydrosphere/fn/SpatialSurfaceWaterBalance.hpp"
#include "matter/fn/MaterialTotals.hpp"
#include "planet-columns/constant/PlanetColumnConstants.hpp"
#include "planet-columns/fn/DeterministicColumnChunks.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <vector>

namespace derivean::simulation::columnHydrosphere {

std::expected<void, std::string> relevelHydrostaticSurfaceBasins(planetColumns::PlanetColumns& columns,
                                                                 std::stop_token cancellation,
                                                                 core::WorkQueue* workQueue) {
    if (!columns.grid || columns.columnCount() == 0U) {
        return std::unexpected("Hydrostatic basin re-leveling requires initialized PlanetColumns");
    }
    if (cancellation.stop_requested()) {
        return std::unexpected("Hydrostatic basin re-leveling cancelled");
    }

    const double initialSpatialWaterMass = sumSpatialSurfaceWaterMassKilograms(columns, workQueue);
    if (!(initialSpatialWaterMass > 0.0)) {
        return {};
    }

    const auto& grid = *columns.grid;
    const std::uint32_t cellCount = columns.columnCount();
    constexpr double waterDensity = planetColumns::referenceWaterDensityKilogramsPerCubicMeter;
    constexpr double waterLoadFactor = waterDensity / planetColumns::referenceMantleDensityKilogramsPerCubicMeter;

    // 1. Reconstruct exact unloaded bedrock elevation preserving active flexuralDeflectionMeters identically.
    thread_local std::vector<double> unloadedBedrockElevations;
    unloadedBedrockElevations.assign(cellCount, 0.0);
    double* unloadedBedrockElevationData = unloadedBedrockElevations.data();
    const std::size_t chunkSize = planetColumns::chooseDeterministicColumnChunkSize(cellCount);
    const std::size_t chunkCount = planetColumns::computeDeterministicChunkCount(cellCount, chunkSize);
    planetColumns::dispatchDeterministicChunks(
        cellCount, chunkSize, workQueue, [&](std::size_t, std::size_t beginIndex, std::size_t endIndex) noexcept {
            for (std::size_t columnIndex = beginIndex; columnIndex < endIndex; ++columnIndex) {
                const double area = std::max(grid.cellAreasSquareMeters[columnIndex], 1.0);
                const double currentWaterDepth = columns.waterMassKilograms[columnIndex] / (area * waterDensity);
                unloadedBedrockElevationData[columnIndex] =
                    columns.elevationMeters[columnIndex] + waterLoadFactor * currentWaterDepth;
            }
        });

    if (cancellation.stop_requested()) {
        return std::unexpected("Hydrostatic basin re-leveling cancelled");
    }

    // 2. Exclude molten, supercritical, and locally superheated columns while conserving 100% of spatial water mass.
    const bool atmosphereActive =
        columns.parameters.enableAtmosphere && columns.atmosphere.surfacePressurePascals > 0.0;
    const double meanSurfaceTemperature =
        atmosphereActive ? planetColumns::computeSolidAngleWeightedMean(
                               grid.cellSolidAnglesSteradians, columns.surfaceTemperatureKelvin, 288.0, workQueue)
                         : 288.0;
    const double boilingThresholdKelvin =
        atmosphereActive ? detail::computeEffectiveLocalBoilingThresholdKelvin(columns, meanSurfaceTemperature) : 0.0;

    thread_local std::vector<std::uint8_t> subBoilingMask;
    thread_local std::vector<double> routedColumnWaterMass;
    subBoilingMask.assign(cellCount, 0U);
    routedColumnWaterMass.assign(cellCount, 0.0);
    world::CompensatedSum eligibleAreaSum{};
    world::CompensatedSum displacedHotWaterMassSum{};
    std::uint32_t eligibleColumnCount = 0U;
    for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        const bool moltenOrSupercritical = detail::isColumnMoltenOrSupercritical(columns, cellIndex);
        const bool locallySuperheated = atmosphereActive && boilingThresholdKelvin > 0.0 &&
                                        columns.surfaceTemperatureKelvin[cellIndex] > boilingThresholdKelvin;
        const double columnWaterMass = std::max(0.0, columns.waterMassKilograms[cellIndex]);
        if (moltenOrSupercritical || locallySuperheated) {
            if (columnWaterMass > 0.0) {
                world::accumulate(displacedHotWaterMassSum, columnWaterMass);
            }
        } else {
            subBoilingMask[cellIndex] = 1U;
            routedColumnWaterMass[cellIndex] = columnWaterMass;
            ++eligibleColumnCount;
            world::accumulate(eligibleAreaSum, std::max(grid.cellAreasSquareMeters[cellIndex], 0.0));
        }
    }

    const double totalEligibleArea = world::combined(eligibleAreaSum);
    if (eligibleColumnCount == 0U || !(totalEligibleArea > 0.0)) {
        // Leave boiling/molten planet water untouched so evolveColumnHydrosphere vaporizes it with latent heat closure.
        return {};
    }
    const double displacedHotWaterMass = world::combined(displacedHotWaterMassSum);
    if (displacedHotWaterMass > 0.0) {
        for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
            if (subBoilingMask[cellIndex] != 0U) {
                const double areaShare = std::max(grid.cellAreasSquareMeters[cellIndex], 0.0) / totalEligibleArea;
                routedColumnWaterMass[cellIndex] += displacedHotWaterMass * areaShare;
            }
        }
    }

    // 3. Re-level basins via exact coupled Fill-Spill-Merge with Airy water-load isostasy.
    thread_local DepressionMergeTree mergeTree{};
    buildDepressionMergeTreeInto(grid, unloadedBedrockElevations, subBoilingMask, mergeTree);
    if (cancellation.stop_requested()) {
        return std::unexpected("Hydrostatic basin re-leveling cancelled");
    }
    static_cast<void>(routeBasinFillSpillMerge(columns, mergeTree, routedColumnWaterMass, true, workQueue));

    // 4. Clamp any sea ice stranded on newly uplifted dry or shallowed columns with exact fusion latent heat closure.
    planetColumns::DeterministicChunkBuffer<double> chunkMeltedIceMassBuffer(chunkCount, 0.0);
    double* chunkMeltedIceMass = chunkMeltedIceMassBuffer.data();
    planetColumns::dispatchDeterministicChunks(
        cellCount, chunkSize, workQueue,
        [&](std::size_t chunkIndex, std::size_t beginIndex, std::size_t endIndex) noexcept {
            world::CompensatedSum localMeltedIceMass{};
            for (std::size_t columnIndex = beginIndex; columnIndex < endIndex; ++columnIndex) {
                const double priorIceMass = columns.surfaceIceMassKilograms[columnIndex];
                if (!(priorIceMass > 0.0)) {
                    if (!(columns.waterMassKilograms[columnIndex] > 0.0)) {
                        columns.surfaceIceMassKilograms[columnIndex] = 0.0;
                        columns.surfaceIceFraction[columnIndex] = 0.0;
                    }
                    continue;
                }
                const double availableWaterMass = std::max(0.0, columns.waterMassKilograms[columnIndex]);
                if (!(availableWaterMass > 0.0)) {
                    columns.surfaceIceMassKilograms[columnIndex] = 0.0;
                    columns.surfaceIceFraction[columnIndex] = 0.0;
                    world::accumulate(localMeltedIceMass, priorIceMass);
                } else if (priorIceMass > availableWaterMass) {
                    const double meltedMass = priorIceMass - availableWaterMass;
                    const double retainedRatio = availableWaterMass / priorIceMass;
                    columns.surfaceIceMassKilograms[columnIndex] = availableWaterMass;
                    columns.surfaceIceFraction[columnIndex] =
                        std::clamp(columns.surfaceIceFraction[columnIndex] * retainedRatio, 1.0e-12, 1.0);
                    world::accumulate(localMeltedIceMass, meltedMass);
                }
            }
            chunkMeltedIceMass[chunkIndex] = world::combined(localMeltedIceMass);
        });

    const double totalMeltedIceMass = planetColumns::sumDeterministicChunkTotals(chunkMeltedIceMassBuffer.span());
    if (totalMeltedIceMass > 0.0 && columns.parameters.enableAtmosphere) {
        const double fusionEnergyIntoCrustJoules = -totalMeltedIceMass * waterLatentHeatOfFusionJoulesPerKilogram;
        if (std::abs(fusionEnergyIntoCrustJoules) > 1.0) {
            const double actualEnergyIntoCrustJoules =
                columnAtmosphere::transferGlobalCrustThermalEnergy(columns, fusionEnergyIntoCrustJoules, workQueue);
            columns.atmosphere.volatileAndAtmosphereInternalEnergyJoules -= actualEnergyIntoCrustJoules;
        }
    }
    return {};
}

} // namespace derivean::simulation::columnHydrosphere
