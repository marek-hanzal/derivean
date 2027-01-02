#include "column-hydrosphere/fn/EvolveColumnHydrosphere.hpp"

#include "column-hydrosphere/fn/BuildDepressionMergeTree.hpp"
#include "column-hydrosphere/fn/EvaluateHydrologicBoilingMask.hpp"
#include "column-hydrosphere/fn/HydrosphereRoutingWorkspace.hpp"
#include "column-hydrosphere/fn/RouteBasinFillSpillMerge.hpp"
#include "column-hydrosphere/fn/SpatialSurfaceWaterBalance.hpp"
#include "matter/fn/MaterialTotals.hpp"
#include "planet-columns/fn/ColumnMechanicalEnergy.hpp"
#include "planet-columns/fn/DeterministicColumnChunks.hpp"
#include "scratch-memory/service/ThreadLocalVectorPool.hpp"

#include <algorithm>
#include <cstdint>
#include <vector>

namespace derivean::simulation::columnHydrosphere {

std::expected<void, std::string> relevelHydrostaticSurfaceBasins(planetColumns::PlanetColumns& columns,
                                                                 std::stop_token cancellation,
                                                                 core::WorkQueue* workQueue,
                                                                 bool applyCoupledWaterLoadIsostasy) {
    if (!columns.grid || columns.columnCount() == 0U) {
        return std::unexpected("Hydrostatic basin re-leveling requires initialized PlanetColumns");
    }
    if (cancellation.stop_requested()) {
        return std::unexpected("Hydrostatic basin re-leveling cancelled");
    }

    const double initialSpatialWaterMass = sumSpatialSurfaceWaterMassKilograms(columns, workQueue);
    const double initialCondensedBufferMass = columns.parameters.enableAtmosphere
                                                  ? std::max(0.0, columns.atmosphere.condensedSurfaceWaterMassKilograms)
                                                  : 0.0;
    // Drain the 0D condensed water buffer here ONLY on a first-ocean condensation step (when no spatial ocean exists
    // yet) so pre-atmosphere basin routing populates marine basins for ocean albedo and marine shelf/pelagic carbonate
    // placement without bypassing Budyko aridity filtering on subsequent steps once oceans are established.
    const bool drainFirstOceanCondensedBuffer = !(initialSpatialWaterMass > 0.0) && (initialCondensedBufferMass > 0.0);
    if (!(initialSpatialWaterMass > 0.0) && !drainFirstOceanCondensedBuffer) {
        return {};
    }

    const auto& grid = *columns.grid;
    const std::uint32_t cellCount = columns.columnCount();
    planetColumns::ColumnMechanicalEnergyCapture mechanicalCapture(columns, workQueue);

    // 1. Build routing bedrock elevations (unloading local Airy water depression when coupled Airy isostasy is active
    //    and adding Archimedes flotation height on grounded continental ice sheets).
    auto& routingWorkspace = detail::acquireThreadLocalHydrosphereRoutingWorkspace();
    scratchMemory::ScopedPooledWorkspace<detail::HydrosphereRoutingWorkspace> pooledRoutingWorkspace(routingWorkspace,
                                                                                                     cellCount);
    auto& routingBedrockElevations = routingWorkspace.unloadedBedrockElevations;
    buildBasinRoutingBedrockElevations(columns, routingBedrockElevations, applyCoupledWaterLoadIsostasy, workQueue);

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

    auto& subBoilingMask = routingWorkspace.subBoilingMask;
    auto& routedColumnWaterMass = routingWorkspace.routedColumnWaterMass;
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
    const double distributedGlobalWaterMass =
        world::combined(displacedHotWaterMassSum) + (drainFirstOceanCondensedBuffer ? initialCondensedBufferMass : 0.0);
    if (distributedGlobalWaterMass > 0.0) {
        for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
            if (subBoilingMask[cellIndex] != 0U) {
                const double areaShare = std::max(grid.cellAreasSquareMeters[cellIndex], 0.0) / totalEligibleArea;
                routedColumnWaterMass[cellIndex] += distributedGlobalWaterMass * areaShare;
            }
        }
    }

    // 3. Re-level basins via exact Fill-Spill-Merge (which also conserves grounded continental ice across marine
    //    transgressions and melts stranded sea ice strictly locally with exact fusion latent heat closure).
    auto& mergeTree = routingWorkspace.mergeTree;
    buildDepressionMergeTreeInto(grid, routingBedrockElevations, subBoilingMask, mergeTree);
    if (cancellation.stop_requested()) {
        return std::unexpected("Hydrostatic basin re-leveling cancelled");
    }
    if (drainFirstOceanCondensedBuffer) {
        columns.atmosphere.condensedSurfaceWaterMassKilograms = 0.0;
    }
    static_cast<void>(
        routeBasinFillSpillMerge(columns, mergeTree, routedColumnWaterMass, applyCoupledWaterLoadIsostasy, workQueue));
    planetColumns::reconcileColumnMechanicalEnergy(columns, mechanicalCapture, workQueue);
    return {};
}

} // namespace derivean::simulation::columnHydrosphere
