// Cohesive planetary hydrosphere orchestrator (300 lines): boiling/evaporation/precipitation climate forcing, exact
// Fill-Spill-Merge basin routing, local Stefan/Hibler sea ice, mass-conserving continental ice sheets with eustatic
// sea-level coupling and GIA load feedback, and radiative atmosphere refresh.
#include "column-hydrosphere/fn/EvolveColumnHydrosphere.hpp"

#include "column-atmosphere/fn/AtmosphericRadiativeTransfer.hpp"
#include "column-atmosphere/fn/ColumnAtmosphereSurfaceCoupling.hpp"
#include "column-climate/fn/EvaluateLateralClimateHeatTransport.hpp"
#include "column-climate/fn/EvaluatePlanetaryOceanCirculation.hpp"
#include "column-climate/fn/StepClimateCacheHelpers.hpp"
#include "column-hydrosphere/constant/ColumnHydrosphereConstants.hpp"
#include "column-hydrosphere/fn/BuildDepressionMergeTree.hpp"
#include "column-hydrosphere/fn/EvaluateColumnContinentalIce.hpp"
#include "column-hydrosphere/fn/EvaluateColumnSeaIce.hpp"
#include "column-hydrosphere/fn/EvaluateHydrologicClimateForcing.hpp"
#include "column-hydrosphere/fn/EvaluateHydrologicPrecipitationWeights.hpp"
#include "column-hydrosphere/fn/RouteBasinFillSpillMerge.hpp"
#include "column-hydrosphere/fn/SpatialSurfaceWaterBalance.hpp"
#include "planet-columns/constant/PlanetColumnConstants.hpp"
#include "planet-columns/fn/DeterministicColumnChunks.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <vector>

namespace derivean::simulation::columnHydrosphere {

std::expected<ColumnHydrosphereStepSummary, std::string> evolveColumnHydrosphere(
    planetColumns::PlanetColumns& columns, const time::PhysicalInterval& interval, std::stop_token cancellation,
    core::WorkQueue* workQueue, bool applyClimateWeatherCycle, HydrosphereErosionClimateContext* erosionClimateOut,
    std::vector<double>* oceanBasalHeatFluxCacheInOut, columnClimate::StepClimateTransferCache* stepClimateCache,
    double seaIceDurationOverrideSeconds, bool applyCoupledWaterLoadIsostasy) {
    ColumnHydrosphereStepSummary summary{};
    if (erosionClimateOut != nullptr) {
        *erosionClimateOut = HydrosphereErosionClimateContext{};
    }
    if (!columns.grid || columns.columnCount() == 0U) {
        return std::unexpected("Column hydrosphere evolution requires initialized PlanetColumns");
    }
    const double durationSeconds = interval.durationSeconds.toDouble();
    if (!std::isfinite(durationSeconds) || durationSeconds < 0.0) {
        return std::unexpected("Column hydrosphere evolution requires a non-negative step duration");
    }
    if (cancellation.stop_requested()) {
        return std::unexpected("Column hydrosphere evolution cancelled");
    }

    const double initialSpatialWaterEquivalentMass =
        sumTotalSpatialSurfaceWaterEquivalentMassKilograms(columns, workQueue);
    const double initialCondensedBufferMass = columns.parameters.enableAtmosphere
                                                  ? std::max(0.0, columns.atmosphere.condensedSurfaceWaterMassKilograms)
                                                  : 0.0;
    if (!(initialSpatialWaterEquivalentMass > 0.0) && !(initialCondensedBufferMass > 0.0)) {
        const std::uint32_t cellCount = columns.columnCount();
        for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
            columns.surfaceIceMassKilograms[cellIndex] = 0.0;
            columns.surfaceIceFraction[cellIndex] = 0.0;
            if (columns.elevationMeters[cellIndex] <= 0.0) {
                ++summary.drySubZeroColumnCount;
            }
        }
        return summary;
    }

    const auto& grid = *columns.grid;
    const std::uint32_t cellCount = columns.columnCount();

    // 1. Build routing bedrock elevations (unloading local Airy water depression when coupled Airy isostasy is active
    //    and adding Archimedes flotation height on grounded continental ice sheets).
    thread_local std::vector<double> unloadedBedrockElevations;
    buildBasinRoutingBedrockElevations(columns, unloadedBedrockElevations, applyCoupledWaterLoadIsostasy, workQueue);

    if (cancellation.stop_requested()) {
        return std::unexpected("Column hydrosphere evolution cancelled");
    }

    // 2. Apply boiling off superheated/molten crust, Clausius-Clapeyron evaporation, atmospheric moisture transport,
    //    Hadley/Ferrel/orographic precipitation, and Budyko (1974) aridity closure.
    const double midpointElapsedSeconds = interval.beginSeconds.toDouble() + 0.5 * durationSeconds;
    thread_local std::vector<double> routedColumnWaterMass;
    thread_local std::vector<std::uint8_t> subBoilingMask;
    columnClimate::TwoDimensionalSurfaceWindField cachedSurfaceWindField{};
    HydrosphereErosionClimateContext localClimateContext{};
    HydrosphereErosionClimateContext* activeClimateContext =
        erosionClimateOut != nullptr
            ? erosionClimateOut
            : ((applyClimateWeatherCycle && durationSeconds > 0.0) ? &localClimateContext : nullptr);
    const HydrologicClimateForcingResult forcingResult = evaluateHydrologicClimateForcing(
        columns, unloadedBedrockElevations, midpointElapsedSeconds, durationSeconds, applyClimateWeatherCycle,
        routedColumnWaterMass, subBoilingMask, workQueue, activeClimateContext, &cachedSurfaceWindField,
        stepClimateCache, unloadedBedrockElevations, applyCoupledWaterLoadIsostasy);

    if (cancellation.stop_requested()) {
        return std::unexpected("Column hydrosphere evolution cancelled");
    }

    if (forcingResult.boiledEntireInventoryToVapor) {
        // Re-zero-mean unloaded bedrock elevations in O(N) after complete vaporization without building a merge tree.
        const double meanUnloadedElevation = planetColumns::computeSolidAngleWeightedMean(
            grid.cellSolidAnglesSteradians, unloadedBedrockElevations, 0.0, workQueue);
        for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
            columns.waterMassKilograms[cellIndex] = 0.0;
            columns.surfaceIceMassKilograms[cellIndex] = 0.0;
            columns.surfaceIceFraction[cellIndex] = 0.0;
            const double zeroMeanElevation = unloadedBedrockElevations[cellIndex] - meanUnloadedElevation;
            columns.elevationMeters[cellIndex] = zeroMeanElevation;
            if (zeroMeanElevation <= 0.0) {
                ++summary.drySubZeroColumnCount;
            }
        }
        if (columns.parameters.enableAtmosphere && columns.atmosphere.surfacePressurePascals > 0.0) {
            const auto surfaceSummary = columnAtmosphere::summarizeGlobalSurfaceColumns(columns, workQueue);
            columnAtmosphere::refreshRadiativeAtmosphereState(
                columns.atmosphere, columns.parameters.surfaceGravityMetersPerSecondSquared,
                surfaceSummary.meanSurfaceTemperatureKelvin, surfaceSummary.meanBareBondAlbedo,
                surfaceSummary.totalSpatialSurfaceWaterMassKilograms);
        }
        summary.boiledWaterMassKilograms = forcingResult.boiledWaterMassKilograms;
        return summary;
    }

    // Record authoritative pre-routing spatial sea-ice mass after any subcritical Dalton equilibration so post-routing
    // freeze/melt phase changes exchange exact fusion latent heat (Feistel & Wagner 2006) with zero double-counting.
    const double previousTotalSeaIceMass = sumSpatialSurfaceIceMassKilograms(columns, workQueue);

    // 3. Build deterministic lower-star spherical depression merge tree strictly over sub-boiling columns and solve
    //    exact coupled Fill-Spill-Merge so runoff never settles back onto molten or superheated pits.
    thread_local DepressionMergeTree mergeTree{};
    buildDepressionMergeTreeInto(grid, unloadedBedrockElevations, subBoilingMask, mergeTree);
    if (cancellation.stop_requested()) {
        return std::unexpected("Column hydrosphere evolution cancelled");
    }
    summary =
        routeBasinFillSpillMerge(columns, mergeTree, routedColumnWaterMass, applyCoupledWaterLoadIsostasy, workQueue);

    // 4. Update authoritative per-column sea ice strictly on wet sub-freezing columns and close fusion latent heat,
    //    modulating polar ocean basal heat flux by Stommel-Ekman ocean heat convergence when sea ice can form.
    std::vector<double> oceanBasalHeatFluxWattsPerSquareMeter;
    bool hasSubFreezingOceanColumn = false;
    if (columns.parameters.enableAtmosphere && columns.atmosphere.surfacePressurePascals > 0.0 &&
        !columns.parameters.uniformInsolationControl) {
        for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
            if (columns.waterMassKilograms[cellIndex] > 0.0 &&
                (columns.surfaceTemperatureKelvin[cellIndex] < seaIceFreezingOnsetTemperatureKelvin ||
                 columns.surfaceIceMassKilograms[cellIndex] > 0.0)) {
                hasSubFreezingOceanColumn = true;
                break;
            }
        }
    }
    if (hasSubFreezingOceanColumn) {
        const bool reuseCachedBasalFlux = !applyClimateWeatherCycle && oceanBasalHeatFluxCacheInOut != nullptr &&
                                          oceanBasalHeatFluxCacheInOut->size() == cellCount;
        if (reuseCachedBasalFlux) {
            oceanBasalHeatFluxWattsPerSquareMeter = *oceanBasalHeatFluxCacheInOut;
        } else {
            const double meanSurfaceTemperature =
                cachedSurfaceWindField.meanSurfaceTemperatureKelvin > 0.0
                    ? cachedSurfaceWindField.meanSurfaceTemperatureKelvin
                    : planetColumns::computeSolidAngleWeightedMean(grid.cellSolidAnglesSteradians,
                                                                   columns.surfaceTemperatureKelvin, 288.0, workQueue);
            const auto currentOceanMask =
                columnClimate::computeActiveOceanMaskSignature(columns, meanSurfaceTemperature);
            const bool canReuseStepOcean = columnClimate::canReuseCachedOceanCirculation(
                stepClimateCache, cellCount, currentOceanMask, meanSurfaceTemperature,
                columns.atmosphere.surfacePressurePascals);
            columnClimate::PlanetaryOceanCirculationField computedOceanCirculation{};
            const columnClimate::PlanetaryOceanCirculationField* activeOceanCirculation = nullptr;
            if (canReuseStepOcean) {
                activeOceanCirculation = &stepClimateCache->oceanCirculationField;
            } else {
                const bool hasCachedStepWind = cachedSurfaceWindField.windSpeedTenMetersPerSecond.size() == cellCount;
                computedOceanCirculation =
                    hasCachedStepWind
                        ? columnClimate::evaluatePlanetaryOceanCirculation(columns, cachedSurfaceWindField, workQueue)
                        : columnClimate::evaluatePlanetaryOceanCirculation(columns, midpointElapsedSeconds, workQueue);
                activeOceanCirculation = &computedOceanCirculation;
                if (computedOceanCirculation.hasActiveOceanCirculation &&
                    computedOceanCirculation.barotropicStreamfunctionCubicMetersPerSecond.size() == cellCount) {
                    columnClimate::commitFloatWarmStartVector(
                        computedOceanCirculation.barotropicStreamfunctionCubicMetersPerSecond,
                        columns.oceanStreamfunctionWarmStartCubicMetersPerSecond, false);
                }
                if (stepClimateCache != nullptr) {
                    const bool pairedWithCachedWind =
                        applyClimateWeatherCycle && hasCachedStepWind && stepClimateCache->hasSurfaceWindField;
                    columnClimate::recordCachedOceanCirculation(
                        *stepClimateCache, computedOceanCirculation, currentOceanMask, meanSurfaceTemperature,
                        columns.atmosphere.surfacePressurePascals, pairedWithCachedWind);
                }
            }
            if (activeOceanCirculation->hasActiveOceanCirculation &&
                activeOceanCirculation->oceanHeatConvergenceWattsPerSquareMeter.size() == cellCount) {
                oceanBasalHeatFluxWattsPerSquareMeter.assign(cellCount, temperatePolarOceanHeatFluxWattsPerSquareMeter);
                for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
                    if (activeOceanCirculation->activeOceanMask[cellIndex] != 0U) {
                        oceanBasalHeatFluxWattsPerSquareMeter[cellIndex] =
                            columnClimate::computeOceanBasalHeatFluxWattsPerSquareMeter(
                                activeOceanCirculation->oceanHeatConvergenceWattsPerSquareMeter[cellIndex]);
                    }
                }
            }
            if (oceanBasalHeatFluxCacheInOut != nullptr) {
                *oceanBasalHeatFluxCacheInOut = oceanBasalHeatFluxWattsPerSquareMeter;
            }
        }
    }
    const double effectiveSeaIceDurationSeconds =
        seaIceDurationOverrideSeconds >= 0.0 ? seaIceDurationOverrideSeconds : durationSeconds;
    const ColumnSeaIceEvaluationResult seaIce =
        evaluateColumnSeaIce(columns, previousTotalSeaIceMass, workQueue, oceanBasalHeatFluxWattsPerSquareMeter,
                             effectiveSeaIceDurationSeconds);
    if (activeClimateContext != nullptr && activeClimateContext->valid) {
        detail::finalizeHydrosphereTerrestrialCryosphereContext(columns, *activeClimateContext);
    }

    // 5. Evolve mass-conserving grounded continental ice sheets on subaerial land (waterMassKilograms == 0) with exact
    //    eustatic ocean mass transfer, local fusion latent heat, and GIA bedrock Airy load feedback when active.
    if (applyClimateWeatherCycle && durationSeconds > 0.0 && activeClimateContext != nullptr &&
        activeClimateContext->valid) {
        // Refresh routing bedrock elevations from post-Step-3 columns so any marine transgression or supraglacial
        // refreeze in Step 3 is reflected cleanly before Step 5 applies continental-ice draft and GIA deltas.
        buildBasinRoutingBedrockElevations(columns, unloadedBedrockElevations, applyCoupledWaterLoadIsostasy,
                                           workQueue);
        thread_local std::vector<double> priorContinentalIceMass;
        priorContinentalIceMass.assign(cellCount, 0.0);
        for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
            if (!(columns.waterMassKilograms[cellIndex] > 0.0)) {
                priorContinentalIceMass[cellIndex] = std::max(0.0, columns.surfaceIceMassKilograms[cellIndex]);
            }
        }
        thread_local std::vector<double> returnedMeltwaterPerColumn;
        const ContinentalIceStepResult continentalIce = evaluateColumnContinentalIceSheets(
            columns, *activeClimateContext, durationSeconds, workQueue, &returnedMeltwaterPerColumn);
        if (continentalIce.anyIceMassChanged) {
            constexpr double waterDensity = planetColumns::referenceWaterDensityKilogramsPerCubicMeter;
            constexpr double inverseMantleDensity = 1.0 / planetColumns::referenceMantleDensityKilogramsPerCubicMeter;
            for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
                const double nextContinentalIce = columns.waterMassKilograms[cellIndex] > 0.0
                                                      ? 0.0
                                                      : std::max(0.0, columns.surfaceIceMassKilograms[cellIndex]);
                const double deltaIceMass = nextContinentalIce - priorContinentalIceMass[cellIndex];
                if (std::abs(deltaIceMass) > 0.0) {
                    const double area = std::max(grid.cellAreasSquareMeters[cellIndex], 1.0);
                    // Update routing elevation by Archimedes flotation draft delta minus GIA bedrock Airy depression.
                    const double draftDelta = deltaIceMass / (area * waterDensity);
                    const double airyDepressionDelta =
                        applyCoupledWaterLoadIsostasy ? (deltaIceMass * inverseMantleDensity / area) : 0.0;
                    unloadedBedrockElevations[cellIndex] += (draftDelta - airyDepressionDelta);
                }
            }
            buildDepressionMergeTreeInto(grid, unloadedBedrockElevations, subBoilingMask, mergeTree);
            bool anyRemainingLiquidWater = false;
            for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
                const double combinedLiquid = std::max(0.0, columns.waterMassKilograms[cellIndex]) +
                                              std::max(0.0, returnedMeltwaterPerColumn[cellIndex]);
                routedColumnWaterMass[cellIndex] = combinedLiquid;
                anyRemainingLiquidWater = anyRemainingLiquidWater || (combinedLiquid > 0.0);
            }
            if (anyRemainingLiquidWater) {
                summary = routeBasinFillSpillMerge(columns, mergeTree, routedColumnWaterMass,
                                                   applyCoupledWaterLoadIsostasy, workQueue);
            } else if (applyCoupledWaterLoadIsostasy) {
                thread_local std::vector<double> bareBedrockElevations;
                bareBedrockElevations.resize(cellCount);
                for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
                    const double area = std::max(grid.cellAreasSquareMeters[cellIndex], 1.0);
                    const double groundedIceDraftMeters =
                        std::max(0.0, columns.surfaceIceMassKilograms[cellIndex]) / (area * waterDensity);
                    bareBedrockElevations[cellIndex] = unloadedBedrockElevations[cellIndex] - groundedIceDraftMeters;
                }
                const double meanBareElevation = planetColumns::computeSolidAngleWeightedMean(
                    grid.cellSolidAnglesSteradians, bareBedrockElevations, 0.0, workQueue);
                for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
                    columns.elevationMeters[cellIndex] = bareBedrockElevations[cellIndex] - meanBareElevation;
                }
            }
            detail::finalizeHydrosphereTerrestrialCryosphereContext(columns, *activeClimateContext);
        }
    }
    if (columns.parameters.enableAtmosphere && columns.atmosphere.surfacePressurePascals > 0.0) {
        const auto surfaceSummary = columnAtmosphere::summarizeGlobalSurfaceColumns(columns, workQueue);
        columnAtmosphere::refreshRadiativeAtmosphereState(
            columns.atmosphere, columns.parameters.surfaceGravityMetersPerSecondSquared,
            surfaceSummary.meanSurfaceTemperatureKelvin, surfaceSummary.meanBareBondAlbedo,
            surfaceSummary.totalSpatialSurfaceWaterMassKilograms);
    }
    summary.iceCoveredColumnCount = seaIce.iceCoveredColumnCount;
    summary.seaIceAreaFraction = seaIce.seaIceAreaFraction;
    summary.totalSeaIceMassKilograms = seaIce.totalSeaIceMassKilograms;
    summary.maximumSeaIceThicknessMeters = seaIce.maximumSeaIceThicknessMeters;
    summary.evaporatedWaterMassKilograms = forcingResult.evaporatedWaterMassKilograms;
    summary.precipitatedWaterMassKilograms = forcingResult.precipitatedWaterMassKilograms;
    summary.boiledWaterMassKilograms = forcingResult.boiledWaterMassKilograms;
    return summary;
}

} // namespace derivean::simulation::columnHydrosphere
