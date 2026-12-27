// Cohesive hydrostatic basin water-level commit, shoreline sea-ice/continental-ice conservation, local fusion
// latent-heat closure, and coupled water-load Airy isostasy update (292 lines).
#include "column-hydrosphere/fn/RouteBasinFillSpillMergeInternal.hpp"

#include "column-atmosphere/fn/ColumnAtmosphereSurfaceCoupling.hpp"
#include "column-hydrosphere/constant/ColumnHydrosphereConstants.hpp"
#include "matter/fn/MaterialTotals.hpp"
#include "planet-columns/constant/PlanetColumnConstants.hpp"
#include "planet-columns/fn/DeterministicColumnChunks.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <span>
#include <vector>

namespace derivean::simulation::columnHydrosphere::detail {

std::uint32_t findActiveBasinOwner(std::vector<std::uint32_t>& activeOwner, std::uint32_t nodeIndex) noexcept {
    std::uint32_t root = nodeIndex;
    while (activeOwner[root] != root) {
        root = activeOwner[root];
    }
    std::uint32_t cursor = nodeIndex;
    while (activeOwner[cursor] != root) {
        const std::uint32_t next = activeOwner[cursor];
        activeOwner[cursor] = root;
        cursor = next;
    }
    return root;
}

ColumnHydrosphereStepSummary commitBasinWaterLevelsAndIsostasy(
    planetColumns::PlanetColumns& columns, const DepressionMergeTree& mergeTree,
    std::vector<std::uint32_t>& activeOwner, std::span<const double> nodeEffectiveWaterVolume,
    std::span<const double> basinMinimumElevationMeters, std::span<const double> resolvedRelativeLevelMeters,
    double targetTotalWaterMass, double effectiveLoadFactor, double effectiveVolumeFactor,
    bool applyCoupledWaterLoadIsostasy, BasinFillSpillMergeWorkspace& workspace, core::WorkQueue* workQueue) {
    ColumnHydrosphereStepSummary summary{};
    const auto& grid = *columns.grid;
    const std::uint32_t cellCount = columns.columnCount();
    const std::size_t nodeCount = mergeTree.nodes.size();
    constexpr double waterDensity = planetColumns::referenceWaterDensityKilogramsPerCubicMeter;

    // Fully compress activeOwner once before parallel chunk reads so lookups inside dispatchDeterministicChunks are
    // strictly read-only and race-free.
    for (std::uint32_t nodeIndex = 0U; nodeIndex < nodeCount; ++nodeIndex) {
        activeOwner[nodeIndex] = findActiveBasinOwner(activeOwner, nodeIndex);
    }

    // Snapshot pre-routing waterMassKilograms so floating sea ice (previousWater > 0) vs grounded continental ice
    // sheets (previousWater == 0) are conserved without silent clipping across drying/flooding shoreline cells.
    workspace.previousWaterMassKilograms.assign(columns.waterMassKilograms.begin(), columns.waterMassKilograms.end());

    workspace.rawBasinMassSums.assign(nodeCount, world::CompensatedSum{});
    auto& rawBasinMassSums = workspace.rawBasinMassSums;
    for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        const std::uint32_t ownerNode = mergeTree.cellOwnerNodeIndices[cellIndex];
        if (ownerNode != invalidDepressionNodeIndex && targetTotalWaterMass > 0.0) {
            const std::uint32_t basinNode = activeOwner[ownerNode];
            if (nodeEffectiveWaterVolume[basinNode] > 0.0 && resolvedRelativeLevelMeters[basinNode] > 0.0) {
                const double relativeBedElevation =
                    mergeTree.unloadedElevationMeters[cellIndex] - basinMinimumElevationMeters[basinNode];
                const double effectiveSubmergence = resolvedRelativeLevelMeters[basinNode] - relativeBedElevation;
                if (effectiveSubmergence > 0.0) {
                    const double depthMeters = effectiveSubmergence / effectiveVolumeFactor;
                    const double massKilograms =
                        waterDensity * std::max(grid.cellAreasSquareMeters[cellIndex], 0.0) * depthMeters;
                    columns.waterMassKilograms[cellIndex] = massKilograms;
                    world::accumulate(rawBasinMassSums[basinNode], massKilograms);
                    continue;
                }
            }
        }
        columns.waterMassKilograms[cellIndex] = 0.0;
    }

    // Normalize residual ~1e-15 rounding strictly within each independent active basin (never across continents).
    workspace.basinNormalizationScale.assign(nodeCount, 0.0);
    auto& basinNormalizationScale = workspace.basinNormalizationScale;
    for (std::size_t nodeIndex = 0U; nodeIndex < nodeCount; ++nodeIndex) {
        if (activeOwner[nodeIndex] == nodeIndex && nodeEffectiveWaterVolume[nodeIndex] > 0.0) {
            const double rawBasinMass = world::combined(rawBasinMassSums[nodeIndex]);
            const double targetBasinMass = (nodeEffectiveWaterVolume[nodeIndex] / effectiveVolumeFactor) * waterDensity;
            if (rawBasinMass > 0.0 && targetBasinMass > 0.0) {
                basinNormalizationScale[nodeIndex] = targetBasinMass / rawBasinMass;
            }
        }
    }

    const std::size_t chunkSize = planetColumns::chooseDeterministicColumnChunkSize(cellCount);
    const std::size_t chunkCount = planetColumns::computeDeterministicChunkCount(cellCount, chunkSize);
    planetColumns::DeterministicChunkBuffer<double> chunkWeightedElevationBuffer(chunkCount, 0.0);
    planetColumns::DeterministicChunkBuffer<double> chunkSolidAngleBuffer(chunkCount, 0.0);
    double* chunkWeightedElevation = chunkWeightedElevationBuffer.data();
    double* chunkSolidAngle = chunkSolidAngleBuffer.data();
    workspace.unshiftedLoadedElevations.assign(applyCoupledWaterLoadIsostasy ? cellCount : 0U, 0.0);
    auto& unshiftedLoadedElevations = workspace.unshiftedLoadedElevations;
    workspace.strandedSeaIceMeltEnergyJoules.assign(cellCount, 0.0);
    auto& strandedSeaIceMeltEnergyJoules = workspace.strandedSeaIceMeltEnergyJoules;
    planetColumns::DeterministicChunkBuffer<std::uint8_t> chunkHasStrandedMeltBuffer(chunkCount, 0U);
    std::uint8_t* chunkHasStrandedMelt = chunkHasStrandedMeltBuffer.data();

    planetColumns::dispatchDeterministicChunks(
        cellCount, chunkSize, workQueue,
        [&](std::size_t chunkIndex, std::size_t beginIndex, std::size_t endIndex) noexcept {
            world::CompensatedSum localWeightedElevation{};
            world::CompensatedSum localSolidAngle{};
            std::uint8_t localHasStrandedMelt = 0U;
            for (std::size_t columnIndex = beginIndex; columnIndex < endIndex; ++columnIndex) {
                if (columns.waterMassKilograms[columnIndex] > 0.0) {
                    const std::uint32_t ownerNode = mergeTree.cellOwnerNodeIndices[columnIndex];
                    const std::uint32_t basinNode = activeOwner[ownerNode];
                    columns.waterMassKilograms[columnIndex] *= basinNormalizationScale[basinNode];
                }

                // Preserve grounded continental ice (previousWater == 0) across marine transgression and melt any
                // stranded floating sea ice (previousWater > 0 && priorIce > newWater) strictly locally.
                const double previousWaterMass = workspace.previousWaterMassKilograms[columnIndex];
                const double newLiquidWaterMass = columns.waterMassKilograms[columnIndex];
                const double priorIceMass = std::max(0.0, columns.surfaceIceMassKilograms[columnIndex]);
                const double area = std::max(grid.cellAreasSquareMeters[columnIndex], 1.0);
                double priorGroundedIceDraftMeters = 0.0;
                if (previousWaterMass > 0.0) {
                    if (priorIceMass > 0.0 && newLiquidWaterMass < priorIceMass) {
                        if (!(newLiquidWaterMass > 0.0)) {
                            columns.surfaceIceMassKilograms[columnIndex] = 0.0;
                            columns.surfaceIceFraction[columnIndex] = 0.0;
                            strandedSeaIceMeltEnergyJoules[columnIndex] =
                                -priorIceMass * waterLatentHeatOfFusionJoulesPerKilogram;
                            localHasStrandedMelt = 1U;
                        } else {
                            const double meltedExcessIceMass = priorIceMass - newLiquidWaterMass;
                            const double retainedRatio = newLiquidWaterMass / priorIceMass;
                            columns.surfaceIceMassKilograms[columnIndex] = newLiquidWaterMass;
                            columns.surfaceIceFraction[columnIndex] =
                                std::clamp(columns.surfaceIceFraction[columnIndex] * retainedRatio, 1.0e-12, 1.0);
                            strandedSeaIceMeltEnergyJoules[columnIndex] =
                                -meltedExcessIceMass * waterLatentHeatOfFusionJoulesPerKilogram;
                            localHasStrandedMelt = 1U;
                        }
                    } else if (!(priorIceMass > 0.0) && !(newLiquidWaterMass > 0.0)) {
                        columns.surfaceIceMassKilograms[columnIndex] = 0.0;
                        columns.surfaceIceFraction[columnIndex] = 0.0;
                    }
                } else if (priorIceMass > 0.0) {
                    priorGroundedIceDraftMeters = priorIceMass / (area * waterDensity);
                    if (newLiquidWaterMass > 0.0) {
                        const std::uint32_t ownerNode = mergeTree.cellOwnerNodeIndices[columnIndex];
                        const std::uint32_t basinNode = activeOwner[ownerNode];
                        const double basinTotalDepthMeters =
                            resolvedRelativeLevelMeters[basinNode] / effectiveVolumeFactor;
                        const bool marineOrDeepLakeFlotation =
                            basinTotalDepthMeters >= priorGroundedIceDraftMeters ||
                            columns.surfaceTemperatureKelvin[columnIndex] >= seaIceFreezingOnsetTemperatureKelvin;
                        if (marineOrDeepLakeFlotation) {
                            // Marine flotation above grounding line: absorb prior grounded ice into total column
                            // waterMass so H2O mass, ice phase state, and Archimedes surface z_bed + d_tot = S match.
                            columns.waterMassKilograms[columnIndex] = newLiquidWaterMass + priorIceMass;
                        } else {
                            // Shallow supraglacial water in a sub-freezing subglacial bowl cannot float a thicker
                            // grounded ice sheet; refreeze locally onto the grounded ice column conserving H2O +
                            // energy.
                            columns.waterMassKilograms[columnIndex] = 0.0;
                            const double nextIceMass = priorIceMass + newLiquidWaterMass;
                            columns.surfaceIceMassKilograms[columnIndex] = nextIceMass;
                            const double nextIceThickness = nextIceMass / (area * seaIceDensityKilogramsPerCubicMeter);
                            columns.surfaceIceFraction[columnIndex] = std::clamp(
                                nextIceThickness / (nextIceThickness + continentalIceCoverScaleThicknessMeters),
                                1.0e-12, 1.0);
                            strandedSeaIceMeltEnergyJoules[columnIndex] =
                                newLiquidWaterMass * waterLatentHeatOfFusionJoulesPerKilogram;
                            localHasStrandedMelt = 1U;
                        }
                    }
                } else {
                    columns.surfaceIceMassKilograms[columnIndex] = 0.0;
                    columns.surfaceIceFraction[columnIndex] = 0.0;
                }

                if (applyCoupledWaterLoadIsostasy) {
                    const double newLiquidDepthMeters = newLiquidWaterMass / (area * waterDensity);
                    const double baseBedrockElevation =
                        mergeTree.unloadedElevationMeters[columnIndex] - priorGroundedIceDraftMeters;
                    const double loadedElevation = baseBedrockElevation - effectiveLoadFactor * newLiquidDepthMeters;
                    unshiftedLoadedElevations[columnIndex] = loadedElevation;
                    const double solidAngle = grid.cellSolidAnglesSteradians[columnIndex];
                    world::accumulate(localWeightedElevation, solidAngle * loadedElevation);
                    world::accumulate(localSolidAngle, solidAngle);
                }
            }
            chunkWeightedElevation[chunkIndex] = world::combined(localWeightedElevation);
            chunkSolidAngle[chunkIndex] = world::combined(localSolidAngle);
            chunkHasStrandedMelt[chunkIndex] = localHasStrandedMelt;
        });

    bool hasStrandedSeaIceMelt = false;
    for (std::size_t chunkIndex = 0U; chunkIndex < chunkCount; ++chunkIndex) {
        if (chunkHasStrandedMelt[chunkIndex] != 0U) {
            hasStrandedSeaIceMelt = true;
            break;
        }
    }
    if (hasStrandedSeaIceMelt && columns.parameters.enableAtmosphere) {
        world::CompensatedSum positiveEnergySum{};
        world::CompensatedSum negativeEnergyMagnitudeSum{};
        for (const double cellEnergyJoules : strandedSeaIceMeltEnergyJoules) {
            if (cellEnergyJoules > 0.0) {
                world::accumulate(positiveEnergySum, cellEnergyJoules);
            } else if (cellEnergyJoules < 0.0) {
                world::accumulate(negativeEnergyMagnitudeSum, -cellEnergyJoules);
            }
        }
        const double totalPositiveEnergy = world::combined(positiveEnergySum);
        const double availableVolatileEnergy =
            std::max(0.0, columns.atmosphere.volatileAndAtmosphereInternalEnergyJoules * (1.0 - 1.0e-12)) +
            world::combined(negativeEnergyMagnitudeSum);
        if (totalPositiveEnergy > availableVolatileEnergy && totalPositiveEnergy > 0.0) {
            const double positiveScale = std::clamp(availableVolatileEnergy / totalPositiveEnergy, 0.0, 1.0);
            for (double& cellEnergyJoules : strandedSeaIceMeltEnergyJoules) {
                if (cellEnergyJoules > 0.0) {
                    cellEnergyJoules *= positiveScale;
                }
            }
        }
        const double actualEnergyIntoCrustJoules =
            columnAtmosphere::transferLocalColumnCrustThermalEnergy(columns, strandedSeaIceMeltEnergyJoules, workQueue);
        columns.atmosphere.volatileAndAtmosphereInternalEnergyJoules -= actualEnergyIntoCrustJoules;
    }

    double elevationDatumShiftMeters = 0.0;
    if (applyCoupledWaterLoadIsostasy) {
        const double totalSolidAngle =
            planetColumns::sumDeterministicChunkTotals(std::span<const double>(chunkSolidAngle, chunkCount));
        elevationDatumShiftMeters = totalSolidAngle > 0.0
                                        ? (planetColumns::sumDeterministicChunkTotals(
                                               std::span<const double>(chunkWeightedElevation, chunkCount)) /
                                           totalSolidAngle)
                                        : 0.0;
        planetColumns::dispatchDeterministicChunks(
            cellCount, chunkSize, workQueue, [&](std::size_t, std::size_t beginIndex, std::size_t endIndex) noexcept {
                for (std::size_t columnIndex = beginIndex; columnIndex < endIndex; ++columnIndex) {
                    columns.elevationMeters[columnIndex] =
                        unshiftedLoadedElevations[columnIndex] - elevationDatumShiftMeters;
                }
            });
    }

    workspace.basinCounted.assign(nodeCount, 0U);
    auto& basinCounted = workspace.basinCounted;
    world::CompensatedSum finalMassSum{};
    world::CompensatedSum wetAreaSum{};
    world::CompensatedSum totalAreaSum{};
    double minimumBasinSurface = std::numeric_limits<double>::infinity();
    double maximumBasinSurface = -std::numeric_limits<double>::infinity();
    for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        const double area = std::max(grid.cellAreasSquareMeters[cellIndex], 0.0);
        world::accumulate(totalAreaSum, area);
        const double columnWaterMass = columns.waterMassKilograms[cellIndex];
        if (columnWaterMass > 0.0) {
            ++summary.wetColumnCount;
            world::accumulate(finalMassSum, columnWaterMass);
            world::accumulate(wetAreaSum, area);
            const double depthMeters = area > 0.0 ? (columnWaterMass / (area * waterDensity)) : 0.0;
            summary.maximumWaterDepthMeters = std::max(summary.maximumWaterDepthMeters, depthMeters);
            const std::uint32_t basinNode = activeOwner[mergeTree.cellOwnerNodeIndices[cellIndex]];
            if (basinCounted[basinNode] == 0U) {
                basinCounted[basinNode] = 1U;
                ++summary.activeWetBasinCount;
                const double basinSurface = basinMinimumElevationMeters[basinNode] +
                                            resolvedRelativeLevelMeters[basinNode] - elevationDatumShiftMeters;
                minimumBasinSurface = std::min(minimumBasinSurface, basinSurface);
                maximumBasinSurface = std::max(maximumBasinSurface, basinSurface);
            }
        } else if (columns.elevationMeters[cellIndex] <= 0.0) {
            ++summary.drySubZeroColumnCount;
        }
    }
    const double totalArea = world::combined(totalAreaSum);
    summary.totalSurfaceWaterMassKilograms = world::combined(finalMassSum);
    summary.wetSurfaceAreaFraction =
        totalArea > 0.0 ? std::clamp(world::combined(wetAreaSum) / totalArea, 0.0, 1.0) : 0.0;
    if (summary.activeWetBasinCount > 0U) {
        summary.minimumBasinSurfaceElevationMeters = minimumBasinSurface;
        summary.maximumBasinSurfaceElevationMeters = maximumBasinSurface;
    }
    return summary;
}

} // namespace derivean::simulation::columnHydrosphere::detail
