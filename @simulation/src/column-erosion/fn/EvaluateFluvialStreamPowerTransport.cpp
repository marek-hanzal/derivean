#include "column-erosion/fn/EvaluateFluvialStreamPowerTransport.hpp"

#include "column-erosion/constant/ColumnErosionConstants.hpp"
#include "column-erosion/fn/ColumnErosionThermodynamics.hpp"
#include "column-erosion/fn/EvaluateSurfaceErosionLaws.hpp"
#include "column-erosion/fn/PrepareFluvialDrainageAndErodibility.hpp"
#include "matter/fn/MaterialTotals.hpp"
#include "planet-columns/fn/DeterministicColumnChunks.hpp"

#include <algorithm>
#include <array>
#include <cstddef>
#include <cstdint>

namespace derivean::simulation::columnErosion {
namespace {

void depositSedimentAtSinkOrRiverMouth(const planetColumns::PlanetColumns& columns,
                                       const columnHydrosphere::HydrosphereErosionClimateContext& climateContext,
                                       std::uint32_t cellIndex, bool isSubmerged, double incomingBasalt,
                                       double incomingFelsic, double incomingEnergy,
                                       ColumnErosionWorkspace& workspace) noexcept {
    if (!isSubmerged) {
        workspace.deltaBasaltKilograms[cellIndex] += incomingBasalt;
        workspace.deltaFelsicKilograms[cellIndex] += incomingFelsic;
        workspace.deltaCrustEnergyJoules[cellIndex] += incomingEnergy;
        return;
    }

    const auto& grid = *columns.grid;
    const std::uint32_t cellCount = columns.columnCount();
    const double mouthUnloadedElevation = workspace.unloadedBedrockElevationMeters[cellIndex];
    const std::uint8_t neighborCount = grid.cellPolygonVertexCounts[cellIndex];
    std::array<std::uint32_t, 6U> eligibleNeighbors{};
    std::array<double, 6U> neighborWeights{};
    std::size_t eligibleCount = 0U;
    double totalWeight = 0.0;

    for (std::uint8_t slot = 0U; slot < neighborCount; ++slot) {
        const std::uint32_t neighborIndex = grid.cellNeighborIndices[cellIndex][slot];
        if (neighborIndex >= cellCount || !(columns.waterMassKilograms[neighborIndex] > 0.0) ||
            climateContext.subBoilingMask[neighborIndex] == 0U) {
            continue;
        }
        const double neighborUnloadedElevation = workspace.unloadedBedrockElevationMeters[neighborIndex];
        if (neighborUnloadedElevation > mouthUnloadedElevation + 1.0e-6) {
            continue;
        }
        const double depthAdvantage =
            std::max(0.0, mouthUnloadedElevation - neighborUnloadedElevation) / coastalDeltaShelfDepthWeightScaleMeters;
        const double weight = std::max(grid.cellAreasSquareMeters[neighborIndex], 1.0) * (1.0 + depthAdvantage);
        eligibleNeighbors[eligibleCount] = neighborIndex;
        neighborWeights[eligibleCount] = weight;
        totalWeight += weight;
        ++eligibleCount;
    }

    if (eligibleCount == 0U || !(totalWeight > 0.0)) {
        workspace.deltaBasaltKilograms[cellIndex] += incomingBasalt;
        workspace.deltaFelsicKilograms[cellIndex] += incomingFelsic;
        workspace.deltaCrustEnergyJoules[cellIndex] += incomingEnergy;
        return;
    }

    double distributedBasalt = 0.0;
    double distributedFelsic = 0.0;
    double distributedEnergy = 0.0;
    for (std::size_t index = 0U; index < eligibleCount; ++index) {
        const std::uint32_t neighborIndex = eligibleNeighbors[index];
        const double share = coastalDeltaAdjacentShelfSplitFraction * (neighborWeights[index] / totalWeight);
        const double neighborBasalt = incomingBasalt * share;
        const double neighborFelsic = incomingFelsic * share;
        const double neighborEnergy = incomingEnergy * share;
        workspace.deltaBasaltKilograms[neighborIndex] += neighborBasalt;
        workspace.deltaFelsicKilograms[neighborIndex] += neighborFelsic;
        workspace.deltaCrustEnergyJoules[neighborIndex] += neighborEnergy;
        distributedBasalt += neighborBasalt;
        distributedFelsic += neighborFelsic;
        distributedEnergy += neighborEnergy;
    }
    workspace.deltaBasaltKilograms[cellIndex] += (incomingBasalt - distributedBasalt);
    workspace.deltaFelsicKilograms[cellIndex] += (incomingFelsic - distributedFelsic);
    workspace.deltaCrustEnergyJoules[cellIndex] += (incomingEnergy - distributedEnergy);
}

} // namespace

FluvialTransportStepResult evaluateFluvialStreamPowerTransport(
    planetColumns::PlanetColumns& columns, const planetColumns::CompactColumnGridGeometry& compactGeometry,
    const columnHydrosphere::HydrosphereErosionClimateContext& climateContext, double durationSeconds,
    std::size_t cellChunkSize, ColumnErosionWorkspace& workspace, core::WorkQueue* workQueue) {
    FluvialTransportStepResult result{};
    const std::uint32_t cellCount = columns.columnCount();
    if (!climateContext.valid || !(durationSeconds > 0.0) || cellCount == 0U ||
        climateContext.subBoilingMask.size() != cellCount ||
        climateContext.grossPrecipitationMetersPerSecond.size() != cellCount ||
        climateContext.potentialEvaporationMetersPerSecond.size() != cellCount) {
        return result;
    }

    if (!detail::prepareFluvialDrainageAndErodibility(columns, compactGeometry, climateContext, cellChunkSize,
                                                      workspace, workQueue)) {
        return result;
    }

    // Deterministic top-to-bottom sweep: accumulate discharge, incise bedrock, and route conserved sediment.
    const auto& grid = *columns.grid;
    world::CompensatedSum transportedMassSum{};
    for (const std::uint32_t cellIndex : workspace.sortedCellIndices) {
        const double incomingBasalt = workspace.incomingSedimentBasaltKilograms[cellIndex];
        const double incomingFelsic = workspace.incomingSedimentFelsicKilograms[cellIndex];
        const double incomingEnergy = workspace.incomingSedimentEnergyJoules[cellIndex];
        const bool isSubmerged = columns.waterMassKilograms[cellIndex] > 0.0;
        const std::uint32_t receiver = workspace.downslopeReceiverCellIndices[cellIndex];
        if (isSubmerged || receiver == cellIndex) {
            if (incomingBasalt > 0.0 || incomingFelsic > 0.0 || incomingEnergy > 0.0) {
                depositSedimentAtSinkOrRiverMouth(columns, climateContext, cellIndex, isSubmerged, incomingBasalt,
                                                  incomingFelsic, incomingEnergy, workspace);
            }
            continue;
        }

        const double cellArea = std::max(grid.cellAreasSquareMeters[cellIndex], 1.0);
        const double discharge = workspace.runoffDischargeCubicMetersPerSecond[cellIndex];
        const double elevationDrop = std::max(0.0, workspace.effectiveSurfaceElevationMeters[cellIndex] -
                                                       workspace.effectiveSurfaceElevationMeters[receiver]);
        const double centerDistance = workspace.downslopeCenterDistancesMeters[cellIndex];
        const double slope = elevationDrop / centerDistance;
        const double depositionFraction = computeFluvialLocalDepositionFraction(cellArea, discharge, slope);
        const double depositedBasalt = incomingBasalt * depositionFraction;
        const double depositedFelsic = incomingFelsic * depositionFraction;
        const double depositedEnergy = incomingEnergy * depositionFraction;
        const double passThroughBasalt = incomingBasalt - depositedBasalt;
        const double passThroughFelsic = incomingFelsic - depositedFelsic;
        const double passThroughEnergy = incomingEnergy - depositedEnergy;

        double erodedBasalt = 0.0;
        double erodedFelsic = 0.0;
        double erodedEnergy = 0.0;
        const double erodibility = workspace.fluvialEffectiveErodibilityMetersPerSecond[cellIndex];
        if (discharge > 0.0 && elevationDrop > 0.0 && erodibility > 0.0) {
            const auto geometry = detail::evaluateColumnSilicateErosionGeometry(columns, cellIndex, cellArea);
            if (geometry.erodibleSilicateMassKilograms > 0.0 && geometry.airyBuoyancyFactor > 0.0) {
                const double incisedElevation =
                    computeImplicitFluvialElevationIncisionMeters(geometry.airyBuoyancyFactor, erodibility, discharge,
                                                                  elevationDrop, centerDistance, durationSeconds);
                const double rawRockDepth = incisedElevation / std::max(geometry.airyBuoyancyFactor, 1.0e-3);
                double detachedMass = geometry.silicateDensityKilogramsPerCubicMeter * cellArea * rawRockDepth;
                const double depositedSilicate = depositedBasalt + depositedFelsic;
                if (depositedSilicate > 0.0 && detachedMass > 0.0) {
                    detachedMass *= detachedMass / (detachedMass + depositedSilicate);
                }
                const double maximumDonorMass =
                    std::min(maximumFluvialDonorCrustFractionPerSubstep * geometry.silicateMassKilograms,
                             geometry.erodibleSilicateMassKilograms);
                const double erodedSilicate = std::min(detachedMass, maximumDonorMass);
                if (erodedSilicate > 0.0) {
                    const double erodedFraction = std::clamp(erodedSilicate / geometry.silicateMassKilograms, 0.0, 1.0);
                    erodedBasalt = geometry.basaltMassKilograms * erodedFraction;
                    erodedFelsic = geometry.felsicMassKilograms * erodedFraction;
                    const double actualErodedSilicate = erodedBasalt + erodedFelsic;
                    const double specificEnthalpy =
                        geometry.totalCrustMassKilograms > 0.0
                            ? (columns.crustInternalEnergyJoules[cellIndex] / geometry.totalCrustMassKilograms)
                            : 0.0;
                    erodedEnergy = actualErodedSilicate * specificEnthalpy;
                    const double actualRockDepth =
                        actualErodedSilicate / (geometry.silicateDensityKilogramsPerCubicMeter * cellArea);
                    world::accumulate(transportedMassSum, actualErodedSilicate);
                    result.maximumIncisionDepthMeters =
                        std::max(result.maximumIncisionDepthMeters, actualRockDepth * geometry.airyBuoyancyFactor);
                    ++result.activeColumnCount;
                }
            }
        }

        workspace.deltaBasaltKilograms[cellIndex] += depositedBasalt - erodedBasalt;
        workspace.deltaFelsicKilograms[cellIndex] += depositedFelsic - erodedFelsic;
        workspace.deltaCrustEnergyJoules[cellIndex] += depositedEnergy - erodedEnergy;
        workspace.incomingSedimentBasaltKilograms[receiver] += passThroughBasalt + erodedBasalt;
        workspace.incomingSedimentFelsicKilograms[receiver] += passThroughFelsic + erodedFelsic;
        workspace.incomingSedimentEnergyJoules[receiver] += passThroughEnergy + erodedEnergy;
        workspace.catchmentAreaSquareMeters[receiver] += workspace.catchmentAreaSquareMeters[cellIndex];
        workspace.runoffDischargeCubicMetersPerSecond[receiver] += discharge;
    }

    result.transportedCrustMassKilograms = world::combined(transportedMassSum);
    if (!(result.transportedCrustMassKilograms > 0.0)) {
        return result;
    }

    planetColumns::dispatchDeterministicChunks(
        cellCount, cellChunkSize, workQueue, [&](std::size_t, std::size_t beginIndex, std::size_t endIndex) noexcept {
            for (std::size_t index = beginIndex; index < endIndex; ++index) {
                const auto cellIndex = static_cast<std::uint32_t>(index);
                detail::commitColumnErosionDeltasAndRefreshThermodynamics(
                    columns, cellIndex, workspace.deltaBasaltKilograms[cellIndex],
                    workspace.deltaFelsicKilograms[cellIndex], workspace.deltaCrustEnergyJoules[cellIndex]);
            }
        });
    return result;
}

} // namespace derivean::simulation::columnErosion
