#include "column-erosion/fn/EvaluateFluvialStreamPowerTransport.hpp"

#include "column-erosion/constant/ColumnErosionConstants.hpp"
#include "column-erosion/constant/RockCycleLithologyConstants.hpp"
#include "column-erosion/fn/ColumnErosionRoutingHelpers.hpp"
#include "column-erosion/fn/ColumnErosionThermodynamics.hpp"
#include "column-erosion/fn/EvaluateColumnLithologyErodibility.hpp"
#include "column-erosion/fn/EvaluateSurfaceErosionLaws.hpp"
#include "column-erosion/fn/EvolveColumnEvaporites.hpp"
#include "column-erosion/fn/PrepareFluvialDrainageAndErodibility.hpp"
#include "matter/fn/MaterialTotals.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>

namespace derivean::simulation::columnErosion {
namespace {

void depositSedimentAtSinkOrRiverMouth(const planetColumns::PlanetColumns& columns,
                                       const columnHydrosphere::HydrosphereErosionClimateContext& climateContext,
                                       std::uint32_t cellIndex, bool isSubmerged, double incomingBasalt,
                                       double incomingFelsic, double incomingEnergy, double incomingCoarse,
                                       double incomingFine, double incomingSoil, double incomingCarbonate,
                                       ColumnErosionWorkspace& workspace) noexcept {
    if (!isSubmerged) {
        detail::addDepositedSedimentLoadToCell(workspace, cellIndex, incomingBasalt, incomingFelsic, incomingEnergy,
                                               incomingCoarse, incomingFine, incomingCarbonate, incomingSoil);
        return;
    }
    // Eroded terrestrial soil entering a submerged ocean or lake mouth converts cleanly into marine fine mud.
    const double incomingMarineFine = incomingSoil > 0.0 ? (incomingFine + incomingSoil) : incomingFine;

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
        detail::addDepositedSedimentLoadToCell(workspace, cellIndex, incomingBasalt, incomingFelsic, incomingEnergy,
                                               incomingCoarse, incomingMarineFine, incomingCarbonate);
        return;
    }

    const double incomingSilicate = incomingBasalt + incomingFelsic;
    double distributedBasalt = 0.0;
    double distributedFelsic = 0.0;
    double distributedEnergy = 0.0;
    double distributedCoarse = 0.0;
    double distributedFine = 0.0;
    double distributedCarbonate = 0.0;
    for (std::size_t index = 0U; index < eligibleCount; ++index) {
        const std::uint32_t neighborIndex = eligibleNeighbors[index];
        const double normalizedWeight = neighborWeights[index] / totalWeight;
        const double neighborCoarse =
            incomingCoarse * (coastalDeltaCoarseAdjacentShelfSplitFraction * normalizedWeight);
        const double neighborFine =
            incomingMarineFine * (coastalDeltaFineAdjacentShelfSplitFraction * normalizedWeight);
        const double silicateShare = incomingSilicate > 0.0
                                         ? std::clamp((neighborCoarse + neighborFine) / incomingSilicate, 0.0, 1.0)
                                         : (coastalDeltaAdjacentShelfSplitFraction * normalizedWeight);
        const double neighborBasalt = incomingBasalt * silicateShare;
        const double neighborFelsic = incomingFelsic * silicateShare;
        const double neighborEnergy = incomingEnergy * silicateShare;
        const double neighborCarbonate =
            incomingCarbonate * (coastalDeltaAdjacentShelfSplitFraction * normalizedWeight);
        detail::addDepositedSedimentLoadToCell(workspace, neighborIndex, neighborBasalt, neighborFelsic, neighborEnergy,
                                               neighborCoarse, neighborFine, neighborCarbonate);
        distributedBasalt += neighborBasalt;
        distributedFelsic += neighborFelsic;
        distributedEnergy += neighborEnergy;
        distributedCoarse += neighborCoarse;
        distributedFine += neighborFine;
        distributedCarbonate += neighborCarbonate;
    }
    detail::addDepositedSedimentLoadToCell(workspace, cellIndex, incomingBasalt - distributedBasalt,
                                           incomingFelsic - distributedFelsic, incomingEnergy - distributedEnergy,
                                           incomingCoarse - distributedCoarse, incomingMarineFine - distributedFine,
                                           incomingCarbonate - distributedCarbonate);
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
    result.ranFluvialSweep = true;

    const auto& grid = *columns.grid;
    world::CompensatedSum transportedMassSum{};
    for (const std::uint32_t cellIndex : workspace.sortedCellIndices) {
        const double incomingBasalt = workspace.incomingSedimentBasaltKilograms[cellIndex];
        const double incomingFelsic = workspace.incomingSedimentFelsicKilograms[cellIndex];
        const double incomingEnergy = workspace.incomingSedimentEnergyJoules[cellIndex];
        const double incomingCoarse = workspace.incomingSedimentCoarseKilograms[cellIndex];
        const double incomingFine = workspace.incomingSedimentFineKilograms[cellIndex];
        const double incomingSoil = workspace.incomingSedimentSoilKilograms[cellIndex];
        const double incomingCarbonate = workspace.incomingSedimentCarbonateKilograms[cellIndex];
        const bool isSubmerged = columns.waterMassKilograms[cellIndex] > 0.0;
        const std::uint32_t receiver = workspace.downslopeReceiverCellIndices[cellIndex];
        const double cellArea = std::max(grid.cellAreasSquareMeters[cellIndex], 1.0);
        const double discharge = workspace.runoffDischargeCubicMetersPerSecond[cellIndex];

        detail::evolveColumnEvaporiteForFluvialCell(
            columns, cellIndex, isSubmerged, receiver == cellIndex, climateContext.subBoilingMask[cellIndex] != 0U,
            cellArea, discharge, climateContext.grossPrecipitationMetersPerSecond[cellIndex],
            climateContext.potentialEvaporationMetersPerSecond[cellIndex], durationSeconds);

        if (isSubmerged || receiver == cellIndex) {
            if (incomingBasalt > 0.0 || incomingFelsic > 0.0 || incomingEnergy > 0.0 || incomingCarbonate > 0.0) {
                depositSedimentAtSinkOrRiverMouth(columns, climateContext, cellIndex, isSubmerged, incomingBasalt,
                                                  incomingFelsic, incomingEnergy, incomingCoarse, incomingFine,
                                                  incomingSoil, incomingCarbonate, workspace);
            }
            continue;
        }

        const double elevationDrop = std::max(0.0, workspace.effectiveSurfaceElevationMeters[cellIndex] -
                                                       workspace.effectiveSurfaceElevationMeters[receiver]);
        const double centerDistance = workspace.downslopeCenterDistancesMeters[cellIndex];
        const double slope = elevationDrop / centerDistance;
        const double depositionFraction = computeFluvialLocalDepositionFraction(cellArea, discharge, slope);
        const double depositedCoarse =
            incomingCoarse * std::clamp(depositionFraction * (1.0 + 0.5 * (1.0 - depositionFraction)), 0.0, 1.0);
        const double depositedFine =
            incomingFine * std::clamp(depositionFraction * (0.55 + 0.45 * depositionFraction), 0.0, 1.0);
        const double depositedSoil =
            incomingSoil > 0.0
                ? (incomingSoil * std::clamp(depositionFraction * (0.75 + 0.25 * depositionFraction), 0.0, 1.0))
                : 0.0;
        const double depositedSiliciclastic =
            depositedSoil > 0.0 ? (depositedCoarse + depositedFine + depositedSoil) : (depositedCoarse + depositedFine);
        const double incomingSilicate = incomingBasalt + incomingFelsic;
        const double effectiveDepositFraction = incomingSilicate > 0.0
                                                    ? std::clamp(depositedSiliciclastic / incomingSilicate, 0.0, 1.0)
                                                    : depositionFraction;
        const double depositedBasalt = incomingBasalt * effectiveDepositFraction;
        const double depositedFelsic = incomingFelsic * effectiveDepositFraction;
        const double depositedEnergy = incomingEnergy * effectiveDepositFraction;
        const double depositedCarbonate = incomingCarbonate * effectiveDepositFraction;

        detail::ColumnDetachedErosionLoad eroded{};
        const double erodibility = workspace.fluvialEffectiveErodibilityMetersPerSecond[cellIndex];
        if (discharge > 0.0 && elevationDrop > 0.0 && erodibility > 0.0) {
            const auto geometry = detail::evaluateColumnSilicateErosionGeometry(columns, cellIndex, cellArea);
            if (geometry.erodibleSilicateMassKilograms > 0.0 && geometry.airyBuoyancyFactor > 0.0) {
                const double incisedElevation = computeImplicitFluvialElevationIncisionMeters(
                    geometry.airyBuoyancyFactor, erodibility, discharge, elevationDrop, centerDistance, durationSeconds,
                    workspace.fluvialCriticalStreamPowerThresholds[cellIndex]);
                double rawRockDepth = incisedElevation / std::max(geometry.airyBuoyancyFactor, 1.0e-3);
                const double coverThickness = computeColumnSurficialCoverThicknessMeters(columns, cellIndex, cellArea);
                if (coverThickness > 0.0 && rawRockDepth > coverThickness) {
                    const double surfaceLithology = workspace.fluvialSurfaceLithologyMultiplier[cellIndex];
                    const double basementLithology =
                        evaluateCrystallineBasementErodibilityMultiplier(columns, cellIndex);
                    rawRockDepth = integrateTwoLayerCoverOverBasementDepthMeters(rawRockDepth, coverThickness,
                                                                                 surfaceLithology, basementLithology);
                }
                double detachedMass = geometry.silicateDensityKilogramsPerCubicMeter * cellArea * rawRockDepth;
                const double depositedSilicate = depositedBasalt + depositedFelsic;
                if (depositedSilicate > 0.0 && detachedMass > 0.0) {
                    detachedMass *= detachedMass / (detachedMass + depositedSilicate);
                }
                const double erodedSilicate = std::min(
                    detachedMass, std::min(maximumFluvialDonorCrustFractionPerSubstep * geometry.silicateMassKilograms,
                                           geometry.erodibleSilicateMassKilograms));
                if (erodedSilicate > 0.0) {
                    const double sortingEnergy =
                        std::clamp((slope / fluvialReferenceSortingSlopeGradient) *
                                       std::sqrt(discharge / fluvialReferenceDischargeCubicMetersPerSecond),
                                   0.0, 1.0);
                    eroded = detail::detachConservedSilicateAndLithology(
                        columns, cellIndex, cellArea, geometry, erodedSilicate, sortingEnergy,
                        fluvialHopCoarseComminutionFraction, maximumFluvialDonorCrustFractionPerSubstep, true);
                    workspace.deltaErodedRockDepthMeters[cellIndex] += eroded.actualRockDepthMeters;
                    world::accumulate(transportedMassSum, eroded.erodedBasaltKilograms + eroded.erodedFelsicKilograms);
                    result.maximumIncisionDepthMeters = std::max(
                        result.maximumIncisionDepthMeters, eroded.actualRockDepthMeters * geometry.airyBuoyancyFactor);
                    ++result.activeColumnCount;
                }
            }
        }

        detail::applyCellErosionAndRouteDownslope(
            workspace, cellIndex, receiver, incomingBasalt, incomingFelsic, incomingEnergy, incomingCoarse,
            incomingFine, incomingCarbonate, depositedBasalt, depositedFelsic, depositedEnergy, depositedCoarse,
            depositedFine, depositedCarbonate, eroded, incomingSoil, depositedSoil);
        workspace.runoffDischargeCubicMetersPerSecond[receiver] += discharge;
    }

    result.transportedCrustMassKilograms = world::combined(transportedMassSum);
    if (result.transportedCrustMassKilograms > 0.0) {
        detail::commitWorkspaceErosionDeltas(columns, cellChunkSize, workspace, workQueue);
    }
    return result;
}

} // namespace derivean::simulation::columnErosion
