#include "column-erosion/fn/EvaluateFluvialStreamPowerTransport.hpp"

#include "column-erosion/constant/ColumnErosionConstants.hpp"
#include "column-erosion/constant/RockCycleLithologyConstants.hpp"
#include "column-erosion/fn/ColumnErosionRoutingHelpers.hpp"
#include "column-erosion/fn/ColumnErosionThermodynamics.hpp"
#include "column-erosion/fn/EvaluateColumnLithologyErodibility.hpp"
#include "column-erosion/fn/EvaluateFluvialReceiverDeposition.hpp"
#include "column-erosion/fn/EvaluateSurfaceErosionLaws.hpp"
#include "column-erosion/fn/EvolveColumnEvaporites.hpp"
#include "column-erosion/fn/PrepareFluvialDrainageAndErodibility.hpp"
#include "matter/fn/MaterialTotals.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>

namespace derivean::simulation::columnErosion {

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
    // Dissolve submerged and humid-flushed evaporites across all columns in parallel with 64-column L1-tiled refresh
    // before the serial top-down fluvial drainage sweep (exact 1T == NT bitwise parity; humid aridity < 0.80 is
    // strictly disjoint from arid endorheic precipitation where potentialEvaporation > grossPrecipitation).
    detail::dissolveColumnEvaporitesInParallel(columns, climateContext, durationSeconds, cellChunkSize, workQueue);

    columnStratigraphy::reserveAdditionalStratigraphySlots(columns.stratigraphy, 1U);
    std::fill(workspace.evaporitePrecipitationDemandKilograms.begin(),
              workspace.evaporitePrecipitationDemandKilograms.end(), 0.0);
    bool anyEvaporitePrecipitationDemand = false;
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
        if (isSubmerged) {
            const detail::FluvialSedimentPacket sinkPacket{
                .basaltKilograms = incomingBasalt,
                .felsicKilograms = incomingFelsic,
                .energyJoules = incomingEnergy,
                .coarseKilograms = incomingCoarse,
                .fineKilograms = incomingFine,
                .soilKilograms = incomingSoil,
                .carbonateKilograms = incomingCarbonate,
            };
            if (sinkPacket.hasAnyMassOrEnergy()) {
                detail::depositCappedSedimentAtSinkOrRiverMouth(columns, climateContext, cellIndex, true, sinkPacket,
                                                                workspace);
            }
            continue;
        }
        const std::uint32_t receiver = workspace.downslopeReceiverCellIndices[cellIndex];
        const double cellArea = std::max(grid.cellAreasSquareMeters[cellIndex], 1.0);
        const double discharge = workspace.runoffDischargeCubicMetersPerSecond[cellIndex];
        const bool isEndorheicSink = (receiver == cellIndex) || (workspace.cellIsLocalTopographicPit[cellIndex] != 0U);
        if (isEndorheicSink && discharge > 0.0) {
            const double evaporiteDemand = detail::evaluateAridEndorheicEvaporitePrecipitationDemandKilograms(
                columns, cellIndex, climateContext.subBoilingMask[cellIndex] != 0U, cellArea, discharge,
                climateContext.grossPrecipitationMetersPerSecond[cellIndex],
                climateContext.potentialEvaporationMetersPerSecond[cellIndex], durationSeconds);
            if (evaporiteDemand > 0.0) {
                workspace.evaporitePrecipitationDemandKilograms[cellIndex] = evaporiteDemand;
                anyEvaporitePrecipitationDemand = true;
            }
        }

        if (receiver == cellIndex) {
            const detail::FluvialSedimentPacket sinkPacket{
                .basaltKilograms = incomingBasalt,
                .felsicKilograms = incomingFelsic,
                .energyJoules = incomingEnergy,
                .coarseKilograms = incomingCoarse,
                .fineKilograms = incomingFine,
                .soilKilograms = incomingSoil,
                .carbonateKilograms = incomingCarbonate,
            };
            if (sinkPacket.hasAnyMassOrEnergy()) {
                detail::depositCappedSedimentAtSinkOrRiverMouth(columns, climateContext, cellIndex, false, sinkPacket,
                                                                workspace);
            }
            continue;
        }

        // Use Priority-Flood filled routing surface so dry depressions grade smoothly to their spill saddle without
        // uphill incision while normal river valleys retain exact steepest-descent slopes.
        const double elevationDrop = std::max(0.0, workspace.filledRoutingElevationMeters[cellIndex] -
                                                       workspace.filledRoutingElevationMeters[receiver]);
        const double centerDistance = workspace.downslopeCenterDistancesMeters[cellIndex];
        const double slope = elevationDrop / centerDistance;
        const double depositionFraction = computeFluvialLocalDepositionFraction(cellArea, discharge, slope);
        double depositedCoarse =
            incomingCoarse * std::clamp(depositionFraction * (1.0 + 0.5 * (1.0 - depositionFraction)), 0.0, 1.0);
        double depositedFine =
            incomingFine * std::clamp(depositionFraction * (0.55 + 0.45 * depositionFraction), 0.0, 1.0);
        double depositedSoil =
            incomingSoil > 0.0
                ? (incomingSoil * std::clamp(depositionFraction * (0.75 + 0.25 * depositionFraction), 0.0, 1.0))
                : 0.0;
        const double depositedSiliciclastic =
            depositedSoil > 0.0 ? (depositedCoarse + depositedFine + depositedSoil) : (depositedCoarse + depositedFine);
        const double incomingSilicate = incomingBasalt + incomingFelsic;
        const double effectiveDepositFraction = incomingSilicate > 0.0
                                                    ? std::clamp(depositedSiliciclastic / incomingSilicate, 0.0, 1.0)
                                                    : depositionFraction;
        double depositedBasalt = incomingBasalt * effectiveDepositFraction;
        double depositedFelsic = incomingFelsic * effectiveDepositFraction;
        double depositedEnergy = incomingEnergy * effectiveDepositFraction;
        double depositedCarbonate = incomingCarbonate * effectiveDepositFraction;

        // Cap per-substep alluvial/depression deposition so a receiver never rises above its donor's post-incision
        // elevation (or its depression spill rim), routing any remaining suspended load downstream cleanly.
        const bool isInsideFilledDepression =
            workspace.filledRoutingElevationMeters[cellIndex] >
            workspace.effectiveSurfaceElevationMeters[cellIndex] + minimumFluvialRoutingElevationDropMeters;
        double depositionCeilingMeters = workspace.minimumDonorPostIncisionElevationMeters[cellIndex];
        if (isInsideFilledDepression) {
            depositionCeilingMeters =
                std::min(depositionCeilingMeters, workspace.filledRoutingElevationMeters[cellIndex]);
        }
        const double depositionCapScale = detail::computeReceiverElevationCappedDepositionScale(
            columns, workspace, cellIndex, cellArea, depositedBasalt, depositedFelsic, depositionCeilingMeters,
            depositedCoarse, depositedFine, depositedCarbonate);
        if (depositionCapScale < 1.0) {
            depositedBasalt *= depositionCapScale;
            depositedFelsic *= depositionCapScale;
            depositedEnergy *= depositionCapScale;
            depositedCoarse *= depositionCapScale;
            depositedFine *= depositionCapScale;
            depositedSoil *= depositionCapScale;
            depositedCarbonate *= depositionCapScale;
        }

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
        if (discharge > 0.0 || incomingSilicate > 0.0 ||
            (eroded.erodedBasaltKilograms + eroded.erodedFelsicKilograms) > 0.0) {
            const double postIncisionElevationMeters =
                detail::computeColumnCurrentProjectedElevationMeters(columns, workspace, cellIndex, cellArea);
            workspace.minimumDonorPostIncisionElevationMeters[receiver] =
                std::min(workspace.minimumDonorPostIncisionElevationMeters[receiver], postIncisionElevationMeters);
        }
        workspace.runoffDischargeCubicMetersPerSecond[receiver] += discharge;
    }

    if (anyEvaporitePrecipitationDemand) {
        detail::commitLimitedEvaporitePrecipitationPass(columns, workspace.evaporitePrecipitationDemandKilograms,
                                                        cellChunkSize, workQueue);
    }

    result.transportedCrustMassKilograms = world::combined(transportedMassSum);
    if (result.transportedCrustMassKilograms > 0.0) {
        detail::commitWorkspaceErosionDeltas(columns, cellChunkSize, workspace, workQueue);
    }
    return result;
}

} // namespace derivean::simulation::columnErosion
