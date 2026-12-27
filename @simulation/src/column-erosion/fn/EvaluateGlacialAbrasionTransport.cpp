#include "column-erosion/fn/EvaluateGlacialAbrasionTransport.hpp"

#include "column-erosion/constant/ColumnErosionConstants.hpp"
#include "column-erosion/constant/RockCycleLithologyConstants.hpp"
#include "column-erosion/fn/ColumnErosionRoutingHelpers.hpp"
#include "column-erosion/fn/ColumnErosionThermodynamics.hpp"
#include "column-erosion/fn/EvaluateColumnLithologyErodibility.hpp"
#include "column-impacts/fn/SampleColumnImpactProperties.hpp"
#include "math/fn/Smoothstep.hpp"
#include "matter/fn/MaterialTotals.hpp"
#include "planet-columns/constant/PlanetColumnConstants.hpp"
#include "planet-columns/fn/ColumnLithosphereGeometry.hpp"
#include "planet-columns/fn/DeterministicColumnChunks.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>

namespace derivean::simulation::columnErosion {

GlacialTransportStepResult evaluateGlacialAbrasionTransport(
    planetColumns::PlanetColumns& columns, const planetColumns::CompactColumnGridGeometry& compactGeometry,
    const columnHydrosphere::HydrosphereErosionClimateContext& climateContext, double durationSeconds,
    std::size_t cellChunkSize, ColumnErosionWorkspace& workspace, core::WorkQueue* workQueue) {
    GlacialTransportStepResult result{};
    const std::uint32_t cellCount = columns.columnCount();
    if (!climateContext.valid || !(durationSeconds > 0.0) || cellCount == 0U ||
        climateContext.subBoilingMask.size() != cellCount ||
        climateContext.equilibriumGlacierFraction.size() != cellCount ||
        climateContext.snowfallMassBalanceMetersPerSecond.size() != cellCount) {
        return result;
    }

    // Fast O(N) early-out when no sub-boiling column carries active glacier cover and positive snowfall balance.
    planetColumns::dispatchDeterministicChunks(
        cellCount, cellChunkSize, workQueue,
        [&](std::size_t chunkIndex, std::size_t beginIndex, std::size_t endIndex) noexcept {
            std::uint8_t localActive = 0U;
            for (std::size_t index = beginIndex; index < endIndex; ++index) {
                if (climateContext.subBoilingMask[index] != 0U &&
                    static_cast<double>(climateContext.equilibriumGlacierFraction[index]) > 0.0 &&
                    climateContext.snowfallMassBalanceMetersPerSecond[index] > 0.0) {
                    localActive = 1U;
                    break;
                }
            }
            workspace.chunkActiveFlags[chunkIndex] = localActive;
        });
    bool anyActiveGlacier = false;
    for (const std::uint8_t flag : workspace.chunkActiveFlags) {
        if (flag != 0U) {
            anyActiveGlacier = true;
            break;
        }
    }
    if (!anyActiveGlacier) {
        return result;
    }

    const auto& grid = *columns.grid;
    const double gravity = std::max(columns.parameters.surfaceGravityMetersPerSecondSquared, 0.1);
    const double carbonDioxidePressure =
        columns.parameters.enableAtmosphere ? columns.atmosphere.carbonDioxidePartialPressurePascals : 0.0;
    constexpr double waterDensity = planetColumns::referenceWaterDensityKilogramsPerCubicMeter;
    constexpr double waterLoadFactor = waterDensity / planetColumns::referenceMantleDensityKilogramsPerCubicMeter;
    constexpr double waterToIceVolumeRatio = waterDensity / glacierIceDensityKilogramsPerCubicMeter;

    // 1. Prepare unloaded bedrock routing surface (allowing grounded outlet glaciers below sea level) and ice flux.
    planetColumns::dispatchDeterministicChunks(
        cellCount, cellChunkSize, workQueue, [&](std::size_t, std::size_t beginIndex, std::size_t endIndex) noexcept {
            for (std::size_t index = beginIndex; index < endIndex; ++index) {
                const auto cellIndex = static_cast<std::uint32_t>(index);
                const double cellArea = std::max(grid.cellAreasSquareMeters[cellIndex], 1.0);
                const double waterMass = columns.waterMassKilograms[cellIndex];
                const double waterDepth = waterMass > 0.0 ? (waterMass / (cellArea * waterDensity)) : 0.0;
                const double groundedIceWaterEquivalentDepth =
                    !(waterMass > 0.0)
                        ? (std::max(0.0, columns.surfaceIceMassKilograms[cellIndex]) / (cellArea * waterDensity))
                        : 0.0;
                workspace.unloadedBedrockElevationMeters[cellIndex] =
                    columns.elevationMeters[cellIndex] +
                    waterLoadFactor * (waterDepth + groundedIceWaterEquivalentDepth);
                const double glacierFraction =
                    std::clamp(static_cast<double>(climateContext.equilibriumGlacierFraction[cellIndex]), 0.0, 1.0);
                const double snowBalance = std::max(0.0, climateContext.snowfallMassBalanceMetersPerSecond[cellIndex]);
                const bool subaerialGlacierSource = !(waterMass > 0.0) &&
                                                    climateContext.subBoilingMask[cellIndex] != 0U &&
                                                    glacierFraction > 0.0 && snowBalance > 0.0;
                workspace.glacialIceDischargeCubicMetersPerSecond[cellIndex] =
                    subaerialGlacierSource ? (cellArea * glacierFraction * snowBalance * waterToIceVolumeRatio) : 0.0;
                detail::resetColumnErosionTransferCell(workspace, cellIndex);
            }
        });

    detail::buildSteepestDescentRoutingGraph(grid, compactGeometry, workspace.unloadedBedrockElevationMeters,
                                             cellChunkSize, workspace, workQueue);

    // 2. Top-to-bottom Hallet abrasion/quarrying sweep with marine flotation grounding and moraine deposition.
    world::CompensatedSum transportedMassSum{};
    for (const std::uint32_t cellIndex : workspace.sortedCellIndices) {
        const double incomingBasalt = workspace.incomingSedimentBasaltKilograms[cellIndex];
        const double incomingFelsic = workspace.incomingSedimentFelsicKilograms[cellIndex];
        const double incomingEnergy = workspace.incomingSedimentEnergyJoules[cellIndex];
        const double incomingCoarse = workspace.incomingSedimentCoarseKilograms[cellIndex];
        const double incomingFine = workspace.incomingSedimentFineKilograms[cellIndex];
        const double incomingCarbonate = workspace.incomingSedimentCarbonateKilograms[cellIndex];
        const double iceDischarge = workspace.glacialIceDischargeCubicMetersPerSecond[cellIndex];
        const double glacierFractionSelf =
            std::clamp(static_cast<double>(climateContext.equilibriumGlacierFraction[cellIndex]), 0.0, 1.0);
        const bool hasIncomingLoad =
            incomingBasalt > 0.0 || incomingFelsic > 0.0 || incomingEnergy > 0.0 || incomingCarbonate > 0.0;
        if (!(iceDischarge > 0.0) && !hasIncomingLoad) {
            continue;
        }

        const double cellArea = std::max(grid.cellAreasSquareMeters[cellIndex], 1.0);
        const double waterDepth = columns.waterMassKilograms[cellIndex] > 0.0
                                      ? (columns.waterMassKilograms[cellIndex] / (cellArea * waterDensity))
                                      : 0.0;
        const bool isSubmerged = waterDepth > 0.0;
        const std::uint32_t receiver = workspace.downslopeReceiverCellIndices[cellIndex];
        const double bedrockDrop = receiver != cellIndex
                                       ? std::max(0.0, workspace.unloadedBedrockElevationMeters[cellIndex] -
                                                           workspace.unloadedBedrockElevationMeters[receiver])
                                       : 0.0;
        const double slope = bedrockDrop / std::max(workspace.downslopeCenterDistancesMeters[cellIndex], 1.0);
        const double localSnowBalance = std::max(0.0, climateContext.snowfallMassBalanceMetersPerSecond[cellIndex]);
        const double localIceSource = (!isSubmerged && climateContext.subBoilingMask[cellIndex] != 0U &&
                                       glacierFractionSelf > 0.0 && localSnowBalance > 0.0)
                                          ? (cellArea * glacierFractionSelf * localSnowBalance * waterToIceVolumeRatio)
                                          : 0.0;
        const double incomingIceDischarge = std::max(0.0, iceDischarge - localIceSource);
        const double outletFluxPresence = math::evaluateSmoothStep(
            0.0, cellArea * glacierOutletFluxPresenceScaleMetersPerSecond, incomingIceDischarge);
        const double effectiveCover = std::max(glacierFractionSelf, outletFluxPresence);
        const double plasticThickness =
            std::min(maximumPlasticGlacierThicknessMeters,
                     glacierBasalYieldStressPascals / (glacierIceDensityKilogramsPerCubicMeter * gravity *
                                                       std::max(slope, minimumGlacierSlopeForPlasticThickness)));
        const double flotationGroundingDepth =
            std::min(maximumGlacialFlotationGroundingDepthMeters,
                     glacierFlotationGroundingDepthRatio * plasticThickness * effectiveCover);

        const bool calvesAtMarineMargin = isSubmerged && waterDepth >= flotationGroundingDepth;
        const bool meltsAtWarmTerminus = !isSubmerged && !(glacierFractionSelf > 0.0);
        if (calvesAtMarineMargin || meltsAtWarmTerminus || receiver == cellIndex || !(plasticThickness > 0.0) ||
            !(effectiveCover > 0.0)) {
            if (hasIncomingLoad) {
                detail::addDepositedSedimentLoadToCell(workspace, cellIndex, incomingBasalt, incomingFelsic,
                                                       incomingEnergy, incomingCoarse, incomingFine, incomingCarbonate);
            }
            continue;
        }

        const double glacierFractionDown =
            std::clamp(static_cast<double>(climateContext.equilibriumGlacierFraction[receiver]), 0.0, 1.0);
        const bool receiverIsSubmerged = columns.waterMassKilograms[receiver] > 0.0;
        const double depositionFraction =
            (isSubmerged || receiverIsSubmerged)
                ? 0.0
                : (glacierFractionDown < glacierFractionSelf
                       ? std::clamp(0.5 * (1.0 - glacierFractionDown / std::max(glacierFractionSelf, 1.0e-6)), 0.0, 1.0)
                       : 0.0);
        const double depositedBasalt = incomingBasalt * depositionFraction;
        const double depositedFelsic = incomingFelsic * depositionFraction;
        const double depositedEnergy = incomingEnergy * depositionFraction;
        const double depositedCoarse = incomingCoarse * depositionFraction;
        const double depositedFine = incomingFine * depositionFraction;
        const double depositedCarbonate = incomingCarbonate * depositionFraction;

        detail::ColumnDetachedErosionLoad eroded{};
        const double temperateSlidingGate = math::evaluateSmoothStep(glacierTemperateSlidingLowerTemperatureKelvin,
                                                                     glacierTemperateSlidingUpperTemperatureKelvin,
                                                                     columns.surfaceTemperatureKelvin[cellIndex]);
        const double competence = columnImpacts::computeColumnSolidCrustCompetence(columns, cellIndex);
        if (temperateSlidingGate > 0.0 && competence > 0.0 && iceDischarge > 0.0 && bedrockDrop > 0.0 &&
            climateContext.subBoilingMask[cellIndex] != 0U) {
            const auto dropBounds = detail::computeGlacialDropBoundsMeters(
                columns, cellIndex, receiver, isSubmerged, receiverIsSubmerged, waterDepth, bedrockDrop,
                flotationGroundingDepth, iceDischarge > localIceSource * 1.25);
            const double allowedElevationDrop = dropBounds.allowedElevationDropMeters;
            const double drivingReliefGate = math::evaluateSmoothStep(
                glacierDrivingReliefLowerMeters, glacierDrivingReliefUpperMeters, dropBounds.drivingReliefMeters);
            const double effectiveWidth = std::max(1.0, std::sqrt(cellArea));
            const double slidingSpeed = temperateSlidingGate * drivingReliefGate *
                                        std::min(maximumGlacierBasalSlidingSpeedMetersPerSecond,
                                                 iceDischarge / (effectiveWidth * plasticThickness));
            const auto geometry = detail::evaluateColumnSilicateErosionGeometry(columns, cellIndex, cellArea);
            if (slidingSpeed > 0.0 && geometry.erodibleSilicateMassKilograms > 0.0 &&
                geometry.airyBuoyancyFactor > 0.0 && geometry.silicateExposureFraction > 0.0) {
                const double lithologyFactor = evaluateColumnLithologyErodibilityMultiplier(
                    columns, cellIndex, cellArea, 0.0, carbonDioxidePressure);
                const double basementLithology = evaluateCrystallineBasementErodibilityMultiplier(columns, cellIndex);
                const double brittleQuarryingFactor =
                    1.0 + glacialBrittleDamageQuarryingGain * std::clamp(columns.brittleDamage[cellIndex], 0.0, 1.0);
                const double effectiveKeelMeters = planetColumns::computeColumnLithosphereGeometry(columns, cellIndex)
                                                       .effectiveSubMohoKeelThicknessMeters;
                const double keelResistance =
                    1.0 + glacialCratonicKeelResistanceGain *
                              std::clamp(effectiveKeelMeters / fluvialCratonicKeelResistanceScaleMeters, 0.0, 1.0);
                const double rawUncappedDepth =
                    (effectiveCover * halletGlacialAbrasionCoefficientSecondsPerMeter * lithologyFactor *
                     brittleQuarryingFactor * slidingSpeed * slidingSpeed * competence *
                     geometry.silicateExposureFraction * durationSeconds) /
                    keelResistance;
                const double rawRockDepth = integrateTwoLayerCoverOverBasementDepthMeters(
                    rawUncappedDepth, computeColumnSurficialCoverThicknessMeters(columns, cellIndex, cellArea),
                    lithologyFactor, basementLithology);
                const double rawElevationDrop = rawRockDepth * geometry.airyBuoyancyFactor;
                const double cappedElevationDrop =
                    (allowedElevationDrop > 0.0 && rawElevationDrop > 0.0)
                        ? ((rawElevationDrop * allowedElevationDrop) / (rawElevationDrop + allowedElevationDrop))
                        : 0.0;
                const double detachedMass = geometry.silicateDensityKilogramsPerCubicMeter * cellArea *
                                            (cappedElevationDrop / std::max(geometry.airyBuoyancyFactor, 1.0e-3));
                const double erodedSilicate = std::min(
                    detachedMass, std::min(maximumGlacialDonorCrustFractionPerSubstep * geometry.silicateMassKilograms,
                                           geometry.erodibleSilicateMassKilograms));
                if (erodedSilicate > 0.0) {
                    eroded = detail::detachConservedSilicateAndLithology(
                        columns, cellIndex, cellArea, geometry, erodedSilicate, glacialCoarseSortingEnergyFactor, 0.0,
                        maximumGlacialDonorCrustFractionPerSubstep);
                    workspace.deltaErodedRockDepthMeters[cellIndex] += eroded.actualRockDepthMeters;
                    workspace.deltaGlacialErosionDepthMeters[cellIndex] += eroded.actualRockDepthMeters;
                    world::accumulate(transportedMassSum, eroded.erodedBasaltKilograms + eroded.erodedFelsicKilograms);
                    result.maximumOverdeepeningMeters = std::max(
                        result.maximumOverdeepeningMeters, eroded.actualRockDepthMeters * geometry.airyBuoyancyFactor);
                    ++result.activeColumnCount;
                }
            }
        }

        detail::applyCellErosionAndRouteDownslope(workspace, cellIndex, receiver, incomingBasalt, incomingFelsic,
                                                  incomingEnergy, incomingCoarse, incomingFine, incomingCarbonate,
                                                  depositedBasalt, depositedFelsic, depositedEnergy, depositedCoarse,
                                                  depositedFine, depositedCarbonate, eroded);
        workspace.glacialIceDischargeCubicMetersPerSecond[receiver] += iceDischarge;
    }

    result.transportedCrustMassKilograms = world::combined(transportedMassSum);
    if (result.transportedCrustMassKilograms > 0.0) {
        detail::commitWorkspaceErosionDeltas(columns, cellChunkSize, workspace, workQueue);
    }
    return result;
}

} // namespace derivean::simulation::columnErosion
