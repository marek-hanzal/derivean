// Cohesive conservative crustal advection commit stage (382 lines): applies flux limiters, stack-preserving layered
// advection, Moho-only Bird (1991) lower-crustal spreading, one-sided edge subduction carbonate/pore-fluid/core-iron
// recycling, intensive relaxed-crust advection, McKenzie stretching, and the H_c + H_keel <= H_L invariant.
#include "column-tectonics/fn/CrustalAdvectionStages.hpp"

#include "chronology/constant/JulianTime.hpp"
#include "column-fracture/constant/ColumnFractureConstants.hpp"
#include "column-stratigraphy/fn/ColumnStratigraphyAccess.hpp"
#include "column-stratigraphy/fn/ColumnStratigraphyAdvection.hpp"
#include "column-stratigraphy/fn/ColumnStratigraphyDeposition.hpp"
#include "column-stratigraphy/fn/ColumnStratigraphyExcavation.hpp"
#include "column-tectonics/constant/ColumnTectonicsConstants.hpp"
#include "column-tectonics/fn/ColumnPhaseEnthalpyBridge.hpp"
#include "column-tectonics/fn/ComputeSlabPullLoad.hpp"
#include "column-tectonics/fn/DifferentiateCrustalColumns.hpp"
#include "column-tectonics/fn/GatherCrustalAdvectionTransfers.hpp"
#include "math/fn/Smoothstep.hpp"
#include "matter/fn/MaterialTotals.hpp"
#include "planet-columns/constant/PlanetColumnConstants.hpp"
#include "planet-columns/fn/ColumnLithosphereGeometry.hpp"
#include "planet-columns/fn/CrustalLithologyTransferHelpers.hpp"
#include "planet-columns/fn/DepositMetallicIronToCore.hpp"
#include "planet-columns/fn/DeterministicColumnChunks.hpp"
#include "planet-columns/fn/SyncPlanetColumnStratigraphy.hpp"
#include "work-queue/service/WorkQueue.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <span>

namespace derivean::simulation::columnTectonics::detail {

void commitCrustalAdvectionSubstep(planetColumns::PlanetColumns& columns,
                                   const CrustalAdvectionSubstepFlags& substepFlags,
                                   std::uint8_t globalActiveLithologyMask, double substepDuration,
                                   std::size_t cellChunkSize, CrustalAdvectionWorkspace& workspace,
                                   ColumnTectonicsStepSummary& summary, core::WorkQueue* workQueue,
                                   ColumnSurfaceResurfacingOutput* surfaceResurfacingOut, double elapsedSeconds) {
    const auto& grid = *columns.grid;
    const std::uint32_t cellCount = columns.columnCount();
    const auto* snapshotsPointer = workspace.cellSnapshots.data();
    const bool hasAnySurfaceIron = substepFlags.hasAnySurfaceIron;
    const bool hasSoil = (globalActiveLithologyMask & lithologySoilBit) != 0U;
    const bool hasVegetation = (globalActiveLithologyMask & lithologyVegetationBit) != 0U;
    const bool hasBiogenicCarbonate = (globalActiveLithologyMask & lithologyBiogenicCarbonateBit) != 0U;
    const bool hasEdifice = (globalActiveLithologyMask & lithologyEdificeBit) != 0U;
    const bool hasGlacial = (globalActiveLithologyMask & lithologyGlacialBit) != 0U;
    const double* cellAreasPointer = grid.cellAreasSquareMeters.data();
    const float currentTimeGigayears =
        static_cast<float>(std::max(0.0, elapsedSeconds / (1.0e9 * chronology::secondsPerJulianYear)));

    // Pre-reserve horizon slots and capture an active-only pre-commit stratigraphy snapshot in parallel before Pass 4.
    columnStratigraphy::reserveAdditionalStratigraphySlots(columns.stratigraphy, 2U);
    columnStratigraphy::prepareActiveStratigraphySnapshotCapacity(columns.stratigraphy,
                                                                  workspace.preCommitStratigraphy);
    planetColumns::dispatchDeterministicChunks(
        cellCount, cellChunkSize, workQueue, [&](std::size_t, std::size_t beginIndex, std::size_t endIndex) noexcept {
            columnStratigraphy::copyActiveStratigraphySnapshotRange(
                columns.stratigraphy, workspace.preCommitStratigraphy, beginIndex, endIndex);
        });

    planetColumns::dispatchDeterministicChunks(
        cellCount, cellChunkSize, workQueue,
        [&](std::size_t chunkIndex, std::size_t beginIndex, std::size_t endIndex) noexcept {
            world::CompensatedSum localSubductedVegetationCarbon{};
            world::CompensatedSum localSubductedCarbonateCarbonDioxide{};
            world::CompensatedSum localSubductedPoreFluid{};
            world::CompensatedSum localSubductedCoreIronMass{};
            world::CompensatedSum localSubductedCoreIronEnergy{};
            for (std::size_t cellIndex = beginIndex; cellIndex < endIndex; ++cellIndex) {
                const std::uint32_t columnIndex = static_cast<std::uint32_t>(cellIndex);
                const auto& selfSnapshot = snapshotsPointer[columnIndex];
                const double cellArea = std::max(cellAreasPointer[columnIndex], 1.0);
                const double inverseArea = 1.0 / cellArea;
                const double oldBasalt = selfSnapshot.basaltMassKilograms;
                const double oldFelsic = selfSnapshot.felsicMassKilograms;
                const double oldSurfaceIron = selfSnapshot.surfaceIronMassKilograms;
                const double oldSilicate = oldBasalt + oldFelsic;
                const double oldCrustMass = oldSilicate + oldSurfaceIron;
                const double oldAgeMass = oldCrustMass * selfSnapshot.crustAgeSeconds;

                CellAdvectionTransferTotals totals = gatherCellCrustalAdvectionTransfersInline(
                    grid, columnIndex, workspace, substepFlags, globalActiveLithologyMask);

                const double totalEdgeSubductedSilicateMass =
                    totals.edgeSubductedBasaltMassKilograms + totals.edgeSubductedVeneerFelsicMassKilograms;
                const double totalEdgeSubductedIronMass =
                    hasAnySurfaceIron ? totals.edgeSubductedSurfaceIronMassKilograms : 0.0;
                const double totalEdgeSubductedMass = totalEdgeSubductedSilicateMass + totalEdgeSubductedIronMass;
                const double preSubductionCrustMass =
                    oldCrustMass + totals.basaltDeltaKilograms + totals.felsicDeltaKilograms +
                    (hasAnySurfaceIron ? totals.surfaceIronDeltaKilograms : 0.0) + totalEdgeSubductedMass;
                const double preSubductionCrustEnergy =
                    std::max(0.0, columns.crustInternalEnergyJoules[columnIndex] + totals.crustEnergyDeltaJoules);
                double remainingCrustMassForSubduction = std::max(preSubductionCrustMass, totalEdgeSubductedMass);
                double remainingCrustEnergyForSubduction = preSubductionCrustEnergy;
                if (totalEdgeSubductedSilicateMass > 0.0) {
                    const double preSubductionSpecificEnergy =
                        remainingCrustEnergyForSubduction / remainingCrustMassForSubduction;
                    const double subductedEnergyJoules = computeConservativeCrustToMantleTransferEnergyJoules(
                        selfSnapshot.crustTemperatureKelvin, preSubductionSpecificEnergy,
                        remainingCrustMassForSubduction, remainingCrustEnergyForSubduction,
                        totalEdgeSubductedSilicateMass);
                    totals.crustEnergyDeltaJoules -= subductedEnergyJoules;
                    totals.mantleEnergyDeltaJoules += subductedEnergyJoules;
                    totals.ageMassDeltaKilogramSeconds -= totalEdgeSubductedSilicateMass * selfSnapshot.crustAgeSeconds;
                    remainingCrustMassForSubduction =
                        std::max(0.0, remainingCrustMassForSubduction - totalEdgeSubductedSilicateMass);
                    remainingCrustEnergyForSubduction =
                        std::max(0.0, remainingCrustEnergyForSubduction - subductedEnergyJoules);
                }
                if (totalEdgeSubductedIronMass > 0.0) {
                    const double subductedIronEnergyJoules =
                        planetColumns::computeConservativeCrustMetallicIronTransferEnergyJoules(
                            selfSnapshot.crustTemperatureKelvin, columns.surfaceLiquidFraction[columnIndex],
                            std::max(remainingCrustMassForSubduction, totalEdgeSubductedIronMass),
                            remainingCrustEnergyForSubduction, totalEdgeSubductedIronMass);
                    totals.crustEnergyDeltaJoules -= subductedIronEnergyJoules;
                    totals.ageMassDeltaKilogramSeconds -= totalEdgeSubductedIronMass * selfSnapshot.crustAgeSeconds;
                    world::accumulate(localSubductedCoreIronMass, totalEdgeSubductedIronMass);
                    world::accumulate(localSubductedCoreIronEnergy, subductedIronEnergyJoules);
                }
                workspace.cellEdgeSubductedBasaltMassKilograms[columnIndex] = totals.edgeSubductedBasaltMassKilograms;

                const bool hasStratigraphyLateralExchange =
                    totals.incomingStratigraphyContributionCount > 0U || totals.outgoingBasaltAdvectKilograms > 0.0 ||
                    totals.outgoingFelsicAdvectKilograms > 0.0 || totals.outgoingIronAdvectKilograms > 0.0 ||
                    totals.outgoingOffscrapedFelsicKilograms > 0.0 || totalEdgeSubductedMass > 0.0;
                if (hasStratigraphyLateralExchange) {
                    const double outBasaltTotal =
                        totals.outgoingBasaltAdvectKilograms + totals.edgeSubductedBasaltMassKilograms;
                    const double outFelsicTotal = totals.outgoingFelsicAdvectKilograms +
                                                  totals.edgeSubductedVeneerFelsicMassKilograms +
                                                  totals.outgoingOffscrapedFelsicKilograms;
                    const double outIronTotal = totals.outgoingIronAdvectKilograms + totalEdgeSubductedIronMass;
                    const double outSilicateForVolatiles =
                        totals.outgoingSilicateAdvectKilograms + totals.outgoingOffscrapedFelsicKilograms;
                    const columnStratigraphy::SelfRetentionAdvectionFractions selfRetention{
                        .retainedBasaltFraction =
                            oldBasalt > 0.0 ? std::clamp((oldBasalt - outBasaltTotal) / oldBasalt, 0.0, 1.0) : 1.0,
                        .retainedFelsicFraction =
                            oldFelsic > 0.0 ? std::clamp((oldFelsic - outFelsicTotal) / oldFelsic, 0.0, 1.0) : 1.0,
                        .retainedIronFraction =
                            oldSurfaceIron > 0.0
                                ? std::clamp((oldSurfaceIron - outIronTotal) / oldSurfaceIron, 0.0, 1.0)
                                : 1.0,
                        .retainedVolatileAndCarbonateFraction =
                            oldSilicate > 0.0
                                ? std::clamp((oldSilicate - outSilicateForVolatiles - totalEdgeSubductedSilicateMass) /
                                                 oldSilicate,
                                             0.0, 1.0)
                                : 1.0,
                        .subductedCarbonateAndFluidFraction =
                            oldSilicate > 0.0 ? std::clamp(totalEdgeSubductedSilicateMass / oldSilicate, 0.0, 1.0)
                                              : 0.0,
                    };
                    const auto advectionResult = columnStratigraphy::applyConservativeStratigraphyAdvectionForColumn(
                        columns.stratigraphy, workspace.preCommitStratigraphy, columnIndex, selfRetention,
                        std::span<const columnStratigraphy::IncomingAdvectedStackContribution>(
                            totals.incomingStratigraphyContributions.data(),
                            totals.incomingStratigraphyContributionCount));
                    if (advectionResult.subductedCarbonateCarbonDioxideMassPerAreaKilogramsPerSquareMeter > 0.0) {
                        world::accumulate(
                            localSubductedCarbonateCarbonDioxide,
                            advectionResult.subductedCarbonateCarbonDioxideMassPerAreaKilogramsPerSquareMeter *
                                cellArea);
                    }
                    if (advectionResult.subductedPoreFluidMassPerAreaKilogramsPerSquareMeter > 0.0) {
                        const double subductedFluidMass =
                            advectionResult.subductedPoreFluidMassPerAreaKilogramsPerSquareMeter * cellArea;
                        if (columns.parameters.enableAtmosphere) {
                            world::accumulate(localSubductedPoreFluid, subductedFluidMass);
                        } else {
                            planetColumns::returnLiberatedPoreFluidToColumn(columns, columnIndex, subductedFluidMass);
                        }
                    }
                }
                if (totals.outgoingSpreadFelsicKilograms > 0.0) {
                    columnStratigraphy::withdrawBasalFelsicFromColumnStratigraphy(
                        columns.stratigraphy, columnIndex, totals.outgoingSpreadFelsicKilograms * inverseArea);
                }
                if (totals.incomingSpreadFelsicKilograms > 0.0) {
                    columnStratigraphy::emplaceBasalCrustIntoColumnStratigraphy(
                        columns.stratigraphy, columnIndex, 0.0, totals.incomingSpreadFelsicKilograms * inverseArea,
                        currentTimeGigayears, 0U);
                }

                if (hasStratigraphyLateralExchange || totals.outgoingSpreadFelsicKilograms > 0.0 ||
                    totals.incomingSpreadFelsicKilograms > 0.0) {
                    planetColumns::refreshColumnDerivedAggregatesFromStratigraphy(columns, columnIndex);
                }

                columns.mantleMassKilograms[columnIndex] =
                    std::max(1.0, columns.mantleMassKilograms[columnIndex] + totals.mantleDeltaKilograms);
                columns.crustInternalEnergyJoules[columnIndex] =
                    std::max(0.0, columns.crustInternalEnergyJoules[columnIndex] + totals.crustEnergyDeltaJoules);
                columns.mantleInternalEnergyJoules[columnIndex] =
                    std::max(1.0, columns.mantleInternalEnergyJoules[columnIndex] + totals.mantleEnergyDeltaJoules);
                columns.cratonicKeelThicknessMeters[columnIndex] = std::clamp(
                    columns.cratonicKeelThicknessMeters[columnIndex] + totals.keelVolumeDeltaCubicMeters * inverseArea,
                    0.0, maximumCratonicKeelThicknessMeters);

                if (globalActiveLithologyMask != 0U) {
                    if (hasSoil) {
                        columns.soilRegolithMassKilograms[columnIndex] = std::max(
                            0.0, columns.soilRegolithMassKilograms[columnIndex] + totals.soilRegolithDeltaKilograms);
                        const double maximumSoilMassKilograms = std::max(
                            0.0, (columns.basaltMassKilograms[columnIndex] + columns.felsicMassKilograms[columnIndex]) -
                                     (columns.coarseSiliciclasticMassKilograms[columnIndex] +
                                      columns.fineSiliciclasticMassKilograms[columnIndex]));
                        columns.soilRegolithMassKilograms[columnIndex] =
                            std::min(columns.soilRegolithMassKilograms[columnIndex], maximumSoilMassKilograms);
                    }
                    if (hasVegetation) {
                        columns.vegetationCarbonMassKilograms[columnIndex] =
                            std::max(0.0, columns.vegetationCarbonMassKilograms[columnIndex] +
                                              totals.vegetationCarbonDeltaKilograms);
                    }
                    if (hasBiogenicCarbonate) {
                        columns.biogenicCarbonateCarbonDioxideMassKilograms[columnIndex] =
                            std::clamp(columns.biogenicCarbonateCarbonDioxideMassKilograms[columnIndex] +
                                           totals.biogenicCarbonateDeltaKilograms,
                                       0.0, columns.crustCarbonateCarbonDioxideMassKilograms[columnIndex]);
                    }
                    if (hasEdifice) {
                        columns.maficVolcanicEdificeThicknessMeters[columnIndex] =
                            std::clamp(columns.maficVolcanicEdificeThicknessMeters[columnIndex] +
                                           totals.maficEdificeVolumeDeltaCubicMeters * inverseArea,
                                       0.0, planetColumns::maximumVolcanicEdificeThicknessMeters);
                        columns.felsicVolcanicEdificeThicknessMeters[columnIndex] =
                            std::clamp(columns.felsicVolcanicEdificeThicknessMeters[columnIndex] +
                                           totals.felsicEdificeVolumeDeltaCubicMeters * inverseArea,
                                       0.0, planetColumns::maximumVolcanicEdificeThicknessMeters);
                    }
                    if (hasGlacial) {
                        columns.glacialErosionDepthMeters[columnIndex] =
                            std::clamp(columns.glacialErosionDepthMeters[columnIndex] +
                                           totals.glacialErosionVolumeDeltaCubicMeters * inverseArea,
                                       0.0, planetColumns::maximumGlacialErosionDepthMeters);
                    }
                }

                if (totalEdgeSubductedMass > 0.0) {
                    const double subductedSurfaceFraction =
                        std::clamp(totalEdgeSubductedMass / std::max(preSubductionCrustMass, 1.0), 0.0, 1.0);
                    const double overlayRetention = 1.0 - subductedSurfaceFraction;
                    columns.soilRegolithMassKilograms[columnIndex] *= overlayRetention;
                    columns.biogenicCarbonateCarbonDioxideMassKilograms[columnIndex] =
                        std::min(columns.biogenicCarbonateCarbonDioxideMassKilograms[columnIndex] * overlayRetention,
                                 columns.crustCarbonateCarbonDioxideMassKilograms[columnIndex]);
                    columns.maficVolcanicEdificeThicknessMeters[columnIndex] *= overlayRetention;
                    columns.felsicVolcanicEdificeThicknessMeters[columnIndex] *= overlayRetention;
                    columns.glacialErosionDepthMeters[columnIndex] *= overlayRetention;
                    const double remainingVegetation = columns.vegetationCarbonMassKilograms[columnIndex];
                    if (remainingVegetation > 0.0) {
                        const double subductedVegetation = remainingVegetation * subductedSurfaceFraction;
                        columns.vegetationCarbonMassKilograms[columnIndex] =
                            std::max(0.0, remainingVegetation - subductedVegetation);
                        world::accumulate(localSubductedVegetationCarbon, subductedVegetation);
                    }
                    if (surfaceResurfacingOut != nullptr &&
                        columnIndex < surfaceResurfacingOut->cellStepResurfacingFraction.size()) {
                        const double priorSurvival = std::clamp(
                            1.0 - static_cast<double>(surfaceResurfacingOut->cellStepResurfacingFraction[columnIndex]),
                            0.0, 1.0);
                        surfaceResurfacingOut->cellStepResurfacingFraction[columnIndex] =
                            static_cast<float>(std::clamp(1.0 - priorSurvival * overlayRetention, 0.0, 1.0));
                    }
                }

                const double currentLithosphere = selfSnapshot.lithosphereThicknessMeters;
                const double minimumLithosphere = planetColumns::minimumLithosphereThicknessMeters;
                const double lithosphereInflowFraction = totals.totalLithosphereInflowAreaSquareMeters * inverseArea;
                const double lithosphereInflowLimiter =
                    lithosphereInflowFraction > 0.90 ? (0.90 / lithosphereInflowFraction) : 1.0;
                double updatedLithosphere = std::sqrt(std::max(
                    currentLithosphere * currentLithosphere +
                        lithosphereInflowLimiter * totals.lithosphereSquaredAreaDeltaCubicMetersSquared * inverseArea,
                    minimumLithosphere * minimumLithosphere));

                const double netAreaDivergence = totals.netOutflowAreaSquareMeters * inverseArea;
                const double divergenceThinning = netAreaDivergence > 0.0 ? std::exp(-netAreaDivergence) : 1.0;
                if (netAreaDivergence > 0.0) {
                    updatedLithosphere *= divergenceThinning;
                } else if (netAreaDivergence < 0.0) {
                    const double convergentThickeningFactor = std::exp(std::min(-0.5 * netAreaDivergence, 0.25));
                    updatedLithosphere *= convergentThickeningFactor;
                }
                columns.lithosphereThicknessMeters[columnIndex] = updatedLithosphere;
                planetColumns::enforceColumnLithosphereKeelInvariant(columns.lithosphereThicknessMeters[columnIndex],
                                                                     columns.cratonicKeelThicknessMeters[columnIndex],
                                                                     columns.crustalTotalThicknessMeters[columnIndex]);

                const double lateralNetAreaDivergence =
                    (totals.netOutflowAreaSquareMeters - totals.edgeSubductedAreaSquareMeters) * inverseArea;
                const double positiveDivergenceFraction = std::max(0.0, lateralNetAreaDivergence);
                const double positiveDivergenceRate = positiveDivergenceFraction / std::max(substepDuration, 1.0);
                const double localDivergenceReferenceRate =
                    ridgeDivergenceGateVelocityMetersPerSecond / std::sqrt(cellArea);
                const double areaDivergenceGate = math::evaluateSmoothStep(
                    0.25 * localDivergenceReferenceRate, 2.0 * localDivergenceReferenceRate, positiveDivergenceRate);
                workspace.cellExtensionalDivergenceGate[columnIndex] =
                    std::clamp(std::max(areaDivergenceGate, totals.maximumIncidentRiftOpeningFactor), 0.0, 1.0);
                workspace.cellLateralDivergenceFraction[columnIndex] = positiveDivergenceFraction;

                double updatedDamage =
                    std::clamp(selfSnapshot.brittleDamage + totals.damageAdvectionAreaSumSquareMeters * inverseArea,
                               std::max(0.0, totals.minimumNeighborDamage),
                               std::min(columnFracture::maximumDamageValue, totals.maximumNeighborDamage));
                if (netAreaDivergence > 0.0) {
                    updatedDamage *= divergenceThinning;
                }
                columns.brittleDamage[columnIndex] = updatedDamage;
                columns.lithosphereFabric[columnIndex] = std::clamp(
                    selfSnapshot.lithosphereFabric + totals.fabricAdvectionAreaSumSquareMeters * inverseArea,
                    std::max(-1.0, totals.minimumNeighborFabric), std::min(1.0, totals.maximumNeighborFabric));

                columnStratigraphy::imprintTectonicDamageAndFabricOnColumnStratigraphy(
                    columns.stratigraphy, columnIndex, updatedDamage, columns.lithosphereFabric[columnIndex],
                    columns.plateVelocityEastMetersPerSecond[columnIndex],
                    columns.plateVelocityNorthMetersPerSecond[columnIndex]);

                const double relaxedInflowFraction = totals.totalRelaxedInflowAreaSquareMeters * inverseArea;
                const double relaxedInflowLimiter = relaxedInflowFraction > 0.90 ? (0.90 / relaxedInflowFraction) : 1.0;
                columns.relaxedCrustalMassPerAreaKilogramsPerSquareMeter[columnIndex] =
                    std::max(0.0, selfSnapshot.relaxedCrustalMassPerAreaKilogramsPerSquareMeter +
                                      relaxedInflowLimiter * totals.relaxedInflowWeightedDifference * inverseArea);

                const double newCrustMass = columns.basaltMassKilograms[columnIndex] +
                                            columns.felsicMassKilograms[columnIndex] +
                                            columns.surfaceIronMassKilograms[columnIndex];
                if (newCrustMass > 0.0) {
                    columns.crustAgeSeconds[columnIndex] =
                        std::max(0.0, (oldAgeMass + totals.ageMassDeltaKilogramSeconds) / newCrustMass);
                } else {
                    columns.crustAgeSeconds[columnIndex] = 0.0;
                    if (columns.crustInternalEnergyJoules[columnIndex] > 0.0) {
                        columns.mantleInternalEnergyJoules[columnIndex] +=
                            columns.crustInternalEnergyJoules[columnIndex];
                        columns.crustInternalEnergyJoules[columnIndex] = 0.0;
                    }
                }
                recomputeColumnCrustAndMantleTemperaturesWithInverseArea(columns, columnIndex, inverseArea);
                columns.slabPullLoadKilogramsPerSquareMeter[columnIndex] =
                    computeColumnNegativeBuoyancyKilogramsPerSquareMeter(columns, columnIndex);
            }
            workspace.chunkSubductedVegetationCarbon[chunkIndex] = world::combined(localSubductedVegetationCarbon);
            workspace.chunkSubductedCarbonateCarbonDioxide[chunkIndex] =
                world::combined(localSubductedCarbonateCarbonDioxide);
            workspace.chunkSubductedPoreFluid[chunkIndex] = world::combined(localSubductedPoreFluid);
            workspace.chunkSubductedCoreIronMass[chunkIndex] = world::combined(localSubductedCoreIronMass);
            workspace.chunkSubductedCoreIronEnergy[chunkIndex] = world::combined(localSubductedCoreIronEnergy);
        });

    const double totalSubductedVegetationCarbon =
        planetColumns::sumDeterministicChunkTotals(workspace.chunkSubductedVegetationCarbon);
    if (totalSubductedVegetationCarbon > 0.0) {
        reconcileTectonicDestroyedVegetationCarbon(columns, totalSubductedVegetationCarbon);
    }
    const double totalSubductedCarbonate =
        planetColumns::sumDeterministicChunkTotals(workspace.chunkSubductedCarbonateCarbonDioxide);
    const double totalSubductedPoreFluid =
        planetColumns::sumDeterministicChunkTotals(workspace.chunkSubductedPoreFluid);
    if (totalSubductedCarbonate > 0.0 || totalSubductedPoreFluid > 0.0) {
        reconcileTectonicRecycledCarbonateAndPoreFluid(columns, totalSubductedCarbonate, totalSubductedPoreFluid);
        summary.locallyRecycledCarbonateCarbonDioxideKilograms += totalSubductedCarbonate;
        summary.locallyRecycledPoreFluidMassKilograms += totalSubductedPoreFluid;
    }
    const double totalSubductedCoreIronMass =
        planetColumns::sumDeterministicChunkTotals(workspace.chunkSubductedCoreIronMass);
    const double totalSubductedCoreIronEnergy =
        planetColumns::sumDeterministicChunkTotals(workspace.chunkSubductedCoreIronEnergy);
    if (totalSubductedCoreIronMass > 0.0 || totalSubductedCoreIronEnergy > 0.0) {
        planetColumns::depositMetallicIronIntoCoreReservoir(columns, totalSubductedCoreIronMass,
                                                            totalSubductedCoreIronEnergy, true);
        summary.segregatedCoreIronMassKilograms += totalSubductedCoreIronMass;
    }
}

} // namespace derivean::simulation::columnTectonics::detail
