// Cohesive conservative crustal advection commit stage: applies flux limiters, intensive relaxed-crust advection,
// one-sided edge subduction sink mass/energy/H_L removal, and McKenzie lithospheric stretching (290 lines).
#include "column-tectonics/fn/CrustalAdvectionStages.hpp"

#include "column-fracture/constant/ColumnFractureConstants.hpp"
#include "column-tectonics/constant/ColumnTectonicsConstants.hpp"
#include "column-tectonics/fn/ColumnPhaseEnthalpyBridge.hpp"
#include "column-tectonics/fn/ComputeSlabPullLoad.hpp"
#include "column-tectonics/fn/DifferentiateCrustalColumns.hpp"
#include "column-tectonics/fn/GatherCrustalAdvectionTransfers.hpp"
#include "math/fn/Smoothstep.hpp"
#include "matter/fn/MaterialTotals.hpp"
#include "planet-columns/constant/PlanetColumnConstants.hpp"
#include "planet-columns/fn/CrustalLithologyTransferHelpers.hpp"
#include "planet-columns/fn/DeterministicColumnChunks.hpp"
#include "work-queue/service/WorkQueue.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>

namespace derivean::simulation::columnTectonics::detail {

void commitCrustalAdvectionSubstep(planetColumns::PlanetColumns& columns,
                                   const CrustalAdvectionSubstepFlags& substepFlags,
                                   std::uint8_t globalActiveLithologyMask, double substepDuration,
                                   std::size_t cellChunkSize, CrustalAdvectionWorkspace& workspace,
                                   core::WorkQueue* workQueue, ColumnSurfaceResurfacingOutput* surfaceResurfacingOut) {
    const auto& grid = *columns.grid;
    const std::uint32_t cellCount = columns.columnCount();
    const auto* snapshotsPointer = workspace.cellSnapshots.data();
    const auto* lithologySnapshotsPointer = workspace.cellLithologySnapshots.data();
    const bool hasAnySurfaceIron = substepFlags.hasAnySurfaceIron;
    const bool hasCoarseFine = (globalActiveLithologyMask & lithologyCoarseFineBit) != 0U;
    const bool hasSoil = (globalActiveLithologyMask & lithologySoilBit) != 0U;
    const bool hasVegetation = (globalActiveLithologyMask & lithologyVegetationBit) != 0U;
    const bool hasCarbonate = (globalActiveLithologyMask & lithologyCarbonateBit) != 0U;
    const bool hasBiogenicCarbonate = (globalActiveLithologyMask & lithologyBiogenicCarbonateBit) != 0U;
    const bool hasEvaporite = (globalActiveLithologyMask & lithologyEvaporiteBit) != 0U;
    const bool hasEdifice = (globalActiveLithologyMask & lithologyEdificeBit) != 0U;
    const bool hasGlacial = (globalActiveLithologyMask & lithologyGlacialBit) != 0U;
    const bool hasSedimentOrCarbonate = hasCoarseFine || hasCarbonate;
    const double* cellAreasPointer = grid.cellAreasSquareMeters.data();

    // Fused Cell Pass 4: Evaluate exact canonical first->second advection, one-sided edge subduction, and lower-crustal
    // spreading transfers inline from immutable Pass-2/3 state (strict bit-for-bit antisymmetry & conservation).
    planetColumns::dispatchDeterministicChunks(
        cellCount, cellChunkSize, workQueue,
        [&](std::size_t chunkIndex, std::size_t beginIndex, std::size_t endIndex) noexcept {
            world::CompensatedSum localSubductedVegetationCarbon{};
            for (std::size_t cellIndex = beginIndex; cellIndex < endIndex; ++cellIndex) {
                const std::uint32_t columnIndex = static_cast<std::uint32_t>(cellIndex);
                const auto& selfSnapshot = snapshotsPointer[columnIndex];
                const double cellArea = std::max(cellAreasPointer[columnIndex], 1.0);
                const double inverseArea = 1.0 / cellArea;
                const double oldBasalt = columns.basaltMassKilograms[columnIndex];
                const double oldFelsic = columns.felsicMassKilograms[columnIndex];
                const double oldSurfaceIron = hasAnySurfaceIron ? columns.surfaceIronMassKilograms[columnIndex] : 0.0;
                const double oldCrustMass = oldBasalt + oldFelsic + oldSurfaceIron;
                const double oldAgeMass = oldCrustMass * selfSnapshot.crustAgeSeconds;
                const double oldCoarse = hasCoarseFine ? columns.coarseSiliciclasticMassKilograms[columnIndex] : 0.0;
                const double oldFine = hasCoarseFine ? columns.fineSiliciclasticMassKilograms[columnIndex] : 0.0;
                const double oldCarbonate =
                    hasCarbonate ? columns.crustCarbonateCarbonDioxideMassKilograms[columnIndex] : 0.0;
                const double oldLithificationSediment =
                    (hasSedimentOrCarbonate && (selfSnapshot.activeLithologyMask != 0U))
                        ? ((oldCoarse + oldFine +
                            planetColumns::computeStoichiometricCarbonateMassKilograms(oldCarbonate)) *
                           lithologySnapshotsPointer[columnIndex].sedimentLithificationFraction)
                        : 0.0;

                CellAdvectionTransferTotals totals = gatherCellCrustalAdvectionTransfersInline(
                    grid, columnIndex, workspace, substepFlags, globalActiveLithologyMask);

                const double totalEdgeSubductedMass =
                    totals.edgeSubductedBasaltMassKilograms + totals.edgeSubductedVeneerFelsicMassKilograms;
                const double preSubductionCrustMass =
                    oldCrustMass + totals.basaltDeltaKilograms + totals.felsicDeltaKilograms +
                    (hasAnySurfaceIron ? totals.surfaceIronDeltaKilograms : 0.0) + totalEdgeSubductedMass;
                const double preSubductionCrustEnergy =
                    std::max(0.0, columns.crustInternalEnergyJoules[columnIndex] + totals.crustEnergyDeltaJoules);
                if (totalEdgeSubductedMass > 0.0) {
                    const double effectivePreSubductionMass = std::max(preSubductionCrustMass, totalEdgeSubductedMass);
                    const double preSubductionSpecificEnergy = preSubductionCrustEnergy / effectivePreSubductionMass;
                    const double subductedEnergyJoules = computeConservativeCrustToMantleTransferEnergyJoules(
                        selfSnapshot.crustTemperatureKelvin, preSubductionSpecificEnergy, effectivePreSubductionMass,
                        preSubductionCrustEnergy, totalEdgeSubductedMass);
                    totals.crustEnergyDeltaJoules -= subductedEnergyJoules;
                    totals.mantleEnergyDeltaJoules += subductedEnergyJoules;
                    totals.ageMassDeltaKilogramSeconds -= totalEdgeSubductedMass * selfSnapshot.crustAgeSeconds;
                }
                workspace.cellEdgeSubductedBasaltMassKilograms[columnIndex] = totals.edgeSubductedBasaltMassKilograms;

                const double updatedBasalt = std::max(0.0, oldBasalt + totals.basaltDeltaKilograms);
                const double updatedFelsic = std::max(0.0, oldFelsic + totals.felsicDeltaKilograms);
                const double updatedSurfaceIron =
                    hasAnySurfaceIron ? std::max(0.0, oldSurfaceIron + totals.surfaceIronDeltaKilograms) : 0.0;
                columns.basaltMassKilograms[columnIndex] = updatedBasalt;
                columns.felsicMassKilograms[columnIndex] = updatedFelsic;
                if (hasAnySurfaceIron) {
                    columns.surfaceIronMassKilograms[columnIndex] = updatedSurfaceIron;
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
                    double updatedCoarse = 0.0;
                    double updatedFine = 0.0;
                    double updatedSoil = 0.0;
                    double updatedCarbonate = 0.0;
                    if (hasCoarseFine) {
                        updatedCoarse = std::max(0.0, oldCoarse + totals.coarseSiliciclasticDeltaKilograms);
                        updatedFine = std::max(0.0, oldFine + totals.fineSiliciclasticDeltaKilograms);
                        columns.coarseSiliciclasticMassKilograms[columnIndex] = updatedCoarse;
                        columns.fineSiliciclasticMassKilograms[columnIndex] = updatedFine;
                    }
                    if (hasSoil) {
                        updatedSoil = std::max(0.0, columns.soilRegolithMassKilograms[columnIndex] +
                                                        totals.soilRegolithDeltaKilograms);
                        columns.soilRegolithMassKilograms[columnIndex] = updatedSoil;
                    }
                    if (hasVegetation) {
                        columns.vegetationCarbonMassKilograms[columnIndex] =
                            std::max(0.0, columns.vegetationCarbonMassKilograms[columnIndex] +
                                              totals.vegetationCarbonDeltaKilograms);
                    }
                    if (hasCarbonate) {
                        updatedCarbonate = std::max(0.0, oldCarbonate + totals.crustCarbonateDeltaKilograms);
                        columns.crustCarbonateCarbonDioxideMassKilograms[columnIndex] = updatedCarbonate;
                        if (hasBiogenicCarbonate) {
                            columns.biogenicCarbonateCarbonDioxideMassKilograms[columnIndex] =
                                std::clamp(columns.biogenicCarbonateCarbonDioxideMassKilograms[columnIndex] +
                                               totals.biogenicCarbonateDeltaKilograms,
                                           0.0, updatedCarbonate);
                        }
                    }
                    if (hasEvaporite) {
                        columns.evaporiteThicknessMeters[columnIndex] =
                            std::clamp(columns.evaporiteThicknessMeters[columnIndex] +
                                           totals.evaporiteVolumeDeltaCubicMeters * inverseArea,
                                       0.0, planetColumns::maximumEvaporiteThicknessMeters);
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
                    if (hasSedimentOrCarbonate) {
                        const double newSedimentMass =
                            updatedCoarse + updatedFine +
                            planetColumns::computeStoichiometricCarbonateMassKilograms(updatedCarbonate);
                        columns.sedimentLithificationFraction[columnIndex] =
                            newSedimentMass > 0.0
                                ? std::clamp((oldLithificationSediment + totals.lithificationSedimentDeltaKilograms) /
                                                 newSedimentMass,
                                             0.0, 1.0)
                                : 0.0;
                    } else if (columns.sedimentLithificationFraction[columnIndex] != 0.0) {
                        columns.sedimentLithificationFraction[columnIndex] = 0.0;
                    }
                    if ((hasCoarseFine || hasSoil) &&
                        (updatedCoarse + updatedFine + updatedSoil > updatedBasalt + updatedFelsic)) {
                        planetColumns::clampColumnSiliciclasticSubPartition(columns, columnIndex);
                    }
                } else if (columns.sedimentLithificationFraction[columnIndex] != 0.0) {
                    columns.sedimentLithificationFraction[columnIndex] = 0.0;
                }

                if (totalEdgeSubductedMass > 0.0) {
                    const double subductedSurfaceFraction =
                        std::clamp(totalEdgeSubductedMass / std::max(preSubductionCrustMass, 1.0), 0.0, 1.0);
                    planetColumns::attenuateColumnLithologyOnResurfacing(columns, columnIndex,
                                                                         subductedSurfaceFraction);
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
                        surfaceResurfacingOut->cellStepResurfacingFraction[columnIndex] = static_cast<float>(
                            std::clamp(1.0 - priorSurvival * (1.0 - subductedSurfaceFraction), 0.0, 1.0));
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
                columns.lithosphereThicknessMeters[columnIndex] =
                    std::clamp(updatedLithosphere, minimumLithosphere, planetColumns::isostaticCompensationDepthMeters);

                // Resolution-invariant extensional divergence gate for passive MORB ridge emplacement: smoothstep
                // deadband suppresses geometric Voronoi chord noise under solid-body rotation (exact 0.0) while opening
                // cleanly on active spreading ridges and rifts (excluding subduction-sink area).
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

                const double relaxedInflowFraction = totals.totalRelaxedInflowAreaSquareMeters * inverseArea;
                const double relaxedInflowLimiter = relaxedInflowFraction > 0.90 ? (0.90 / relaxedInflowFraction) : 1.0;
                columns.relaxedCrustalMassPerAreaKilogramsPerSquareMeter[columnIndex] =
                    std::max(0.0, selfSnapshot.relaxedCrustalMassPerAreaKilogramsPerSquareMeter +
                                      relaxedInflowLimiter * totals.relaxedInflowWeightedDifference * inverseArea);

                const double newCrustMass = updatedBasalt + updatedFelsic + updatedSurfaceIron;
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
        });

    const double totalSubductedVegetationCarbon =
        planetColumns::sumDeterministicChunkTotals(workspace.chunkSubductedVegetationCarbon);
    if (totalSubductedVegetationCarbon > 0.0) {
        reconcileTectonicDestroyedVegetationCarbon(columns, totalSubductedVegetationCarbon);
    }
}

} // namespace derivean::simulation::columnTectonics::detail
