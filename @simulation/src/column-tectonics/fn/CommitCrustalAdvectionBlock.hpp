// Cohesive 64-column tile scalar commit for crustal advection (262 lines): commits mass/energy/keel/lithology,
// lithosphere thickness, divergence gate, damage/fabric, relaxed load, crust age, temperatures, and slab pull.
#pragma once

#include "column-fracture/constant/ColumnFractureConstants.hpp"
#include "column-stratigraphy/fn/ColumnStratigraphyAdvection.hpp"
#include "column-stratigraphy/fn/ColumnStratigraphyAdvectionPointers.hpp"
#include "column-tectonics/constant/ColumnTectonicsConstants.hpp"
#include "column-tectonics/fn/ColumnPhaseEnthalpyBridge.hpp"
#include "column-tectonics/fn/ComputeSlabPullLoad.hpp"
#include "column-tectonics/fn/CrustalAdvectionStages.hpp"
#include "column-tectonics/fn/DifferentiateCrustalColumns.hpp"
#include "math/fn/Smoothstep.hpp"
#include "matter/fn/MaterialTotals.hpp"
#include "planet-columns/constant/PlanetColumnConstants.hpp"
#include "planet-columns/fn/ColumnLithosphereGeometry.hpp"
#include "planet-columns/fn/CrustalLithologyTransferHelpers.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <span>

namespace derivean::simulation::columnTectonics::detail {

inline constexpr std::size_t crustalAdvectionCommitTileColumnCount = 64U;

struct CrustalAdvectionCommitTileScratch {
    std::array<std::uint32_t, crustalAdvectionCommitTileColumnCount> columnIndices{};
    std::array<CellAdvectionTransferTotals, crustalAdvectionCommitTileColumnCount> totals{};
    std::array<double, crustalAdvectionCommitTileColumnCount> totalEdgeSubductedMass{};
    std::array<double, crustalAdvectionCommitTileColumnCount> preSubductionCrustMass{};
    std::array<double, crustalAdvectionCommitTileColumnCount> oldAgeMass{};
    std::array<double, crustalAdvectionCommitTileColumnCount> cellAreas{};
    std::array<double, crustalAdvectionCommitTileColumnCount> inverseAreas{};
};

// Completes scalar, lithology, lithosphere, damage/fabric, relaxed-crust, temperature, and slab-pull commits for one
// 64-column L1-resident tile immediately after its stratigraphy derived aggregates have been refreshed in block order.
inline void finalizeCrustalAdvectionCommitTileScalars(
    planetColumns::PlanetColumns& columns, std::span<const std::uint32_t> tileColumnIndices,
    std::uint8_t globalActiveLithologyMask, double substepDuration, const CrustalAdvectionCommitTileScratch& tile,
    CrustalAdvectionWorkspace& workspace,
    const columnStratigraphy::detail::StratigraphicLayerAdvectionWritePointers* destinationLayers,
    std::uint32_t destinationLayerCount, ColumnSurfaceResurfacingOutput* surfaceResurfacingOut,
    world::CompensatedSum& localSubductedVegetationCarbon, bool accumulateDifferentiationInputs,
    bool flushStratigraphyOnThisSubstep = true,
    const CrustalAdvectionLocalTimeStepSchedule* localTimeStepSchedule = nullptr,
    bool activeSubsetOnly = false) noexcept {
    const auto* snapshotsPointer = workspace.cellSnapshots.data();
    const bool hasCoarseInteriorCellsOnSubstep =
        !activeSubsetOnly && localTimeStepSchedule != nullptr && localTimeStepSchedule->useActiveSetLocalTimeStepping;
    const std::uint8_t* activeOrHaloPointer =
        hasCoarseInteriorCellsOnSubstep ? workspace.cellIsActiveOrHaloFlags.data() : nullptr;
    const double coarseDurationSeconds =
        hasCoarseInteriorCellsOnSubstep ? localTimeStepSchedule->coarseDurationSeconds : substepDuration;
    const bool hasSoil = (globalActiveLithologyMask & lithologySoilBit) != 0U;
    const bool hasVegetation = (globalActiveLithologyMask & lithologyVegetationBit) != 0U;
    const bool hasBiogenicCarbonate = (globalActiveLithologyMask & lithologyBiogenicCarbonateBit) != 0U;
    const bool hasEdifice = (globalActiveLithologyMask & lithologyEdificeBit) != 0U;
    const bool hasGlacial = (globalActiveLithologyMask & lithologyGlacialBit) != 0U;

    for (std::size_t offset = 0U; offset < tileColumnIndices.size(); ++offset) {
        const std::uint32_t columnIndex = tileColumnIndices[offset];
        const auto& selfSnapshot = snapshotsPointer[columnIndex];
        const auto& totals = tile.totals[offset];
        const double cellArea = tile.cellAreas[offset];
        const double inverseArea = tile.inverseAreas[offset];
        const double totalEdgeSubductedMass = tile.totalEdgeSubductedMass[offset];
        const double preSubductionCrustMass = tile.preSubductionCrustMass[offset];
        const double oldAgeMass = tile.oldAgeMass[offset];

        columns.mantleMassKilograms[columnIndex] =
            std::max(1.0, columns.mantleMassKilograms[columnIndex] + totals.mantleDeltaKilograms);
        columns.crustInternalEnergyJoules[columnIndex] =
            std::max(0.0, columns.crustInternalEnergyJoules[columnIndex] + totals.crustEnergyDeltaJoules);
        columns.mantleInternalEnergyJoules[columnIndex] =
            std::max(1.0, columns.mantleInternalEnergyJoules[columnIndex] + totals.mantleEnergyDeltaJoules);
        columns.cratonicKeelThicknessMeters[columnIndex] = std::clamp(
            columns.cratonicKeelThicknessMeters[columnIndex] + totals.keelVolumeDeltaCubicMeters * inverseArea, 0.0,
            maximumCratonicKeelThicknessMeters);

        if (globalActiveLithologyMask != 0U) {
            if (hasSoil) {
                columns.soilRegolithMassKilograms[columnIndex] =
                    std::max(0.0, columns.soilRegolithMassKilograms[columnIndex] + totals.soilRegolithDeltaKilograms);
                const double maximumSoilMassKilograms =
                    flushStratigraphyOnThisSubstep
                        ? std::max(0.0, (columns.basaltMassKilograms[columnIndex] +
                                         columns.felsicMassKilograms[columnIndex]) -
                                            (columns.coarseSiliciclasticMassKilograms[columnIndex] +
                                             columns.fineSiliciclasticMassKilograms[columnIndex]))
                        : std::max(0.0,
                                   columns.basaltMassKilograms[columnIndex] + columns.felsicMassKilograms[columnIndex]);
                columns.soilRegolithMassKilograms[columnIndex] =
                    std::min(columns.soilRegolithMassKilograms[columnIndex], maximumSoilMassKilograms);
            }
            if (hasVegetation) {
                columns.vegetationCarbonMassKilograms[columnIndex] = std::max(
                    0.0, columns.vegetationCarbonMassKilograms[columnIndex] + totals.vegetationCarbonDeltaKilograms);
            }
            if (hasBiogenicCarbonate) {
                const double updatedBiogenic =
                    std::max(0.0, columns.biogenicCarbonateCarbonDioxideMassKilograms[columnIndex] +
                                      totals.biogenicCarbonateDeltaKilograms);
                columns.biogenicCarbonateCarbonDioxideMassKilograms[columnIndex] =
                    flushStratigraphyOnThisSubstep
                        ? std::min(updatedBiogenic, columns.crustCarbonateCarbonDioxideMassKilograms[columnIndex])
                        : updatedBiogenic;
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
                flushStratigraphyOnThisSubstep
                    ? std::min(columns.biogenicCarbonateCarbonDioxideMassKilograms[columnIndex] * overlayRetention,
                               columns.crustCarbonateCarbonDioxideMassKilograms[columnIndex])
                    : (columns.biogenicCarbonateCarbonDioxideMassKilograms[columnIndex] * overlayRetention);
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
                    1.0 - static_cast<double>(surfaceResurfacingOut->cellStepResurfacingFraction[columnIndex]), 0.0,
                    1.0);
                surfaceResurfacingOut->cellStepResurfacingFraction[columnIndex] =
                    static_cast<float>(std::clamp(1.0 - priorSurvival * overlayRetention, 0.0, 1.0));
            }
        }

        const double currentLithosphere = selfSnapshot.lithosphereThicknessMeters;
        const double minimumLithosphere = planetColumns::minimumLithosphereThicknessMeters;
        const double lithosphereInflowFraction = totals.totalLithosphereInflowAreaSquareMeters * inverseArea;
        const double lithosphereInflowLimiter =
            lithosphereInflowFraction > 0.90 ? (0.90 / lithosphereInflowFraction) : 1.0;
        double updatedLithosphere = std::sqrt(
            std::max(currentLithosphere * currentLithosphere +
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
        // Preserve an intact advected chemically depleted harzburgite cratonic keel (which already underwent
        // conservative finite-volume divergence/convergence) inside the unified thermal lid so diffusive first-order
        // upwind H_L^2 advection lag never artificially shaves surviving cratonic roots down to zero (Jordan 1978,
        // 1988; Lee, Luffi & Chin 2011).
        const double totalCrustThickness = columns.crustalTotalThicknessMeters[columnIndex];
        const double advectedKeelThickness = columns.cratonicKeelThicknessMeters[columnIndex];
        if (advectedKeelThickness > 0.0) {
            updatedLithosphere = std::min(planetColumns::maximumLithosphereThicknessMeters,
                                          std::max(updatedLithosphere, totalCrustThickness + advectedKeelThickness));
        }
        columns.lithosphereThicknessMeters[columnIndex] = updatedLithosphere;
        planetColumns::enforceColumnLithosphereKeelInvariant(columns.lithosphereThicknessMeters[columnIndex],
                                                             columns.cratonicKeelThicknessMeters[columnIndex],
                                                             totalCrustThickness);

        const double lateralNetAreaDivergence =
            (totals.netOutflowAreaSquareMeters - totals.edgeSubductedAreaSquareMeters) * inverseArea;
        const double positiveDivergenceFraction = std::max(0.0, lateralNetAreaDivergence);
        const double effectiveDivergenceDuration =
            (hasCoarseInteriorCellsOnSubstep && activeOrHaloPointer[columnIndex] == 0U) ? coarseDurationSeconds
                                                                                        : substepDuration;
        const double positiveDivergenceRate = positiveDivergenceFraction / std::max(effectiveDivergenceDuration, 1.0);
        const double localDivergenceReferenceRate = ridgeDivergenceGateVelocityMetersPerSecond / std::sqrt(cellArea);
        const double areaDivergenceGate = math::evaluateSmoothStep(
            0.25 * localDivergenceReferenceRate, 2.0 * localDivergenceReferenceRate, positiveDivergenceRate);
        const double substepDivergenceGate =
            std::clamp(std::max(areaDivergenceGate, totals.maximumIncidentRiftOpeningFactor), 0.0, 1.0);
        if (accumulateDifferentiationInputs) {
            workspace.cellExtensionalDivergenceGate[columnIndex] =
                std::max(workspace.cellExtensionalDivergenceGate[columnIndex], substepDivergenceGate);
            workspace.cellLateralDivergenceFraction[columnIndex] += positiveDivergenceFraction;
        } else {
            workspace.cellExtensionalDivergenceGate[columnIndex] = substepDivergenceGate;
            workspace.cellLateralDivergenceFraction[columnIndex] = positiveDivergenceFraction;
        }

        double updatedDamage =
            std::clamp(selfSnapshot.brittleDamage + totals.damageAdvectionAreaSumSquareMeters * inverseArea,
                       std::max(0.0, totals.minimumNeighborDamage),
                       std::min(columnFracture::maximumDamageValue, totals.maximumNeighborDamage));
        if (netAreaDivergence > 0.0) {
            updatedDamage *= divergenceThinning;
        }
        columns.brittleDamage[columnIndex] = updatedDamage;
        const double updatedFabric =
            std::clamp(selfSnapshot.lithosphereFabric + totals.fabricAdvectionAreaSumSquareMeters * inverseArea,
                       std::max(-1.0, totals.minimumNeighborFabric), std::min(1.0, totals.maximumNeighborFabric));
        columns.lithosphereFabric[columnIndex] = updatedFabric;

        if (flushStratigraphyOnThisSubstep && (updatedDamage > 0.0 || updatedFabric != 0.0)) {
            const std::uint32_t activeCount = std::min(
                static_cast<std::uint32_t>(columns.stratigraphy.activeUnitCount[columnIndex]), destinationLayerCount);
            columnStratigraphy::detail::imprintTectonicDamageAndFabricWithPointers(
                destinationLayers, activeCount, columnIndex, updatedDamage, updatedFabric,
                columns.plateVelocityEastMetersPerSecond[columnIndex],
                columns.plateVelocityNorthMetersPerSecond[columnIndex]);
        }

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
                columns.mantleInternalEnergyJoules[columnIndex] += columns.crustInternalEnergyJoules[columnIndex];
                columns.crustInternalEnergyJoules[columnIndex] = 0.0;
            }
        }
        recomputeColumnCrustAndMantleTemperaturesWithInverseArea(columns, columnIndex, inverseArea);
        columns.slabPullLoadKilogramsPerSquareMeter[columnIndex] =
            computeColumnNegativeBuoyancyKilogramsPerSquareMeter(columns, columnIndex);
    }
}

} // namespace derivean::simulation::columnTectonics::detail
