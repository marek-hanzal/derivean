#include "surface-flow-patch/fn/InjectBolideSplashWave.hpp"

#include "matter/fn/MaterialTotals.hpp"
#include "surface-flow-patch/fn/ApplyBolideSplashDepositionAndMomentum.hpp"
#include "surface-flow-patch/fn/TransferSurfaceFlowCellMassAndEnthalpy.hpp"
#include "surface-flow-patch/schema/BolideSplashCandidateCell.hpp"
#include "surface-flow/constant/SurfaceFlowConstants.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <glm/geometric.hpp>
#include <numbers>
#include <vector>

namespace derivean::engine::surfaceFlowPatch {

bool injectBolideSplashWaveAcrossSurfaceFlowPatches(std::span<LocalSurfaceFlowPatch*> patches,
                                                    const surfaceBolides::LiveBolideImpactEventRecord& impactEvent,
                                                    double* netVolumeChangeCubicMetersOut,
                                                    double* netMassChangeKilogramsOut,
                                                    double* netEnthalpyChangeJoulesOut,
                                                    double* depositedShockThermalEnergyJoulesOut) noexcept {
    writeOptionalFluidConservationOutputs(0.0, 0.0, 0.0, netVolumeChangeCubicMetersOut, netMassChangeKilogramsOut,
                                          netEnthalpyChangeJoulesOut);
    if (depositedShockThermalEnergyJoulesOut != nullptr) {
        *depositedShockThermalEnergyJoulesOut = 0.0;
    }
    const std::vector<LocalSurfaceFlowPatch*> activePatches = collectUniqueActiveSurfaceFlowPatches(patches);
    if (activePatches.empty()) {
        return false;
    }

    const glm::dvec3 impactDirection = glm::normalize(glm::dvec3{impactEvent.forecast.impactDirectionUnit.coordinateX,
                                                                 impactEvent.forecast.impactDirectionUnit.coordinateY,
                                                                 impactEvent.forecast.impactDirectionUnit.coordinateZ});
    const double rawRimRadius = std::max(static_cast<double>(impactEvent.forecast.predictedCrater.rimRadiusMeters),
                                         4.5 * std::max(impactEvent.forecast.projectileDiameterMeters, 1.5));
    const double cavityRadiusMeters = std::clamp(0.85 * rawRimRadius, 6.0, 120.0);
    const double outerRimRadiusMeters = 1.90 * cavityRadiusMeters;

    std::vector<BolideSplashCandidateCell> candidateCells;
    double centerFluidDepthMeters = 0.0;
    double closestWetDistanceMeters = 1.0e9;

    for (std::size_t patchIndex = 0U; patchIndex < activePatches.size(); ++patchIndex) {
        LocalSurfaceFlowPatch& patch = *activePatches[patchIndex];
        const double patchSpanMeters = static_cast<double>(patch.gridSideCells) * patch.cellSpacingMeters;
        const double centerSeparationMeters =
            patch.planetRadiusMeters *
            std::acos(std::clamp(glm::dot(patch.centerDirectionUnit, impactDirection), -1.0, 1.0));
        if (centerSeparationMeters > 0.75 * patchSpanMeters + outerRimRadiusMeters) {
            continue;
        }
        const std::size_t cellCount = patch.state.cells.size();
        for (std::size_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
            const auto& cell = patch.state.cells[cellIndex];
            if (!(cell.mobileDepthMeters > simulation::surfaceFlow::defaultWettingThresholdMeters)) {
                continue;
            }
            const double dotProduct =
                std::clamp(glm::dot(patch.cellDirectionsUnit[cellIndex], impactDirection), -1.0, 1.0);
            const double radialDistance = patch.planetRadiusMeters * std::acos(dotProduct);
            if (radialDistance >= outerRimRadiusMeters) {
                continue;
            }
            if (radialDistance < closestWetDistanceMeters) {
                closestWetDistanceMeters = radialDistance;
                centerFluidDepthMeters = cell.mobileDepthMeters;
            }
            candidateCells.push_back({patchIndex, cellIndex, radialDistance, 0.0, 0.0});
        }
    }
    if (!(centerFluidDepthMeters > simulation::surfaceFlow::defaultWettingThresholdMeters) ||
        closestWetDistanceMeters > outerRimRadiusMeters || candidateCells.empty()) {
        return false;
    }

    const double effectiveSurfaceKineticEnergyJoules =
        impactEvent.forecast.airburstOccurred
            ? 0.0
            : (impactEvent.forecast.atmosphericEntryEvaluated
                   ? std::max(impactEvent.forecast.surfaceDeliveredKineticEnergyJoules, 0.0)
                   : (impactEvent.forecast.surfaceDeliveredKineticEnergyJoules > 0.0
                          ? impactEvent.forecast.surfaceDeliveredKineticEnergyJoules
                          : std::max(impactEvent.forecast.kineticEnergyJoules, 0.0)));
    constexpr double maximumSplashMechanicalEnergyFraction = 0.25;
    const double maximumSplashWaveMechanicalEnergyJoules =
        maximumSplashMechanicalEnergyFraction * effectiveSurfaceKineticEnergyJoules;
    if (!std::isfinite(maximumSplashWaveMechanicalEnergyJoules) || !(maximumSplashWaveMechanicalEnergyJoules > 0.0)) {
        return false;
    }

    const double maximumCavityDepthMeters =
        std::clamp(std::min(0.32 * cavityRadiusMeters, 0.65 * centerFluidDepthMeters), 0.25, 10.0);

    world::CompensatedSum excavatedVolumeSum{};
    world::CompensatedSum excavatedMassSum{};
    world::CompensatedSum excavatedEnthalpySum{};
    world::CompensatedSum rimWeightAreaSum{};
    for (auto& entry : candidateCells) {
        LocalSurfaceFlowPatch& patch = *activePatches[entry.patchIndex];
        const auto& cell = patch.state.cells[entry.cellIndex];
        const double cellArea = patch.sharedGraph->cellAreasSquareMeters[entry.cellIndex];
        if (entry.radialDistanceMeters < cavityRadiusMeters) {
            const double normalized = entry.radialDistanceMeters / cavityRadiusMeters;
            const double desiredDepression = maximumCavityDepthMeters * (1.0 - normalized * normalized);
            const double maximumSafeDrop =
                std::max(0.0, cell.mobileDepthMeters - std::max(0.15 * cell.mobileDepthMeters, 0.05));
            const double actualDrop = std::min(desiredDepression, maximumSafeDrop);
            if (actualDrop > 0.0) {
                const double removedVolume = actualDrop * cellArea;
                const double density = std::max(cell.densityKilogramsPerCubicMeter, 500.0);
                const double removedMass = removedVolume * density;
                const double removedEnthalpy =
                    removedMass * computeCellSpecificInternalEnergyInline(cell, cell.temperatureKelvin);
                entry.dropDepthMeters = actualDrop;
                world::accumulate(excavatedVolumeSum, removedVolume);
                world::accumulate(excavatedMassSum, removedMass);
                world::accumulate(excavatedEnthalpySum, removedEnthalpy);
            }
        } else {
            const double ringFraction = (entry.radialDistanceMeters - cavityRadiusMeters) /
                                        std::max(outerRimRadiusMeters - cavityRadiusMeters, 1.0e-3);
            const double sineValue = std::sin(std::numbers::pi * std::clamp(ringFraction, 0.0, 1.0));
            const double weight = sineValue * sineValue;
            entry.rimWeight = weight;
            world::accumulate(rimWeightAreaSum, weight * cellArea);
        }
    }

    double excavatedVolumeCubicMeters = world::combined(excavatedVolumeSum);
    double excavatedMassKilograms = world::combined(excavatedMassSum);
    double excavatedEnthalpyJoules = world::combined(excavatedEnthalpySum);
    const double rimWeightedArea = world::combined(rimWeightAreaSum);
    if (!(excavatedVolumeCubicMeters > 0.0) || !(excavatedMassKilograms > 0.0) || !(rimWeightedArea > 0.0)) {
        return false;
    }

    // Rigorously bound hydrostatic potential energy increase of the excavated cavity + raised rim to at most half
    // of the splash mechanical budget (<= 12.5% of impactor surface KE) so volume, mass, enthalpy, and energy all stay
    // conserved and strictly bounded by impactor kinetic energy.
    const double excavatedMeanDensity = excavatedMassKilograms / excavatedVolumeCubicMeters;
    world::CompensatedSum potentialLinearSum{};
    world::CompensatedSum potentialQuadraticSum{};
    for (const auto& entry : candidateCells) {
        LocalSurfaceFlowPatch& patch = *activePatches[entry.patchIndex];
        const auto& cell = patch.state.cells[entry.cellIndex];
        const double area = patch.sharedGraph->cellAreasSquareMeters[entry.cellIndex];
        const double gravity = std::max(cell.gravityMetersPerSecondSquared, 0.5);
        const double preSurfaceElevation = cell.bedElevationMeters + cell.mobileDepthMeters;
        double deltaHeightMeters = 0.0;
        double layerDensity = std::max(cell.densityKilogramsPerCubicMeter, 500.0);
        if (entry.dropDepthMeters > 0.0) {
            deltaHeightMeters = -entry.dropDepthMeters;
        } else if (entry.rimWeight > 0.0) {
            deltaHeightMeters = excavatedVolumeCubicMeters * (entry.rimWeight / rimWeightedArea);
            layerDensity = excavatedMeanDensity;
        }
        if (deltaHeightMeters != 0.0) {
            const double weightFactor = layerDensity * gravity * area;
            world::accumulate(potentialLinearSum, weightFactor * preSurfaceElevation * deltaHeightMeters);
            world::accumulate(potentialQuadraticSum, 0.5 * weightFactor * deltaHeightMeters * deltaHeightMeters);
        }
    }
    const double linearPotentialTerm = world::combined(potentialLinearSum);
    const double quadraticPotentialTerm = std::max(0.0, world::combined(potentialQuadraticSum));
    const double maximumPotentialEnergyBudgetJoules = 0.5 * maximumSplashWaveMechanicalEnergyJoules;
    const double displacementScale = computeBoundedQuadraticEnergyScale(linearPotentialTerm, quadraticPotentialTerm,
                                                                        maximumPotentialEnergyBudgetJoules, 1.0);
    if (!(displacementScale > 0.0)) {
        return false;
    }
    if (displacementScale < 1.0) {
        for (auto& entry : candidateCells) {
            entry.dropDepthMeters *= displacementScale;
        }
        excavatedVolumeCubicMeters *= displacementScale;
        excavatedMassKilograms *= displacementScale;
        excavatedEnthalpyJoules *= displacementScale;
    }
    const double effectiveCavityDepthMeters = maximumCavityDepthMeters * displacementScale;
    const double appliedPotentialEnergyJoules = std::max(
        {0.0, displacementScale * linearPotentialTerm + displacementScale * displacementScale * quadraticPotentialTerm,
         displacementScale * displacementScale * quadraticPotentialTerm});
    const double remainingKineticEnergyBudgetJoules =
        std::max(0.0, maximumSplashWaveMechanicalEnergyJoules - appliedPotentialEnergyJoules);

    applyBolideSplashDepositionAndMomentum(
        activePatches, candidateCells, impactEvent, impactDirection, cavityRadiusMeters, outerRimRadiusMeters,
        effectiveCavityDepthMeters, excavatedVolumeCubicMeters, excavatedMassKilograms, excavatedEnthalpyJoules,
        rimWeightedArea, effectiveSurfaceKineticEnergyJoules, remainingKineticEnergyBudgetJoules,
        netVolumeChangeCubicMetersOut, netMassChangeKilogramsOut, netEnthalpyChangeJoulesOut,
        depositedShockThermalEnergyJoulesOut);
    return true;
}

bool injectBolideSplashWaveIntoSurfaceFlowPatch(LocalSurfaceFlowPatch& patch,
                                                const surfaceBolides::LiveBolideImpactEventRecord& impactEvent,
                                                double* netVolumeChangeCubicMetersOut) noexcept {
    LocalSurfaceFlowPatch* singlePatch = &patch;
    return injectBolideSplashWaveAcrossSurfaceFlowPatches(std::span{&singlePatch, 1U}, impactEvent,
                                                          netVolumeChangeCubicMetersOut);
}

} // namespace derivean::engine::surfaceFlowPatch
