// Cohesive multi-patch world-space bolide splash wave injector (436 lines): jointly redistributes excavated cavity
// volume, constituent mass, enthalpy, and energy-capped radial momentum across all resident surface-flow tiles.
#pragma once

#include "crustal-impacts/fn/EvaluateFreshCraterShape.hpp"
#include "matter/fn/MaterialTotals.hpp"
#include "surface-bolides/fn/AdvanceLiveSurfaceBolides.hpp"
#include "surface-flow-patch/fn/AbsorbLandedBolideEjecta.hpp"
#include "surface-flow-patch/fn/InterDomainSeamFluxExchange.hpp"
#include "surface-flow-patch/fn/TransferSurfaceFlowCellMassAndEnthalpy.hpp"
#include "surface-flow-patch/schema/LocalSurfaceFlowPatch.hpp"
#include "surface-flow/constant/SurfaceFlowConstants.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <glm/geometric.hpp>
#include <numbers>
#include <span>
#include <vector>

namespace derivean::engine::surfaceFlowPatch {

// Jointly injects a single world-space Ward & Asphaug (2000) radial cavity/rim displacement anchored strictly to
// impactEvent.forecast.impactDirectionUnit across all participating resident surface-flow tiles, carrying exact
// donor volume, mass, and enthalpy atomically across tile boundaries plus bounded shock thermal energy and outward
// radial wave momentum impulse.
[[nodiscard]] inline bool injectBolideSplashWaveAcrossSurfaceFlowPatches(
    std::span<LocalSurfaceFlowPatch*> patches, const surfaceBolides::LiveBolideImpactEventRecord& impactEvent,
    double* netVolumeChangeCubicMetersOut = nullptr, double* netMassChangeKilogramsOut = nullptr,
    double* netEnthalpyChangeJoulesOut = nullptr, double* depositedShockThermalEnergyJoulesOut = nullptr) noexcept {
    if (netVolumeChangeCubicMetersOut != nullptr) {
        *netVolumeChangeCubicMetersOut = 0.0;
    }
    if (netMassChangeKilogramsOut != nullptr) {
        *netMassChangeKilogramsOut = 0.0;
    }
    if (netEnthalpyChangeJoulesOut != nullptr) {
        *netEnthalpyChangeJoulesOut = 0.0;
    }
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

    struct CandidateSplashCell {
        std::size_t patchIndex = 0U;
        std::size_t cellIndex = 0U;
        double radialDistanceMeters = 0.0;
        double dropDepthMeters = 0.0;
        double rimWeight = 0.0;
    };

    std::vector<CandidateSplashCell> candidateCells;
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
    double displacementScale = 1.0;
    if (quadraticPotentialTerm > 0.0) {
        const double quadraticScale = std::sqrt(maximumPotentialEnergyBudgetJoules / quadraticPotentialTerm);
        double totalPotentialScale = 1.0;
        if (linearPotentialTerm + quadraticPotentialTerm > maximumPotentialEnergyBudgetJoules) {
            const double discriminant =
                std::sqrt(std::max(0.0, linearPotentialTerm * linearPotentialTerm +
                                            4.0 * quadraticPotentialTerm * maximumPotentialEnergyBudgetJoules));
            totalPotentialScale = linearPotentialTerm >= 0.0
                                      ? ((2.0 * maximumPotentialEnergyBudgetJoules) /
                                         std::max(linearPotentialTerm + discriminant, 1.0e-30))
                                      : ((-linearPotentialTerm + discriminant) / (2.0 * quadraticPotentialTerm));
        }
        displacementScale = std::clamp(std::min({1.0, quadraticScale, totalPotentialScale}), 0.0, 1.0);
    }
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

    std::vector<bool> patchModified(activePatches.size(), false);
    world::CompensatedSum netVolumeCheck{};
    world::CompensatedSum netMassCheck{};
    world::CompensatedSum netEnthalpyCheck{};
    std::vector<double> desiredShockHeatJoules(candidateCells.size(), 0.0);
    world::CompensatedSum desiredShockHeatSum{};
    const double maximumShockThermalBudgetJoules = 0.25 * effectiveSurfaceKineticEnergyJoules;

    for (std::size_t index = 0U; index < candidateCells.size(); ++index) {
        const auto& entry = candidateCells[index];
        LocalSurfaceFlowPatch& patch = *activePatches[entry.patchIndex];
        auto& cell = patch.state.cells[entry.cellIndex];
        const double area = patch.sharedGraph->cellAreasSquareMeters[entry.cellIndex];
        const double preVolume = cell.mobileDepthMeters * area;
        const double preMass = computeSurfaceFlowCellMassKilograms(patch, entry.cellIndex);
        const double preEnthalpy = computeSurfaceFlowCellEnthalpyJoules(patch, entry.cellIndex);

        if (entry.dropDepthMeters > 0.0) {
            cell.mobileDepthMeters -= entry.dropDepthMeters;
        } else if (entry.rimWeight > 0.0) {
            const double share = (entry.rimWeight * area) / rimWeightedArea;
            depositConservedFluidMassAndEnthalpyIntoCell(patch, entry.cellIndex, excavatedVolumeCubicMeters * share,
                                                         excavatedMassKilograms * share,
                                                         excavatedEnthalpyJoules * share);
        }

        const double postVolume = cell.mobileDepthMeters * area;
        const double postMass = computeSurfaceFlowCellMassKilograms(patch, entry.cellIndex);
        const double postEnthalpy = computeSurfaceFlowCellEnthalpyJoules(patch, entry.cellIndex);
        world::accumulate(netVolumeCheck, postVolume - preVolume);
        world::accumulate(netMassCheck, postMass - preMass);
        world::accumulate(netEnthalpyCheck, postEnthalpy - preEnthalpy);
        patchModified[entry.patchIndex] = true;

        if (maximumShockThermalBudgetJoules > 0.0 && entry.radialDistanceMeters < 1.25 * cavityRadiusMeters &&
            impactEvent.peakShockTemperatureKelvin > cell.temperatureKelvin) {
            const double thermalWeight = 1.0 - simulation::crustalImpacts::evaluateCubicSmoothstep(
                                                   0.35, 1.25, entry.radialDistanceMeters / cavityRadiusMeters);
            const double targetTemperature =
                cell.temperatureKelvin +
                thermalWeight * (impactEvent.peakShockTemperatureKelvin - cell.temperatureKelvin);
            const double targetEnthalpy = postMass * computeCellSpecificInternalEnergyInline(cell, targetTemperature);
            const double requiredHeatJoules = std::max(0.0, targetEnthalpy - postEnthalpy);
            desiredShockHeatJoules[index] = requiredHeatJoules;
            world::accumulate(desiredShockHeatSum, requiredHeatJoules);
        } else if (entry.rimWeight > 0.05 && entry.cellIndex < patch.cellSkinTemperaturesKelvin.size()) {
            const double overturn = std::clamp(entry.rimWeight * 1.15, 0.0, 1.0);
            patch.cellSkinTemperaturesKelvin[entry.cellIndex] =
                std::max(patch.cellSkinTemperaturesKelvin[entry.cellIndex],
                         patch.cellSkinTemperaturesKelvin[entry.cellIndex] +
                             overturn * std::max(0.0, cell.temperatureKelvin -
                                                          patch.cellSkinTemperaturesKelvin[entry.cellIndex]));
        }
    }

    const double totalDesiredShockHeat = world::combined(desiredShockHeatSum);
    world::CompensatedSum depositedShockHeatSum{};
    if (totalDesiredShockHeat > 0.0 && maximumShockThermalBudgetJoules > 0.0) {
        const double shockScale = std::min(1.0, maximumShockThermalBudgetJoules / totalDesiredShockHeat);
        for (std::size_t index = 0U; index < candidateCells.size(); ++index) {
            if (!(desiredShockHeatJoules[index] > 0.0)) {
                continue;
            }
            const auto& entry = candidateCells[index];
            LocalSurfaceFlowPatch& patch = *activePatches[entry.patchIndex];
            const double addedHeat = desiredShockHeatJoules[index] * shockScale;
            const double preEnthalpy = computeSurfaceFlowCellEnthalpyJoules(patch, entry.cellIndex);
            depositConservedFluidMassAndEnthalpyIntoCell(patch, entry.cellIndex, 0.0, 0.0, addedHeat);
            const double postEnthalpy = computeSurfaceFlowCellEnthalpyJoules(patch, entry.cellIndex);
            world::accumulate(depositedShockHeatSum, postEnthalpy - preEnthalpy);
            world::accumulate(netEnthalpyCheck, postEnthalpy - preEnthalpy);
        }
    }

    // Confine vertical momentum injection to the active surface wave penetration depth rather than the full abyssal
    // column, and cap total staggered-grid edge kinetic energy rigorously within remainingKineticEnergyBudgetJoules.
    struct PendingEdgeImpulse {
        std::size_t patchIndex = 0U;
        std::size_t edgeIndex = 0U;
        double rawDeltaDischargeSquareMetersPerSecond = 0.0;
    };

    std::vector<PendingEdgeImpulse> pendingEdgeImpulses;
    world::CompensatedSum kineticLinearSum{};
    world::CompensatedSum kineticQuadraticSum{};
    const double maximumActiveDepthMeters = std::max(2.0 * effectiveCavityDepthMeters, 0.5 * cavityRadiusMeters);

    for (std::size_t patchIndex = 0U; patchIndex < activePatches.size(); ++patchIndex) {
        if (!patchModified[patchIndex]) {
            continue;
        }
        LocalSurfaceFlowPatch& patch = *activePatches[patchIndex];
        if (!patch.sharedGraph) {
            continue;
        }
        const auto& edges = patch.sharedGraph->edges;
        if (patch.state.edgeUnitDischargesSquareMetersPerSecond.size() != edges.size()) {
            continue;
        }
        const double gravity = std::max(patch.surfaceGravityMetersPerSecondSquared, 0.5);
        const double peakRadialVelocity = std::clamp(0.65 * std::sqrt(gravity * effectiveCavityDepthMeters), 0.0, 12.0);
        for (std::size_t edgeIndex = 0U; edgeIndex < edges.size(); ++edgeIndex) {
            const auto& edge = edges[edgeIndex];
            const auto& firstCell = patch.state.cells[edge.firstCellIndex];
            const auto& secondCell = patch.state.cells[edge.secondCellIndex];
            if (!(firstCell.mobileDepthMeters > simulation::surfaceFlow::defaultWettingThresholdMeters) ||
                !(secondCell.mobileDepthMeters > simulation::surfaceFlow::defaultWettingThresholdMeters)) {
                continue;
            }
            const glm::dvec3 firstDirection = patch.cellDirectionsUnit[edge.firstCellIndex];
            const glm::dvec3 secondDirection = patch.cellDirectionsUnit[edge.secondCellIndex];
            const glm::dvec3 edgeChord = secondDirection - firstDirection;
            const double chordLength = glm::length(edgeChord);
            if (!(chordLength > 1.0e-12)) {
                continue;
            }
            const glm::dvec3 midpoint = glm::normalize(0.5 * (firstDirection + secondDirection));
            const double edgeRadius =
                patch.planetRadiusMeters * std::acos(std::clamp(glm::dot(midpoint, impactDirection), -1.0, 1.0));
            if (edgeRadius >= outerRimRadiusMeters || !(edgeRadius > 0.25)) {
                continue;
            }
            const glm::dvec3 radialOutward = midpoint - glm::dot(midpoint, impactDirection) * impactDirection;
            const double radialLength = glm::length(radialOutward);
            if (!(radialLength > 1.0e-12)) {
                continue;
            }
            const double meanDepthMeters = 0.5 * (firstCell.mobileDepthMeters + secondCell.mobileDepthMeters);
            const double effectiveActiveDepthMeters = std::min(meanDepthMeters, maximumActiveDepthMeters);
            const double projection = glm::dot(radialOutward / radialLength, edgeChord / chordLength);
            const double waveProfile =
                std::sin(std::numbers::pi * std::clamp(edgeRadius / outerRimRadiusMeters, 0.0, 1.0));
            const double rawDeltaDischarge = effectiveActiveDepthMeters * peakRadialVelocity * waveProfile * projection;
            if (rawDeltaDischarge == 0.0) {
                continue;
            }
            const double meanDensity = 0.5 * (std::max(firstCell.densityKilogramsPerCubicMeter, 500.0) +
                                              std::max(secondCell.densityKilogramsPerCubicMeter, 500.0));
            const double edgeDualAreaSquareMeters =
                std::max(edge.edgeLengthMeters, 0.0) * std::max(edge.centerDistanceMeters, 0.0);
            const double edgeInertiaWeight =
                (meanDensity * edgeDualAreaSquareMeters) / std::max(meanDepthMeters, 1.0e-6);
            const double currentDischarge = patch.state.edgeUnitDischargesSquareMetersPerSecond[edgeIndex];
            world::accumulate(kineticLinearSum, edgeInertiaWeight * currentDischarge * rawDeltaDischarge);
            world::accumulate(kineticQuadraticSum, 0.5 * edgeInertiaWeight * rawDeltaDischarge * rawDeltaDischarge);
            pendingEdgeImpulses.push_back(PendingEdgeImpulse{
                .patchIndex = patchIndex,
                .edgeIndex = edgeIndex,
                .rawDeltaDischargeSquareMetersPerSecond = rawDeltaDischarge,
            });
        }
    }

    const double linearKineticTerm = world::combined(kineticLinearSum);
    const double quadraticKineticTerm = std::max(0.0, world::combined(kineticQuadraticSum));
    double velocityScale = 0.0;
    if (remainingKineticEnergyBudgetJoules > 0.0 && quadraticKineticTerm > 0.0) {
        const double quadraticScale = std::sqrt(remainingKineticEnergyBudgetJoules / quadraticKineticTerm);
        double totalKineticScale = 1.0;
        if (linearKineticTerm + quadraticKineticTerm > remainingKineticEnergyBudgetJoules) {
            const double discriminant =
                std::sqrt(std::max(0.0, linearKineticTerm * linearKineticTerm +
                                            4.0 * quadraticKineticTerm * remainingKineticEnergyBudgetJoules));
            totalKineticScale =
                linearKineticTerm >= 0.0
                    ? ((2.0 * remainingKineticEnergyBudgetJoules) / std::max(linearKineticTerm + discriminant, 1.0e-30))
                    : ((-linearKineticTerm + discriminant) / (2.0 * quadraticKineticTerm));
        }
        velocityScale = std::clamp(std::min({1.0, quadraticScale, totalKineticScale}), 0.0, 1.0);
    }

    if (velocityScale > 0.0) {
        for (const auto& impulse : pendingEdgeImpulses) {
            activePatches[impulse.patchIndex]->state.edgeUnitDischargesSquareMetersPerSecond[impulse.edgeIndex] +=
                velocityScale * impulse.rawDeltaDischargeSquareMetersPerSecond;
        }
    }
    for (std::size_t patchIndex = 0U; patchIndex < activePatches.size(); ++patchIndex) {
        if (!patchModified[patchIndex]) {
            continue;
        }
        LocalSurfaceFlowPatch& patch = *activePatches[patchIndex];
        patch.hasExternalPhysicalInput = true;
        markCommittedTileStateDigest(patch);
    }

    if (netVolumeChangeCubicMetersOut != nullptr) {
        *netVolumeChangeCubicMetersOut = world::combined(netVolumeCheck);
    }
    if (netMassChangeKilogramsOut != nullptr) {
        *netMassChangeKilogramsOut = world::combined(netMassCheck);
    }
    if (netEnthalpyChangeJoulesOut != nullptr) {
        *netEnthalpyChangeJoulesOut = world::combined(netEnthalpyCheck);
    }
    if (depositedShockThermalEnergyJoulesOut != nullptr) {
        *depositedShockThermalEnergyJoulesOut = world::combined(depositedShockHeatSum);
    }
    return true;
}

[[nodiscard]] inline bool injectBolideSplashWaveIntoSurfaceFlowPatch(
    LocalSurfaceFlowPatch& patch, const surfaceBolides::LiveBolideImpactEventRecord& impactEvent,
    double* netVolumeChangeCubicMetersOut = nullptr) noexcept {
    LocalSurfaceFlowPatch* singlePatch = &patch;
    return injectBolideSplashWaveAcrossSurfaceFlowPatches(std::span{&singlePatch, 1U}, impactEvent,
                                                          netVolumeChangeCubicMetersOut);
}

} // namespace derivean::engine::surfaceFlowPatch
