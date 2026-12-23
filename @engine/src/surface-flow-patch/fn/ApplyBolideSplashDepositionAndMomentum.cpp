#include "surface-flow-patch/fn/ApplyBolideSplashDepositionAndMomentum.hpp"

#include "crustal-impacts/fn/EvaluateFreshCraterShape.hpp"
#include "matter/fn/MaterialTotals.hpp"
#include "surface-flow-patch/fn/ApplySurfaceFlowEdgeImpulse.hpp"
#include "surface-flow-patch/fn/InterDomainSeamFluxExchange.hpp"
#include "surface-flow-patch/fn/TransferSurfaceFlowCellMassAndEnthalpy.hpp"
#include "thermodynamics/constant/HydrousMaterialEquationOfState.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <glm/geometric.hpp>
#include <numbers>
#include <vector>

namespace derivean::engine::surfaceFlowPatch {

double computeBoundedQuadraticEnergyScale(double linearEnergyTermJoules, double quadraticEnergyTermJoules,
                                          double maximumEnergyBudgetJoules,
                                          double fallbackScaleWhenZeroQuadratic) noexcept {
    if (!(maximumEnergyBudgetJoules > 0.0)) {
        return 0.0;
    }
    if (!(quadraticEnergyTermJoules > 0.0)) {
        return fallbackScaleWhenZeroQuadratic;
    }
    const double quadraticScale = std::sqrt(maximumEnergyBudgetJoules / quadraticEnergyTermJoules);
    double totalScale = 1.0;
    if (linearEnergyTermJoules + quadraticEnergyTermJoules > maximumEnergyBudgetJoules) {
        const double discriminant =
            std::sqrt(std::max(0.0, linearEnergyTermJoules * linearEnergyTermJoules +
                                        4.0 * quadraticEnergyTermJoules * maximumEnergyBudgetJoules));
        totalScale =
            linearEnergyTermJoules >= 0.0
                ? ((2.0 * maximumEnergyBudgetJoules) / std::max(linearEnergyTermJoules + discriminant, 1.0e-30))
                : ((-linearEnergyTermJoules + discriminant) / (2.0 * quadraticEnergyTermJoules));
    }
    return std::clamp(std::min({1.0, quadraticScale, totalScale}), 0.0, 1.0);
}

void applyBolideSplashDepositionAndMomentum(
    std::span<LocalSurfaceFlowPatch* const> activePatches, std::span<const BolideSplashCandidateCell> candidateCells,
    const surfaceBolides::LiveBolideImpactEventRecord& impactEvent, const glm::dvec3& impactDirectionUnit,
    double cavityRadiusMeters, double outerRimRadiusMeters, double effectiveCavityDepthMeters,
    double excavatedVolumeCubicMeters, double excavatedMassKilograms, double excavatedEnthalpyJoules,
    double rimWeightedAreaSquareMeters, double effectiveSurfaceKineticEnergyJoules,
    double remainingKineticEnergyBudgetJoules, double* netVolumeChangeCubicMetersOut, double* netMassChangeKilogramsOut,
    double* netEnthalpyChangeJoulesOut, double* depositedShockThermalEnergyJoulesOut) noexcept {
    std::vector<std::uint8_t> patchModified(activePatches.size(), 0U);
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
            const double share = (entry.rimWeight * area) / rimWeightedAreaSquareMeters;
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
        patchModified[entry.patchIndex] = 1U;

        if (maximumShockThermalBudgetJoules > 0.0 && entry.radialDistanceMeters < 1.25 * cavityRadiusMeters &&
            impactEvent.peakShockTemperatureKelvin > cell.temperatureKelvin) {
            const double thermalWeight = 1.0 - simulation::crustalImpacts::evaluateCubicSmoothstep(
                                                   0.35, 1.25, entry.radialDistanceMeters / cavityRadiusMeters);
            // Cap liquid ocean shock heating at the credited 1-bar IAPWS-95 boiling point (Wagner & Pruss 2002;
            // waterEquationOfState.volatileCondensationTemperatureKelvin = 373.15 K). Excess shock heat above boiling
            // leaves the liquid pool without modeling vapor mass loss in Slice W1.
            const double maximumFluidTemperatureKelvin =
                patch.fluidKind == surfaceExplorer::SurfaceFlowFluidKind::Water
                    ? std::max(cell.temperatureKelvin,
                               simulation::thermodynamics::waterEquationOfState.volatileCondensationTemperatureKelvin)
                    : impactEvent.peakShockTemperatureKelvin;
            const double targetTemperature =
                std::min(maximumFluidTemperatureKelvin,
                         cell.temperatureKelvin +
                             thermalWeight * (impactEvent.peakShockTemperatureKelvin - cell.temperatureKelvin));
            const double targetEnthalpy = postMass * computeCellSpecificInternalEnergyInline(cell, targetTemperature);
            const double requiredHeatJoules = std::max(0.0, targetEnthalpy - postEnthalpy);
            desiredShockHeatJoules[index] = requiredHeatJoules;
            world::accumulate(desiredShockHeatSum, requiredHeatJoules);
        } else if (patch.fluidKind != surfaceExplorer::SurfaceFlowFluidKind::Water && entry.rimWeight > 0.05 &&
                   entry.cellIndex < patch.cellSkinTemperaturesKelvin.size()) {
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
        if (patchModified[patchIndex] == 0U) {
            continue;
        }
        LocalSurfaceFlowPatch& patch = *activePatches[patchIndex];
        const double gravity = std::max(patch.surfaceGravityMetersPerSecondSquared, 0.5);
        const double peakRadialVelocity = std::clamp(0.65 * std::sqrt(gravity * effectiveCavityDepthMeters), 0.0, 12.0);
        forEachWetSurfaceFlowEdge(patch, [&](std::size_t edgeIndex,
                                             const simulation::surfaceFlow::SurfaceFlowEdge& edge,
                                             const simulation::surfaceFlow::SurfaceFlowCellState& firstCell,
                                             const simulation::surfaceFlow::SurfaceFlowCellState& secondCell,
                                             const glm::dvec3& firstDirection, const glm::dvec3& secondDirection,
                                             const glm::dvec3& edgeUnit, double meanDepthMeters) noexcept {
            const glm::dvec3 midpoint = glm::normalize(0.5 * (firstDirection + secondDirection));
            const double edgeRadius =
                patch.planetRadiusMeters * std::acos(std::clamp(glm::dot(midpoint, impactDirectionUnit), -1.0, 1.0));
            if (edgeRadius >= outerRimRadiusMeters || !(edgeRadius > 0.25)) {
                return;
            }
            const glm::dvec3 radialOutward = midpoint - glm::dot(midpoint, impactDirectionUnit) * impactDirectionUnit;
            const double radialLength = glm::length(radialOutward);
            if (!(radialLength > 1.0e-12)) {
                return;
            }
            const double effectiveActiveDepthMeters = std::min(meanDepthMeters, maximumActiveDepthMeters);
            const double projection = glm::dot(radialOutward / radialLength, edgeUnit);
            const double waveProfile =
                std::sin(std::numbers::pi * std::clamp(edgeRadius / outerRimRadiusMeters, 0.0, 1.0));
            const double rawDeltaDischarge = effectiveActiveDepthMeters * peakRadialVelocity * waveProfile * projection;
            if (rawDeltaDischarge == 0.0) {
                return;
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
        });
    }

    const double velocityScale = computeBoundedQuadraticEnergyScale(world::combined(kineticLinearSum),
                                                                    std::max(0.0, world::combined(kineticQuadraticSum)),
                                                                    remainingKineticEnergyBudgetJoules, 0.0);

    if (velocityScale > 0.0) {
        for (const auto& impulse : pendingEdgeImpulses) {
            activePatches[impulse.patchIndex]->state.edgeUnitDischargesSquareMetersPerSecond[impulse.edgeIndex] +=
                velocityScale * impulse.rawDeltaDischargeSquareMetersPerSecond;
        }
    }
    for (std::size_t patchIndex = 0U; patchIndex < activePatches.size(); ++patchIndex) {
        if (patchModified[patchIndex] == 0U) {
            continue;
        }
        LocalSurfaceFlowPatch& patch = *activePatches[patchIndex];
        patch.hasExternalPhysicalInput = true;
        markCommittedTileStateDigest(patch);
    }

    writeOptionalFluidConservationOutputs(world::combined(netVolumeCheck), world::combined(netMassCheck),
                                          world::combined(netEnthalpyCheck), netVolumeChangeCubicMetersOut,
                                          netMassChangeKilogramsOut, netEnthalpyChangeJoulesOut);
    if (depositedShockThermalEnergyJoulesOut != nullptr) {
        *depositedShockThermalEnergyJoulesOut = world::combined(depositedShockHeatSum);
    }
}

} // namespace derivean::engine::surfaceFlowPatch
