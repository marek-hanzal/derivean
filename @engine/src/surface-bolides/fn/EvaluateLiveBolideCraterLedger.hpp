#pragma once

#include "crustal-impacts/constant/ImpactScalingConstants.hpp"
#include "deposited-voxel-grid/fn/EvaluateDepositedVoxelGrid.hpp"
#include "surface-bolides/constant/SurfaceBolideConstants.hpp"
#include "surface-bolides/fn/DepositedBolideVoxelGrid.hpp"
#include "surface-bolides/schema/LiveBolideCraterLedger.hpp"
#include "surface-explorer/schema/SurfaceExplorer.hpp"
#include "surface-relief/fn/EvaluateImpactCraterOpticalOverlay.hpp"

#include <algorithm>
#include <cmath>
#include <glm/vec2.hpp>
#include <glm/vec3.hpp>
#include <memory>

namespace derivean::engine::surfaceBolides {

using depositedVoxelGrid::chartBoundsOverlapDepositedPatch;
using depositedVoxelGrid::chartBoundsOverlapSphericalCap;

[[nodiscard]] inline bool hasActiveLiveBolideCraters(const LiveBolideCraterLedger* ledger) noexcept {
    return ledger != nullptr && (!ledger->craters.empty() || !ledger->depositedVoxelPatches.empty());
}

// Retires live Day-Time macro-stream crater overlays once the committed planetary PlanetColumns::impactCraters has
// advanced past their impact timestamp so watched macro impacts are never double-excavated across planetary commits.
// When retireNonMacroLocalEntries is true (geological epoch / Deep-Time jump), also retires sub-meter Day-Time local
// craters and deposited voxel patches so they do not persist immortally across continental drift or ocean migration.
[[nodiscard]] std::shared_ptr<const LiveBolideCraterLedger> reconcileLiveBolideCraterLedgerWithCommittedBombardment(
    const std::shared_ptr<const LiveBolideCraterLedger>& ledger,
    const ExactBolideTimestamp& committedBombardmentTimestamp, bool retireNonMacroLocalEntries = false);

// Maxwell (1977) / Melosh (1989) gravity-regime excavation duration tau_exc = clamp(0.7 * sqrt(D_tc / g), 0.35, 1.40)
// s.
[[nodiscard]] inline double computeMaxwellCraterExcavationDurationSeconds(
    double rimRadiusMeters, double surfaceGravityMetersPerSecondSquared) noexcept {
    const double transientDiameterMeters =
        std::max((2.0 * rimRadiusMeters) / simulation::crustalImpacts::simpleRimToTransientDiameterRatio, 2.0);
    const double safeGravity = std::clamp(surfaceGravityMetersPerSecondSquared, 0.1, 100.0);
    return std::clamp(craterExcavationMaxwellCoefficient * std::sqrt(transientDiameterMeters / safeGravity),
                      craterExcavationMinimumDurationSeconds, craterExcavationMaximumDurationSeconds);
}

[[nodiscard]] inline int evaluateBolideCraterExcavationStep(const PersistentBolideCraterEdit& craterEdit,
                                                            const ExactBolideTimestamp& currentTimestamp) noexcept {
    if (!(craterEdit.excavationDurationSeconds > 1.0e-6)) {
        return craterExcavationQuantizedStepCount;
    }
    const double elapsedSeconds =
        std::max(0.0, bolideTimestampDifferenceSeconds(currentTimestamp, craterEdit.impactTimestamp));
    if (elapsedSeconds >= craterEdit.excavationDurationSeconds) {
        return craterExcavationQuantizedStepCount;
    }
    if (!(elapsedSeconds > 0.0)) {
        return 0;
    }
    const double fraction = elapsedSeconds / craterEdit.excavationDurationSeconds;
    return std::clamp(static_cast<int>(std::ceil(fraction * static_cast<double>(craterExcavationQuantizedStepCount))),
                      1, craterExcavationQuantizedStepCount);
}

// Melosh (1989) parabolic gravity-regime excavation arrest p(u) = 2u - u^2 evaluated on quantized steps 0..6.
[[nodiscard]] inline double evaluateBolideCraterExcavationProgress(
    const PersistentBolideCraterEdit& craterEdit, const ExactBolideTimestamp& currentTimestamp) noexcept {
    const int step = evaluateBolideCraterExcavationStep(craterEdit, currentTimestamp);
    if (step <= 0) {
        return 0.0;
    }
    if (step >= craterExcavationQuantizedStepCount) {
        return 1.0;
    }
    const double normalizedTime = static_cast<double>(step) / static_cast<double>(craterExcavationQuantizedStepCount);
    return std::clamp(2.0 * normalizedTime - normalizedTime * normalizedTime, 0.0, 1.0);
}

// Analytical Stefan-Boltzmann radiative-conductive cooling of the fresh shock-heated crater floor.
[[nodiscard]] inline double evaluateBolideCraterFloorTemperatureKelvin(
    const PersistentBolideCraterEdit& craterEdit, const ExactBolideTimestamp& currentTimestamp) noexcept {
    const double elapsedSeconds =
        std::max(0.0, bolideTimestampDifferenceSeconds(currentTimestamp, craterEdit.impactTimestamp));
    return evaluateRadiativelyCooledTemperatureKelvin(craterEdit.peakShockFloorTemperatureKelvin,
                                                      craterEdit.ambientFloorTemperatureKelvin,
                                                      craterEdit.radiativeCoolingRateCoefficient, elapsedSeconds);
}

[[nodiscard]] inline bool anyLiveBolideCraterVisiblyIncandescent(
    const LiveBolideCraterLedger* ledger, const ExactBolideTimestamp& currentTimestamp) noexcept {
    if (!hasActiveLiveBolideCraters(ledger)) {
        return false;
    }
    for (const auto& craterEdit : ledger->craters) {
        if (evaluateBolideCraterFloorTemperatureKelvin(craterEdit, currentTimestamp) >=
            craterFloorVisibleIncandescenceThresholdKelvin) {
            return true;
        }
    }
    for (const auto& patch : ledger->depositedVoxelPatches) {
        for (const auto& column : patch.columns) {
            if (evaluateDepositedVoxelTemperatureKelvin(column, currentTimestamp) >=
                craterFloorVisibleIncandescenceThresholdKelvin) {
                return true;
            }
        }
    }
    return false;
}

// Conservative O(N_craters + N_patches) 2D overlap test in the explorer's tangent chart coordinates.
[[nodiscard]] bool chartBoundsOverlapLiveBolideCraters(const LiveBolideCraterLedger& ledger,
                                                       const surfaceExplorer::SurfaceExplorer& explorer,
                                                       double radiusMeters, glm::dvec2 minimumChartMeters,
                                                       glm::dvec2 maximumChartMeters,
                                                       bool incandescentOnly = false) noexcept;

// Returns conservative vertical elevation expansion [m] required for culling bounds when live bolide edits overlap.
[[nodiscard]] double computeLiveBolideCraterVerticalExpansionMeters(const LiveBolideCraterLedger& ledger,
                                                                    const surfaceExplorer::SurfaceExplorer& explorer,
                                                                    double radiusMeters, glm::dvec2 minimumChartMeters,
                                                                    glm::dvec2 maximumChartMeters) noexcept;

// Applies permanent Day-Time bolide crater excavation, oblique elliptical geometry, radiatively cooling floor
// temperature, and optionally permanently landed 0.25 m grid-aligned ejecta columns onto any sampled surface point.
[[nodiscard]] bool applyLiveBolideCraterLedgerOverlay(
    const LiveBolideCraterLedger& ledger, glm::dvec3 surfaceDirection, double& elevationMetersInOut,
    float& surfaceTemperatureKelvinInOut, glm::vec3& matteAlbedoRgbInOut, bool includeDepositedVoxels = true,
    surfaceExplorer::ImpactCraterOpticalState* sharedOpticalStateInOut = nullptr) noexcept;

} // namespace derivean::engine::surfaceBolides
