// Cohesive live bolide crater & deposited 0.25 m voxel ledger evaluator (~440 lines): evaluates Maxwell (1977)
// quantized crater excavation ramps, Stefan-Boltzmann radiative cooling, O(1)-early-out chart overlap and vertical
// culling bounds, oblique crater excavation, and permanently landed 0.25 m grid-aligned ejecta column overlays.
#pragma once

#include "crustal-impacts/fn/AccumulateImpactCraterSample.hpp"
#include "crustal-impacts/fn/EvaluateFreshCraterShape.hpp"
#include "surface-bolides/constant/SurfaceBolideConstants.hpp"
#include "surface-bolides/fn/DepositedBolideVoxelGrid.hpp"
#include "surface-bolides/schema/LiveBolideCraterLedger.hpp"
#include "surface-explorer/schema/SurfaceExplorer.hpp"
#include "surface-relief/fn/EvaluateImpactCraterOpticalOverlay.hpp"

#include <algorithm>
#include <cmath>
#include <glm/common.hpp>
#include <glm/geometric.hpp>
#include <glm/vec2.hpp>
#include <glm/vec3.hpp>
#include <memory>

namespace derivean::engine::surfaceBolides {

[[nodiscard]] inline bool hasActiveLiveBolideCraters(const LiveBolideCraterLedger* ledger) noexcept {
    return ledger != nullptr && (!ledger->craters.empty() || !ledger->depositedVoxelPatches.empty());
}

// Retires live Day-Time macro-stream crater overlays once the committed planetary PlanetColumns::impactCraters has
// advanced past their impact timestamp so watched macro impacts are never double-excavated across planetary commits.
// Sub-macro local Day-Time craters and landed 0.25 m ejecta patches remain preserved intact.
[[nodiscard]] inline std::shared_ptr<const LiveBolideCraterLedger>
reconcileLiveBolideCraterLedgerWithCommittedBombardment(const std::shared_ptr<const LiveBolideCraterLedger>& ledger,
                                                        const ExactBolideTimestamp& committedBombardmentTimestamp) {
    if (!ledger || (ledger->craters.empty() && ledger->depositedVoxelPatches.empty()) ||
        (committedBombardmentTimestamp.wholeSeconds <= 0 && !(committedBombardmentTimestamp.fractionalSeconds > 0.0))) {
        return ledger;
    }
    bool anyRetiredMacroItem = false;
    for (const auto& craterEdit : ledger->craters) {
        if (craterEdit.isMacroStreamEvent && craterEdit.impactTimestamp < committedBombardmentTimestamp) {
            anyRetiredMacroItem = true;
            break;
        }
    }
    if (!anyRetiredMacroItem) {
        for (const auto& patch : ledger->depositedVoxelPatches) {
            if (patch.isMacroStreamEvent && patch.sourceImpactTimestamp < committedBombardmentTimestamp) {
                anyRetiredMacroItem = true;
                break;
            }
        }
    }
    if (!anyRetiredMacroItem) {
        return ledger;
    }
    auto reconciled = std::make_shared<LiveBolideCraterLedger>();
    reconciled->ledgerRevision = ledger->ledgerRevision + 1U;
    reconciled->thermalBucketRevision = ledger->thermalBucketRevision;
    reconciled->currentTimestamp = ledger->currentTimestamp;
    reconciled->craters.setMaximumRecordCount(ledger->craters.maximumRecordCount());
    reconciled->depositedVoxelPatches.setMaximumRecordCount(ledger->depositedVoxelPatches.maximumRecordCount());
    for (const auto& craterEdit : ledger->craters) {
        if (craterEdit.isMacroStreamEvent && craterEdit.impactTimestamp < committedBombardmentTimestamp) {
            continue;
        }
        if (auto appended = reconciled->craters.append(craterEdit); !appended) {
            // Preserve the last valid ledger intact rather than dropping surviving local craters on allocation failure.
            return ledger;
        }
    }
    for (const auto& patch : ledger->depositedVoxelPatches) {
        if (patch.isMacroStreamEvent && patch.sourceImpactTimestamp < committedBombardmentTimestamp) {
            continue;
        }
        if (auto appended = reconciled->depositedVoxelPatches.append(patch); !appended) {
            // Preserve the last valid ledger intact rather than dropping surviving deposited patches on failure.
            return ledger;
        }
    }
    return hasActiveLiveBolideCraters(reconciled.get()) ? std::move(reconciled) : nullptr;
}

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

// Analytical Stefan-Boltzmann radiative-conductive cooling of the fresh shock-heated crater floor:
// strictly monotonically decreasing from peakShockFloorTemperatureKelvin at t = impactTimestamp toward
// ambientFloorTemperatureKelvin, dt-invariant and exact in closed form at any planetary age.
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

[[nodiscard]] inline bool chartBoundsOverlapSphericalCap(const surfaceExplorer::SurfaceExplorer& explorer,
                                                         double radiusMeters,
                                                         const core::Vector3Double& centerDirection,
                                                         double boundingRadiusMeters, glm::dvec2 minimumChartMeters,
                                                         glm::dvec2 maximumChartMeters) noexcept {
    if (!(boundingRadiusMeters > 0.0)) {
        return false;
    }
    const glm::dvec3 centerUnit{centerDirection.coordinateX, centerDirection.coordinateY, centerDirection.coordinateZ};
    const double centerUpDot = glm::dot(centerUnit, explorer.up);
    if (centerUpDot <= 0.2) {
        return false;
    }
    const double scale = radiusMeters / centerUpDot;
    const glm::dvec2 centerChart{
        glm::dot(centerUnit, explorer.east) * scale,
        glm::dot(centerUnit, explorer.south) * scale,
    };
    const double closestEast = std::clamp(centerChart.x, minimumChartMeters.x, maximumChartMeters.x);
    const double closestSouth = std::clamp(centerChart.y, minimumChartMeters.y, maximumChartMeters.y);
    const double deltaEast = centerChart.x - closestEast;
    const double deltaSouth = centerChart.y - closestSouth;
    const double paddedRadius = boundingRadiusMeters * 1.08 + 2.0;
    return (deltaEast * deltaEast + deltaSouth * deltaSouth) <= (paddedRadius * paddedRadius);
}

[[nodiscard]] inline bool chartBoundsOverlapDepositedPatch(const DepositedBolideVoxelChartPatch& patch,
                                                           const ExactBolideTimestamp& currentTimestamp,
                                                           const surfaceExplorer::SurfaceExplorer& explorer,
                                                           double radiusMeters, glm::dvec2 minimumChartMeters,
                                                           glm::dvec2 maximumChartMeters,
                                                           bool incandescentOnly) noexcept {
    if (patch.columns.empty() ||
        !chartBoundsOverlapSphericalCap(explorer, radiusMeters, patch.boundingCenterDirection,
                                        patch.boundingRadiusMeters, minimumChartMeters, maximumChartMeters)) {
        return false;
    }

    const bool sameChartFrame = glm::dot(patch.chartUpUnit, explorer.up) > 0.999999999 &&
                                glm::dot(patch.chartEastUnit, explorer.east) > 0.999999999;
    if (sameChartFrame) {
        const std::int32_t queryMinimumCellX =
            static_cast<std::int32_t>(std::floor(minimumChartMeters.x * depositedVoxelCellsPerMeter)) - 1;
        const std::int32_t queryMaximumCellX =
            static_cast<std::int32_t>(std::floor(maximumChartMeters.x * depositedVoxelCellsPerMeter)) + 1;
        const std::int32_t queryMinimumCellY =
            static_cast<std::int32_t>(std::floor(minimumChartMeters.y * depositedVoxelCellsPerMeter)) - 1;
        const std::int32_t queryMaximumCellY =
            static_cast<std::int32_t>(std::floor(maximumChartMeters.y * depositedVoxelCellsPerMeter)) + 1;
        if (queryMaximumCellX < patch.minimumCellX || queryMinimumCellX > patch.maximumCellX ||
            queryMaximumCellY < patch.minimumCellY || queryMinimumCellY > patch.maximumCellY) {
            return false;
        }
        if (!incandescentOnly) {
            for (const std::uint64_t blockKey : patch.occupiedBlockKeys) {
                const std::int32_t blockMinimumX =
                    unpackDepositedVoxelCoordinateX(blockKey) * depositedVoxelBlockCellsPerSide;
                const std::int32_t blockMaximumX = blockMinimumX + depositedVoxelBlockCellsPerSide - 1;
                const std::int32_t blockMinimumY =
                    unpackDepositedVoxelCoordinateY(blockKey) * depositedVoxelBlockCellsPerSide;
                const std::int32_t blockMaximumY = blockMinimumY + depositedVoxelBlockCellsPerSide - 1;
                if (blockMaximumX >= queryMinimumCellX && blockMinimumX <= queryMaximumCellX &&
                    blockMaximumY >= queryMinimumCellY && blockMinimumY <= queryMaximumCellY) {
                    return true;
                }
            }
            return false;
        }
        for (const auto& column : patch.columns) {
            if (column.cellX >= queryMinimumCellX && column.cellX <= queryMaximumCellX &&
                column.cellY >= queryMinimumCellY && column.cellY <= queryMaximumCellY &&
                evaluateDepositedVoxelTemperatureKelvin(column, currentTimestamp) >=
                    (craterFloorVisibleIncandescenceThresholdKelvin - craterFloorThermalInvalidationHysteresisKelvin)) {
                return true;
            }
        }
        return false;
    }

    if (!incandescentOnly) {
        return true;
    }
    for (const auto& column : patch.columns) {
        if (evaluateDepositedVoxelTemperatureKelvin(column, currentTimestamp) >=
            (craterFloorVisibleIncandescenceThresholdKelvin - craterFloorThermalInvalidationHysteresisKelvin)) {
            return true;
        }
    }
    return false;
}

// Conservative O(N_craters + N_patches) 2D overlap test in the explorer's tangent chart coordinates.
[[nodiscard]] inline bool chartBoundsOverlapLiveBolideCraters(const LiveBolideCraterLedger& ledger,
                                                              const surfaceExplorer::SurfaceExplorer& explorer,
                                                              double radiusMeters, glm::dvec2 minimumChartMeters,
                                                              glm::dvec2 maximumChartMeters,
                                                              bool incandescentOnly = false) noexcept {
    const double minimumInvalidationTemperatureKelvin =
        craterFloorVisibleIncandescenceThresholdKelvin - craterFloorThermalInvalidationHysteresisKelvin;
    for (const auto& craterEdit : ledger.craters) {
        if (incandescentOnly && evaluateBolideCraterFloorTemperatureKelvin(craterEdit, ledger.currentTimestamp) <
                                    minimumInvalidationTemperatureKelvin) {
            continue;
        }
        if (chartBoundsOverlapSphericalCap(explorer, radiusMeters, craterEdit.preparedGeometry.centerDirection,
                                           craterEdit.outerBoundingRadiusMeters, minimumChartMeters,
                                           maximumChartMeters)) {
            return true;
        }
    }
    for (const auto& patch : ledger.depositedVoxelPatches) {
        if (chartBoundsOverlapDepositedPatch(patch, ledger.currentTimestamp, explorer, radiusMeters, minimumChartMeters,
                                             maximumChartMeters, incandescentOnly)) {
            return true;
        }
    }
    return false;
}

// Returns conservative vertical elevation expansion [m] required for culling bounds when live bolide edits overlap.
[[nodiscard]] inline double computeLiveBolideCraterVerticalExpansionMeters(
    const LiveBolideCraterLedger& ledger, const surfaceExplorer::SurfaceExplorer& explorer, double radiusMeters,
    glm::dvec2 minimumChartMeters, glm::dvec2 maximumChartMeters) noexcept {
    double maximumExpansionMeters = 0.0;
    for (const auto& craterEdit : ledger.craters) {
        if (chartBoundsOverlapSphericalCap(explorer, radiusMeters, craterEdit.preparedGeometry.centerDirection,
                                           craterEdit.outerBoundingRadiusMeters, minimumChartMeters,
                                           maximumChartMeters)) {
            const double reliefExtent = 1.25 * std::max(static_cast<double>(craterEdit.crater.excavationDepthMeters),
                                                        static_cast<double>(craterEdit.crater.rimHeightMeters)) +
                                        4.0;
            maximumExpansionMeters = std::max(maximumExpansionMeters, reliefExtent);
        }
    }
    for (const auto& patch : ledger.depositedVoxelPatches) {
        if (chartBoundsOverlapDepositedPatch(patch, ledger.currentTimestamp, explorer, radiusMeters, minimumChartMeters,
                                             maximumChartMeters, false)) {
            maximumExpansionMeters =
                std::max(maximumExpansionMeters, static_cast<double>(patch.maximumAddedHeightMeters) + 1.0);
        }
    }
    return maximumExpansionMeters;
}

// Applies permanent Day-Time bolide crater excavation, oblique elliptical geometry, radiatively cooling floor
// temperature, and optionally permanently landed 0.25 m grid-aligned ejecta columns onto any sampled surface point.
// Continuous heightfield and geomorph corner samplers pass includeDepositedVoxels = false so discrete 0.25 m
// boulders never corner-tilt mixed roofs or create single-vertex triangular spikes on coarser LOD heightfields.
[[nodiscard]] inline bool applyLiveBolideCraterLedgerOverlay(
    const LiveBolideCraterLedger& ledger, glm::dvec3 surfaceDirection, double& elevationMetersInOut,
    float& surfaceTemperatureKelvinInOut, glm::vec3& matteAlbedoRgbInOut, bool includeDepositedVoxels = true,
    surfaceExplorer::ImpactCraterOpticalState* sharedOpticalStateInOut = nullptr) noexcept {
    if (ledger.craters.empty() && (!includeDepositedVoxels || ledger.depositedVoxelPatches.empty())) {
        return false;
    }
    const core::Vector3Double queryDirection{surfaceDirection.x, surfaceDirection.y, surfaceDirection.z};
    bool modified = false;
    double aggregatedExcavationDepthMeters = 0.0;
    double aggregatedWallTalusFraction = 0.0;
    double aggregatedEjectaThicknessMeters = 0.0;
    double aggregatedEjectaRayIntensity = 0.0;
    double aggregatedBrecciaDamageBoost = 0.0;
    double aggregatedBoulderCoverage = 0.0;
    bool hasOpticalOverlay = false;

    for (const auto& craterEdit : ledger.craters) {
        const auto& geometry = craterEdit.preparedGeometry;
        const double normalDot = core::computeDotProduct(queryDirection, geometry.centerDirection);
        if (normalDot < craterEdit.minimumNormalDot) {
            continue;
        }
        double radialDistanceMeters = 0.0;
        const auto profile = simulation::crustalImpacts::evaluatePreparedObliqueCraterAtDirection(
            craterEdit.crater, geometry, queryDirection, craterEdit.planetRadiusMeters, &radialDistanceMeters,
            craterEdit.surfaceGravityMetersPerSecondSquared, true,
            std::max(craterEdit.analyticalEjectaVolumeScale, 0.0), false);
        const double excavationProgress = evaluateBolideCraterExcavationProgress(craterEdit, ledger.currentTimestamp);
        if (profile.elevationDeltaMeters == 0.0 && profile.ejectaThicknessMeters == 0.0 &&
            profile.brecciaDamageBoost == 0.0 && profile.wallTalusFraction == 0.0 &&
            profile.ejectaRayIntensity == 0.0 && profile.boulderCoverage == 0.0) {
            continue;
        }
        if (excavationProgress > 0.0) {
            elevationMetersInOut += profile.elevationDeltaMeters * excavationProgress;
            modified = true;
        }

        double ellipticalNormalizedRadius = radialDistanceMeters / std::max(geometry.rimRadiusMeters, 1.0e-6);
        if (geometry.isOblique) {
            const double rawAlong = core::computeDotProduct(queryDirection, geometry.downrangeAxis);
            const double rawCross = core::computeDotProduct(queryDirection, geometry.crossrangeAxis);
            const double projectedSine = std::hypot(rawAlong, rawCross);
            if (projectedSine > 1.0e-15) {
                const double scaleToMeters = radialDistanceMeters / projectedSine;
                const double normalizedAlong = (rawAlong * scaleToMeters) / geometry.semiMajorAxisMeters;
                const double normalizedCross = (rawCross * scaleToMeters) / geometry.semiMinorAxisMeters;
                ellipticalNormalizedRadius = std::hypot(normalizedAlong, normalizedCross);
            } else {
                ellipticalNormalizedRadius = 0.0;
            }
        }

        if (ellipticalNormalizedRadius < 1.15) {
            const double centerFloorKelvin =
                evaluateBolideCraterFloorTemperatureKelvin(craterEdit, ledger.currentTimestamp);
            const double ambientKelvin =
                std::max(craterEdit.ambientFloorTemperatureKelvin, static_cast<double>(surfaceTemperatureKelvinInOut));
            const double thermalRadialWeight =
                1.0 - simulation::crustalImpacts::evaluateCubicSmoothstep(0.45, 1.12, ellipticalNormalizedRadius);
            const double localTemperatureKelvin =
                ambientKelvin + thermalRadialWeight * std::max(0.0, centerFloorKelvin - ambientKelvin);
            surfaceTemperatureKelvinInOut =
                std::max(surfaceTemperatureKelvinInOut, static_cast<float>(localTemperatureKelvin));
            modified = true;
        }

        if (excavationProgress > 0.0) {
            // Aggregate optical channels identically to AccumulateImpactCraterSample before applying the nonlinear
            // matte albedo overlay once so overlapping live craters are order-independent and match planetary handoff.
            aggregatedExcavationDepthMeters = std::max(
                aggregatedExcavationDepthMeters, profile.exposedOpticalExcavationDepthMeters * excavationProgress);
            aggregatedWallTalusFraction =
                std::max(aggregatedWallTalusFraction, profile.wallTalusFraction * excavationProgress);
            aggregatedEjectaThicknessMeters += profile.ejectaThicknessMeters * excavationProgress;
            aggregatedEjectaRayIntensity =
                std::max(aggregatedEjectaRayIntensity, profile.ejectaRayIntensity * excavationProgress);
            aggregatedBrecciaDamageBoost =
                std::max(aggregatedBrecciaDamageBoost, profile.brecciaDamageBoost * excavationProgress);
            aggregatedBoulderCoverage =
                std::max(aggregatedBoulderCoverage, profile.boulderCoverage * excavationProgress);
            hasOpticalOverlay = true;
        }
    }

    if (hasOpticalOverlay) {
        if (sharedOpticalStateInOut != nullptr) {
            surfaceExplorer::composeImpactCraterOpticalWithLiveOverlay(
                *sharedOpticalStateInOut, matteAlbedoRgbInOut, aggregatedExcavationDepthMeters,
                aggregatedWallTalusFraction, aggregatedEjectaThicknessMeters, aggregatedEjectaRayIntensity,
                aggregatedBrecciaDamageBoost, aggregatedBoulderCoverage);
        } else {
            surfaceExplorer::applyImpactCraterOpticalOverlay(
                aggregatedExcavationDepthMeters, aggregatedWallTalusFraction, aggregatedEjectaThicknessMeters,
                aggregatedEjectaRayIntensity, aggregatedBrecciaDamageBoost, aggregatedBoulderCoverage, 0.0,
                matteAlbedoRgbInOut);
        }
    }

    if (!includeDepositedVoxels) {
        return modified;
    }

    for (const auto& patch : ledger.depositedVoxelPatches) {
        if (patch.columns.empty() ||
            core::computeDotProduct(queryDirection, patch.boundingCenterDirection) < patch.minimumNormalDot) {
            continue;
        }
        glm::dvec2 chartMeters{0.0, 0.0};
        if (!projectDirectionToPatchChartMeters(patch.chartEastUnit, patch.chartUpUnit, patch.chartSouthUnit,
                                                surfaceDirection, patch.planetRadiusMeters, chartMeters)) {
            continue;
        }
        const std::int32_t cellX = static_cast<std::int32_t>(std::floor(chartMeters.x * depositedVoxelCellsPerMeter));
        const std::int32_t cellY = static_cast<std::int32_t>(std::floor(chartMeters.y * depositedVoxelCellsPerMeter));
        if (cellX < patch.minimumCellX || cellX > patch.maximumCellX || cellY < patch.minimumCellY ||
            cellY > patch.maximumCellY) {
            continue;
        }
        if (const auto* deposited = findDepositedVoxelColumn(patch, cellX, cellY); deposited != nullptr) {
            elevationMetersInOut += static_cast<double>(deposited->addedHeightMeters);
            matteAlbedoRgbInOut = deposited->matteAlbedoRgb;
            const double cooledKelvin = evaluateDepositedVoxelTemperatureKelvin(*deposited, ledger.currentTimestamp);
            surfaceTemperatureKelvinInOut = std::max(surfaceTemperatureKelvinInOut, static_cast<float>(cooledKelvin));
            modified = true;
        }
    }

    return modified;
}

} // namespace derivean::engine::surfaceBolides
