#pragma once

#include "surface-explorer/constant/SurfaceExplorerSettings.hpp"
#include "surface-explorer/schema/SurfaceExplorer.hpp"
#include "surface-player-collision/constant/SurfacePlayerCollisionSettings.hpp"
#include "surface-player-collision/fn/RefreshLocalSignedDistanceCollisionBody.hpp"
#include "surface-player-collision/schema/LocalSignedDistanceCollisionField.hpp"
#include "surface-player-collision/schema/SurfacePlayerCollisionResult.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <glm/geometric.hpp>
#include <glm/vec3.hpp>
#include <optional>

namespace derivean::engine::surfaceExplorer {

// Deterministic swept-segment catch and iterative Newton SDF depenetration guard over
// LocalSignedDistanceCollisionField. Prevents single-sided JPH::MeshShape backface tunneling during fast falls, landing
// transitions, or bubble refreshes while preserving natural traversal underneath 3D overhangs and rock arches (floor
// gradients push +Y; ceiling push -Y).
inline void applyLocalSignedDistanceSafetyGuard(const LocalSignedDistanceCollisionField& field,
                                                const LocalSignedDistanceFieldChartTransform& chartTransform,
                                                const SurfaceExplorer& explorer, glm::dvec3 startFeetMeters,
                                                bool flying, SurfacePlayerCollisionResult& resolved) noexcept {
    if (flying || !field.isReady() || !chartTransform.valid) {
        return;
    }

    constexpr double targetSurfaceClearanceMeters = 0.02;
    constexpr double groundedSagittaToleranceMeters = 0.06;
    constexpr double minimumGroundedSignedDistanceMeters = -0.15;
    constexpr double upperBodyPenetrationThresholdMeters = -0.02;
    constexpr double walkableNormalMinimumY = 0.45;
    constexpr double ceilingNormalMaximumY = -0.45;
    constexpr int maximumFeetNewtonIterations = 24;
    constexpr int maximumUpperBodyNewtonIterations = 4;

    const auto sampleInCurrentChart =
        [&](glm::dvec3 pointMeters) noexcept -> std::optional<SignedDistanceGradientSample> {
        const glm::dvec3 fieldPoint =
            field.transformChartPointToFieldFrame(pointMeters, explorer.up, explorer.east, explorer.south);
        if (!field.containsChartPoint(fieldPoint, 0.0)) {
            return std::nullopt;
        }
        SignedDistanceGradientSample sample = field.sampleSignedDistanceAndGradientMeters(fieldPoint);
        if (glm::length(sample.gradient) <= 1.0e-4) {
            const double probeStepMeters = 0.5 * field.voxelSpacingMeters;
            if (field.containsChartPoint(fieldPoint, probeStepMeters)) {
                const double inverseSpan = 0.5 / probeStepMeters;
                sample.gradient = {
                    (field.sampleSignedDistanceMeters(fieldPoint + glm::dvec3{probeStepMeters, 0.0, 0.0}) -
                     field.sampleSignedDistanceMeters(fieldPoint - glm::dvec3{probeStepMeters, 0.0, 0.0})) *
                        inverseSpan,
                    (field.sampleSignedDistanceMeters(fieldPoint + glm::dvec3{0.0, probeStepMeters, 0.0}) -
                     field.sampleSignedDistanceMeters(fieldPoint - glm::dvec3{0.0, probeStepMeters, 0.0})) *
                        inverseSpan,
                    (field.sampleSignedDistanceMeters(fieldPoint + glm::dvec3{0.0, 0.0, probeStepMeters}) -
                     field.sampleSignedDistanceMeters(fieldPoint - glm::dvec3{0.0, 0.0, probeStepMeters})) *
                        inverseSpan,
                };
            }
        }
        sample.gradient = chartTransform.rotateDirectionToCurrentChart(sample.gradient);
        return sample;
    };

    const auto resolveOutwardNormal = [](const glm::dvec3& gradient) noexcept {
        const double gradientLength = glm::length(gradient);
        return gradientLength > 1.0e-4 ? (gradient / gradientLength) : glm::dvec3{0.0, 1.0, 0.0};
    };

    // Stage 1: Swept-segment entry catch prevents fast falls from tunneling straight across thin single-sided bridges.
    // Skip straight-chord probing during continuous grounded traversal so WalkStairs steps (0.40-0.45 m) and convex
    // boulder crests (R ~ 1 m) are never falsely clipped across the chord while Stage 2/3 still guard endpoint depth.
    bool sweptCrossingCaught = false;
    const glm::dvec3 travelMeters = resolved.feetMeters - startFeetMeters;
    const double travelLengthMeters = glm::length(travelMeters);
    const std::optional<SignedDistanceGradientSample> startSample = sampleInCurrentChart(startFeetMeters);
    const double maximumGroundedStepDropMeters =
        static_cast<double>(maximumWalkingStepHeightMeters + surfacePlayerSkinMeters) + 0.10;
    const bool continuousGroundedTraversal =
        resolved.startedOnGround && resolved.onGround &&
        (resolved.feetMeters.y - startFeetMeters.y) >= -maximumGroundedStepDropMeters;
    if (!continuousGroundedTraversal && startSample && startSample->signedDistanceMeters >= -0.01 &&
        travelLengthMeters > 1.0e-4) {
        const double entryThresholdMeters = resolved.onGround ? -groundedSagittaToleranceMeters : 0.0;
        const double stepSpacingMeters = std::max(0.25 * field.voxelSpacingMeters, 0.05);
        const int segmentSamples =
            std::clamp(static_cast<int>(std::ceil(travelLengthMeters / stepSpacingMeters)), 1, 32);
        double previousParameter = 0.0;
        for (int sampleIndex = 1; sampleIndex <= segmentSamples; ++sampleIndex) {
            const double parameter = static_cast<double>(sampleIndex) / static_cast<double>(segmentSamples);
            const glm::dvec3 probePoint = startFeetMeters + travelMeters * parameter;
            const std::optional<SignedDistanceGradientSample> probeSample = sampleInCurrentChart(probePoint);
            if (!probeSample) {
                break;
            }
            if (probeSample->signedDistanceMeters < entryThresholdMeters) {
                double lowParameter = previousParameter;
                double highParameter = parameter;
                for (int bisectIteration = 0; bisectIteration < 6; ++bisectIteration) {
                    const double midpointParameter = 0.5 * (lowParameter + highParameter);
                    const auto midpointSample =
                        sampleInCurrentChart(startFeetMeters + travelMeters * midpointParameter);
                    if (!midpointSample || midpointSample->signedDistanceMeters < 0.0) {
                        highParameter = midpointParameter;
                    } else {
                        lowParameter = midpointParameter;
                    }
                }
                resolved.feetMeters = startFeetMeters + travelMeters * lowParameter;
                sweptCrossingCaught = true;
                break;
            }
            previousParameter = parameter;
        }
    }

    // Stage 2: Iterative Newton depenetration at the feet along normalize(gradSdf) back to sdf >= +0.02 m.
    const std::optional<SignedDistanceGradientSample> endFeetSample = sampleInCurrentChart(resolved.feetMeters);
    const bool feetRequiresDepenetration =
        endFeetSample.has_value() &&
        (sweptCrossingCaught || (!resolved.onGround && endFeetSample->signedDistanceMeters < 0.0) ||
         endFeetSample->signedDistanceMeters < -groundedSagittaToleranceMeters);
    if (feetRequiresDepenetration) {
        bool pushedFeet = false;
        glm::dvec3 lastOutwardNormal{0.0, 1.0, 0.0};
        for (int iteration = 0; iteration < maximumFeetNewtonIterations; ++iteration) {
            const std::optional<SignedDistanceGradientSample> currentSample = sampleInCurrentChart(resolved.feetMeters);
            if (!currentSample) {
                break;
            }
            const double deficitMeters = targetSurfaceClearanceMeters - currentSample->signedDistanceMeters;
            if (deficitMeters <= 1.0e-4) {
                break;
            }
            const glm::dvec3 outwardNormal = resolveOutwardNormal(currentSample->gradient);
            const double stepMeters = std::min(deficitMeters, 1.5 * field.voxelSpacingMeters);
            const glm::dvec3 proposedFeetMeters = resolved.feetMeters + outwardNormal * stepMeters;
            if (!sampleInCurrentChart(proposedFeetMeters)) {
                break;
            }
            resolved.feetMeters = proposedFeetMeters;
            lastOutwardNormal = outwardNormal;
            pushedFeet = true;
        }
        const std::optional<SignedDistanceGradientSample> postFeetSample = sampleInCurrentChart(resolved.feetMeters);
        const bool feetClearedDeepBurial =
            postFeetSample.has_value() && postFeetSample->signedDistanceMeters >= minimumGroundedSignedDistanceMeters;
        if (!feetClearedDeepBurial) {
            resolved.onGround = false;
        }
        if (pushedFeet) {
            if (lastOutwardNormal.y >= walkableNormalMinimumY) {
                if (feetClearedDeepBurial) {
                    if (!resolved.startedOnGround && resolved.verticalMetersPerSecond < 0.0) {
                        resolved.impactSpeedMetersPerSecond =
                            std::max(resolved.impactSpeedMetersPerSecond, -resolved.verticalMetersPerSecond);
                    }
                    resolved.onGround = true;
                }
                if (resolved.verticalMetersPerSecond < 0.0) {
                    resolved.verticalMetersPerSecond = 0.0;
                }
            } else if (lastOutwardNormal.y <= ceilingNormalMaximumY) {
                resolved.hitCeiling = true;
                if (resolved.verticalMetersPerSecond > 0.0) {
                    resolved.verticalMetersPerSecond = 0.0;
                }
            }
        }
    }

    // Stage 3: Upper-body (waist & head) depenetration catches overhang ceiling bonks and lateral wall penetrations
    // along local gradSdf (pushing downward away from arch ceilings, never lifting onto the roof).
    const std::array<glm::dvec3, 2U> upperBodyOffsets{{
        glm::dvec3{0.0, 0.5 * static_cast<double>(surfacePlayerHeightMeters), 0.0},
        glm::dvec3{0.0, static_cast<double>(surfacePlayerHeightMeters), 0.0},
    }};
    for (const glm::dvec3& bodyOffset : upperBodyOffsets) {
        const std::optional<SignedDistanceGradientSample> initialBodySample =
            sampleInCurrentChart(resolved.feetMeters + bodyOffset);
        if (!initialBodySample || initialBodySample->signedDistanceMeters >= upperBodyPenetrationThresholdMeters) {
            continue;
        }
        for (int iteration = 0; iteration < maximumUpperBodyNewtonIterations; ++iteration) {
            const std::optional<SignedDistanceGradientSample> currentBodySample =
                sampleInCurrentChart(resolved.feetMeters + bodyOffset);
            if (!currentBodySample) {
                break;
            }
            const double deficitMeters = targetSurfaceClearanceMeters - currentBodySample->signedDistanceMeters;
            if (deficitMeters <= 1.0e-4) {
                break;
            }
            const glm::dvec3 outwardNormal = resolveOutwardNormal(currentBodySample->gradient);
            const double stepMeters = std::min(deficitMeters, 1.0 * field.voxelSpacingMeters);
            const glm::dvec3 proposedFeet = resolved.feetMeters + outwardNormal * stepMeters;
            if (outwardNormal.y < 0.0) {
                const auto proposedFeetSample = sampleInCurrentChart(proposedFeet);
                if (proposedFeetSample && proposedFeetSample->signedDistanceMeters < -0.02) {
                    resolved.hitCeiling = true;
                    if (resolved.verticalMetersPerSecond > 0.0) {
                        resolved.verticalMetersPerSecond = 0.0;
                    }
                    break;
                }
            }
            resolved.feetMeters = proposedFeet;
            if (outwardNormal.y <= ceilingNormalMaximumY) {
                resolved.hitCeiling = true;
                if (resolved.verticalMetersPerSecond > 0.0) {
                    resolved.verticalMetersPerSecond = 0.0;
                }
            }
        }
    }
}

} // namespace derivean::engine::surfaceExplorer
