#pragma once

#include "planet-tour-verifier/constant/PlanetTourConstants.hpp"
#include "planet-tour-verifier/schema/JoltCollisionProbeReport.hpp"
#include "surface-player-collision/schema/LocalSignedDistanceCollisionField.hpp"

#include <cmath>
#include <cstddef>
#include <cstdint>
#include <format>
#include <string>

namespace derivean::application::planetTour {

struct SignedDistanceBubbleAudit {
    std::size_t notANumberCount = 0U;
    std::size_t infinityCount = 0U;
};

[[nodiscard]] inline SignedDistanceBubbleAudit auditSignedDistanceCollisionBubble(
    const engine::surfaceExplorer::LocalSignedDistanceCollisionField& field) noexcept {
    SignedDistanceBubbleAudit audit{};
    for (const std::uint16_t rawHalfBits : field.signedDistanceHalfValues) {
        const std::uint32_t exponent = (static_cast<std::uint32_t>(rawHalfBits) >> 10U) & 0x1FU;
        const std::uint32_t mantissa = static_cast<std::uint32_t>(rawHalfBits) & 0x03FFU;
        if (exponent == 31U) {
            if (mantissa != 0U) {
                ++audit.notANumberCount;
            } else {
                ++audit.infinityCount;
            }
        }
    }
    return audit;
}

// Evaluates final pass/fail classification for a completed Jolt surface grounding & walk fall-through probe.
inline void finalizeJoltProbeReport(JoltCollisionProbeReport& reportInOut) {
    reportInOut.fallThroughDetected = false;
    reportInOut.failureReason.clear();

    if (!reportInOut.volumetricFieldReady) {
        reportInOut.fallThroughDetected = true;
        reportInOut.failureReason = "Authoritative GPU SDF Jolt collision bubble did not become ready.";
        return;
    }
    if (reportInOut.signedDistanceBubbleNotANumberCount > 0U || reportInOut.signedDistanceBubbleInfinityCount > 0U) {
        reportInOut.fallThroughDetected = true;
        reportInOut.failureReason =
            std::format("GPU SDF collision bubble contained non-finite samples (NaN={}, Inf={}).",
                        reportInOut.signedDistanceBubbleNotANumberCount, reportInOut.signedDistanceBubbleInfinityCount);
        return;
    }
    if (!reportInOut.allStatesFinite) {
        reportInOut.fallThroughDetected = true;
        reportInOut.failureReason = "SurfaceExplorer state became non-finite during Jolt collision stepping.";
        return;
    }
    if (reportInOut.exitedCollisionBubbleBottom) {
        reportInOut.fallThroughDetected = true;
        reportInOut.failureReason = "Player feet exited the bottom boundary of the Jolt collision bubble.";
        return;
    }
    if (!std::isfinite(reportInOut.minimumSignedDistanceMeters)) {
        reportInOut.fallThroughDetected = true;
        reportInOut.failureReason =
            "Jolt probe never sampled player feet inside the authoritative GPU SDF collision bubble.";
        return;
    }
    if (reportInOut.minimumSignedDistanceMeters < joltProbeMinimumAllowedSignedDistanceMeters) {
        reportInOut.fallThroughDetected = true;
        reportInOut.failureReason =
            std::format("Jolt tunneling detected: minimum feet SDF {:.3f} m < {:.3f} m.",
                        reportInOut.minimumSignedDistanceMeters, joltProbeMinimumAllowedSignedDistanceMeters);
        return;
    }
    if (!reportInOut.settledGroundedBeforeJump) {
        reportInOut.fallThroughDetected = true;
        reportInOut.failureReason = "Player failed to settle grounded on Jolt surface before jump probe.";
        return;
    }
    if (reportInOut.minimumPostSettleRadialVelocityMetersPerSecond <
        joltProbeMinimumAllowedPostSettleRadialVelocityMetersPerSecond) {
        reportInOut.fallThroughDetected = true;
        reportInOut.failureReason =
            std::format("Unbounded post-settle free-fall velocity detected: {:.2f} m/s < {:.2f} m/s.",
                        reportInOut.minimumPostSettleRadialVelocityMetersPerSecond,
                        joltProbeMinimumAllowedPostSettleRadialVelocityMetersPerSecond);
        return;
    }
    if (reportInOut.minimumDropBelowSettledMeters < joltProbeMinimumAllowedDropBelowSettledMeters) {
        reportInOut.fallThroughDetected = true;
        reportInOut.failureReason =
            std::format("Player fell below settled 3D Jolt surface: minimum drop {:.2f} m < {:.2f} m.",
                        reportInOut.minimumDropBelowSettledMeters, joltProbeMinimumAllowedDropBelowSettledMeters);
        return;
    }
    if (!reportInOut.endedGrounded) {
        reportInOut.fallThroughDetected = true;
        reportInOut.failureReason = "Player failed to re-establish Jolt ground contact after jump and micro-walk.";
    }
}

} // namespace derivean::application::planetTour
