#pragma once

#include <cstddef>
#include <cstdint>
#include <string>

namespace derivean::application::planetTour {

struct JoltCollisionProbeReport {
    bool volumetricFieldReady = false;
    std::size_t signedDistanceBubbleNotANumberCount = 0U;
    std::size_t signedDistanceBubbleInfinityCount = 0U;
    std::uint32_t executedPhysicsStepCount = 0U;
    double initialFeetElevationMeters = 0.0;
    double settledFeetElevationMeters = 0.0;
    double minimumFeetElevationMeters = 0.0;
    double finalFeetElevationMeters = 0.0;
    double minimumSignedDistanceMeters = 0.0;
    double minimumDropBelowSettledMeters = 0.0;
    double minimumPostSettleRadialVelocityMetersPerSecond = 0.0;
    bool settledGroundedBeforeJump = false;
    bool endedGrounded = false;
    bool allStatesFinite = true;
    bool exitedCollisionBubbleBottom = false;
    bool fallThroughDetected = false;
    std::string failureReason{};

    [[nodiscard]] bool passed() const noexcept {
        return volumetricFieldReady && signedDistanceBubbleNotANumberCount == 0U &&
               signedDistanceBubbleInfinityCount == 0U && allStatesFinite && !exitedCollisionBubbleBottom &&
               !fallThroughDetected && failureReason.empty();
    }
};

} // namespace derivean::application::planetTour
