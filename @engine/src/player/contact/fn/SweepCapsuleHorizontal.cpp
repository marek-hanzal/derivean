#include "player/contact/fn/SweepCapsuleHorizontal.hpp"

#include "player/contact/fn/SampleCapsuleHeightPatch.hpp"
#include "player/locomotion/constant/PlayerLocomotionConstants.hpp"

#include <algorithm>
#include <cmath>

namespace derivean::engine::player {

namespace {

constexpr float kSweepMaxSubstepMeters = 0.05f;

bool isCandidateBlockedByCliff(
    const gpu::GpuSurfaceProbeResult& probe,
    float currentEast,
    float currentNorth,
    float candidateEast,
    float candidateNorth,
    float capsuleRadiusMeters,
    float blockingHeightMeters,
    bool requireVerifiedCoverage
) noexcept {
    const CapsuleHeightSample candidate =
        sampleCapsuleSolidPatch(probe, candidateEast, candidateNorth, capsuleRadiusMeters, blockingHeightMeters);
    if (requireVerifiedCoverage && !candidate.isFullyCovered) {
        // Never allow moving blindly beyond verified collision patch coverage (#110 follow-up Finding 1).
        // Permit only moving strictly back toward the patch center if starting outside coverage.
        const float currentDistanceMeters = std::hypot(currentEast - probe.patchCenterEastMeters, currentNorth - probe.patchCenterNorthMeters);
        const float candidateDistanceMeters = std::hypot(candidateEast - probe.patchCenterEastMeters, candidateNorth - probe.patchCenterNorthMeters);
        if (candidateDistanceMeters >= currentDistanceMeters - 1.0e-4f) {
            return true;
        }
    }
    if (!candidate.hasSample || candidate.maxCliffPenetrationMeters <= 0.0f) {
        return false;
    }
    const CapsuleHeightSample current =
        sampleCapsuleSolidPatch(probe, currentEast, currentNorth, capsuleRadiusMeters, blockingHeightMeters);
    // Allow moving strictly away from a cliff if already slightly overlapping its perimeter halo.
    if (current.hasSample && current.maxCliffPenetrationMeters > 0.0f &&
        candidate.maxCliffPenetrationMeters < current.maxCliffPenetrationMeters - 1.0e-4f) {
        return false;
    }
    return true;
}

} // namespace

// Sub-stepped swept circular capsule horizontal move with smooth axis wall-sliding (#110).
void sweepCapsuleHorizontal(
    const gpu::GpuSurfaceProbeResult& probe,
    float startEast,
    float startNorth,
    float& deltaEastMeters,
    float& deltaNorthMeters,
    float blockingHeightMeters,
    bool requireVerifiedCoverage,
    CapsuleHeightSample& finalSample
) noexcept {
    if (probe.patchValidFlag < 0.5f) {
        // Fallback for synthetic CPU tests without a GPU 32x32 patch.
        if (deltaEastMeters > 0.0f && probe.footEastSurfaceHeightMeters > blockingHeightMeters) {
            deltaEastMeters = 0.0f;
        } else if (deltaEastMeters < 0.0f && probe.footWestSurfaceHeightMeters > blockingHeightMeters) {
            deltaEastMeters = 0.0f;
        }
        if (deltaNorthMeters > 0.0f && probe.footNorthSurfaceHeightMeters > blockingHeightMeters) {
            deltaNorthMeters = 0.0f;
        } else if (deltaNorthMeters < 0.0f && probe.footSouthSurfaceHeightMeters > blockingHeightMeters) {
            deltaNorthMeters = 0.0f;
        }
        finalSample = CapsuleHeightSample{};
        return;
    }

    const float totalDistanceMeters = std::hypot(deltaEastMeters, deltaNorthMeters);
    const int substepCount = (totalDistanceMeters > 1.0e-5f)
        ? std::clamp(static_cast<int>(std::ceil(totalDistanceMeters / kSweepMaxSubstepMeters)), 1, 256)
        : 1;
    const float stepEastMeters = deltaEastMeters / static_cast<float>(substepCount);
    const float stepNorthMeters = deltaNorthMeters / static_cast<float>(substepCount);

    float currentEastMeters = startEast;
    float currentNorthMeters = startNorth;
    for (int substepIndex = 0; substepIndex < substepCount; ++substepIndex) {
        if (totalDistanceMeters <= 1.0e-5f) {
            break;
        }
        const float candidateEastMeters = currentEastMeters + stepEastMeters;
        const float candidateNorthMeters = currentNorthMeters + stepNorthMeters;
        if (!isCandidateBlockedByCliff(probe, currentEastMeters, currentNorthMeters, candidateEastMeters, candidateNorthMeters, kPlayerCapsuleRadiusMeters, blockingHeightMeters, requireVerifiedCoverage)) {
            currentEastMeters = candidateEastMeters;
            currentNorthMeters = candidateNorthMeters;
            continue;
        }
        bool slid = false;
        if (std::abs(stepEastMeters) > 1.0e-6f &&
            !isCandidateBlockedByCliff(probe, currentEastMeters, currentNorthMeters, candidateEastMeters, currentNorthMeters, kPlayerCapsuleRadiusMeters, blockingHeightMeters, requireVerifiedCoverage)) {
            currentEastMeters = candidateEastMeters;
            slid = true;
        }
        if (std::abs(stepNorthMeters) > 1.0e-6f &&
            !isCandidateBlockedByCliff(probe, currentEastMeters, currentNorthMeters, currentEastMeters, candidateNorthMeters, kPlayerCapsuleRadiusMeters, blockingHeightMeters, requireVerifiedCoverage)) {
            currentNorthMeters = candidateNorthMeters;
            slid = true;
        }
        if (!slid) {
            break;
        }
    }

    deltaEastMeters = currentEastMeters - startEast;
    deltaNorthMeters = currentNorthMeters - startNorth;
    finalSample = sampleCapsuleSolidPatch(probe, currentEastMeters, currentNorthMeters, kPlayerCapsuleRadiusMeters, blockingHeightMeters);
}

} // namespace derivean::engine::player
