#include "planet-tour-verifier/fn/VerifyJoltSurfaceGrounding.hpp"

#include "planet-tour-verifier/constant/PlanetTourConstants.hpp"
#include "planet-tour-verifier/fn/EvaluateJoltProbeOutcome.hpp"
#include "planet-tour-verifier/fn/RenderCleanSurfaceFrame.hpp"
#include "surface-explorer/fn/SurfaceExplorerMotion.hpp"
#include "surface-explorer/schema/SurfaceMotion.hpp"
#include "surface-player-collision/fn/RefreshLocalSignedDistanceCollisionBody.hpp"

#include <SDL3/SDL_gpu.h>
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <limits>
#include <memory>
#include <utility>

namespace derivean::application::planetTour {
namespace {

[[nodiscard]] bool areExplorerKinematicsFinite(const engine::surfaceExplorer::SurfaceExplorer& explorer) noexcept {
    return std::isfinite(explorer.chartMeters.x) && std::isfinite(explorer.chartMeters.y) &&
           std::isfinite(explorer.altitudeMeters) && std::isfinite(explorer.radialVelocityMetersPerSecond) &&
           std::isfinite(explorer.horizontalVelocityMetersPerSecond.x) &&
           std::isfinite(explorer.horizontalVelocityMetersPerSecond.y);
}

void observeExplorerCollisionStep(
    const engine::surfaceExplorer::SurfaceExplorer& explorer, double planetRadiusMeters,
    const engine::surfaceExplorer::SurfaceRelief* relief,
    const std::shared_ptr<const engine::surfaceExplorer::LocalSignedDistanceCollisionField>& collisionField,
    bool recordSignedDistance, bool hasSettledBaseline, JoltCollisionProbeReport& reportInOut) noexcept {
    if (!areExplorerKinematicsFinite(explorer)) {
        reportInOut.allStatesFinite = false;
        return;
    }

    const double groundSupportMeters =
        engine::surfaceExplorer::readSurfaceExplorerGroundElevationMeters(explorer, planetRadiusMeters, relief);
    const double feetElevationMeters = groundSupportMeters + explorer.altitudeMeters;
    if (!std::isfinite(groundSupportMeters) || !std::isfinite(feetElevationMeters)) {
        reportInOut.allStatesFinite = false;
        return;
    }

    reportInOut.minimumFeetElevationMeters = std::min(reportInOut.minimumFeetElevationMeters, feetElevationMeters);
    reportInOut.finalFeetElevationMeters = feetElevationMeters;
    if (hasSettledBaseline) {
        reportInOut.minimumDropBelowSettledMeters = std::min(
            reportInOut.minimumDropBelowSettledMeters, feetElevationMeters - reportInOut.settledFeetElevationMeters);
        reportInOut.minimumPostSettleRadialVelocityMetersPerSecond = std::min(
            reportInOut.minimumPostSettleRadialVelocityMetersPerSecond, explorer.radialVelocityMetersPerSecond);
    }

    if (collisionField != nullptr && collisionField->isReady()) {
        const glm::dvec3 feetChartMeters{explorer.chartMeters.x, feetElevationMeters, explorer.chartMeters.y};
        const glm::dvec3 fieldPoint = collisionField->transformChartPointToFieldFrame(feetChartMeters, explorer.up,
                                                                                      explorer.east, explorer.south);
        const double minimumValidFieldY = collisionField->originChartMeters.y + joltProbeBubbleBottomSafetyMarginMeters;
        if (fieldPoint.y < minimumValidFieldY) {
            reportInOut.exitedCollisionBubbleBottom = true;
        }
        if (recordSignedDistance && collisionField->containsChartPoint(fieldPoint, 0.0)) {
            const double signedDistanceMeters = collisionField->sampleSignedDistanceMeters(fieldPoint);
            if (!std::isfinite(signedDistanceMeters)) {
                reportInOut.allStatesFinite = false;
                return;
            }
            reportInOut.minimumSignedDistanceMeters =
                std::min(reportInOut.minimumSignedDistanceMeters, signedDistanceMeters);
        }
    }
}

} // namespace

JoltCollisionProbeReport verifyJoltSurfaceGroundingAtStop(render::device::GraphicsDevice& graphicsDevice,
                                                          PresentedFrame& presentedFrame, DesktopScene& scene,
                                                          const ResolvedTourStopPose& pose,
                                                          std::uint32_t viewportWidthPixels,
                                                          std::uint32_t viewportHeightPixels) {
    JoltCollisionProbeReport report{};
    report.minimumFeetElevationMeters = std::numeric_limits<double>::infinity();
    report.minimumSignedDistanceMeters = std::numeric_limits<double>::infinity();
    report.minimumDropBelowSettledMeters = 0.0;
    report.minimumPostSettleRadialVelocityMetersPerSecond = 0.0;

    const auto status = scene.planet.read();
    if (!status.snapshot) {
        report.fallThroughDetected = true;
        report.failureReason = "No committed snapshot available for Jolt collision probe.";
        return report;
    }
    const double planetRadiusMeters = status.snapshot->reference.meanSurfaceRadiusMeters;

    if (auto enterWalkResult = scene.planet.enterLocalSurface(pose.landingDirectionUnit, false, 0.0, pose.yawRadians,
                                                              -0.05, pose.localElapsedSeconds);
        !enterWalkResult) {
        report.fallThroughDetected = true;
        report.failureReason = "Failed entering WALK mode for Jolt probe: " + enterWalkResult.error();
        return report;
    }

    // Wait for the authoritative 288 KiB GPU SDF collision bubble to evaluate and synchronize to PlanetControl.
    std::shared_ptr<const engine::surfaceExplorer::LocalSignedDistanceCollisionField> collisionField{};
    bool bubbleSynchronized = false;
    for (std::uint32_t frameIndex = 0U; frameIndex < joltProbeMaximumBubbleWaitFrames; ++frameIndex) {
        if (!renderCleanSurfaceFrame(graphicsDevice, presentedFrame, scene, viewportWidthPixels,
                                     viewportHeightPixels)) {
            report.fallThroughDetected = true;
            report.failureReason = "Clean surface render failed while preparing GPU SDF Jolt collision bubble.";
            return report;
        }
        SDL_WaitForGPUIdle(graphicsDevice.deviceHandle());
        collisionField = scene.surfaceRenderer.latestCollisionField();
        const auto& surface = scene.planet.surfaceState();
        const double currentFeetElevationMeters = engine::surfaceExplorer::readSurfaceExplorerGroundElevationMeters(
                                                      surface.explorer, planetRadiusMeters, surface.relief.get()) +
                                                  surface.explorer.altitudeMeters;
        const glm::dvec3 currentFeetChartMeters{surface.explorer.chartMeters.x, currentFeetElevationMeters,
                                                surface.explorer.chartMeters.y};
        bubbleSynchronized =
            collisionField != nullptr && collisionField->authoritativeGpuVolumetricField &&
            engine::surfaceExplorer::canUseLocalSignedDistanceCollisionField(
                surface.explorer, surface.relief.get(), collisionField, planetRadiusMeters, currentFeetChartMeters);
        if (bubbleSynchronized && !scene.surfaceRenderer.hasPendingProgressiveChunks()) {
            break;
        }
    }

    if (!bubbleSynchronized || collisionField == nullptr || !collisionField->isReady() ||
        !collisionField->authoritativeGpuVolumetricField) {
        report.volumetricFieldReady = false;
        finalizeJoltProbeReport(report);
        return report;
    }

    report.volumetricFieldReady = true;
    std::uint64_t lastAuditedFieldRevision = collisionField->fieldRevision;
    const auto accumulateBubbleAudit =
        [&](const engine::surfaceExplorer::LocalSignedDistanceCollisionField& field) noexcept {
            const SignedDistanceBubbleAudit bubbleAudit = auditSignedDistanceCollisionBubble(field);
            report.signedDistanceBubbleNotANumberCount += bubbleAudit.notANumberCount;
            report.signedDistanceBubbleInfinityCount += bubbleAudit.infinityCount;
        };
    accumulateBubbleAudit(*collisionField);

    {
        const auto& initialSurface = scene.planet.surfaceState();
        report.initialFeetElevationMeters =
            engine::surfaceExplorer::readSurfaceExplorerGroundElevationMeters(
                initialSurface.explorer, planetRadiusMeters, initialSurface.relief.get()) +
            initialSurface.explorer.altitudeMeters;
    }

    const auto refreshCollisionBubble = [&]() -> bool {
        if (!renderCleanSurfaceFrame(graphicsDevice, presentedFrame, scene, viewportWidthPixels,
                                     viewportHeightPixels)) {
            report.fallThroughDetected = true;
            report.failureReason = "Clean surface render failed while refreshing Jolt collision bubble.";
            return false;
        }
        SDL_WaitForGPUIdle(graphicsDevice.deviceHandle());
        if (auto refreshed = scene.surfaceRenderer.latestCollisionField();
            refreshed != nullptr && refreshed->isReady() && refreshed->authoritativeGpuVolumetricField) {
            if (refreshed != collisionField || refreshed->fieldRevision != lastAuditedFieldRevision) {
                accumulateBubbleAudit(*refreshed);
                lastAuditedFieldRevision = refreshed->fieldRevision;
            }
            collisionField = std::move(refreshed);
        }
        return true;
    };

    const auto executeStep = [&](double forwardInput, bool jump, bool recordSignedDistance,
                                 bool hasSettledBaseline) -> bool {
        engine::surfaceExplorer::SurfaceMotion motion{};
        motion.forward = forwardInput;
        motion.jump = jump;
        if (auto motionResult = scene.planet.stepSurfaceMotion(motion, planetTourStepDeltaSeconds); !motionResult) {
            report.fallThroughDetected = true;
            report.failureReason = "stepSurfaceMotion failed: " + motionResult.error();
            return false;
        }
        ++report.executedPhysicsStepCount;
        const auto& currentSurface = scene.planet.surfaceState();
        observeExplorerCollisionStep(currentSurface.explorer, planetRadiusMeters, currentSurface.relief.get(),
                                     collisionField, recordSignedDistance, hasSettledBaseline, report);
        return true;
    };

    // 1. Settle under gravity onto the authoritative 3D Band A SDF surface (allows up to 2.5 s for 2.5D->3D vertical
    //    convergence over sculpted troughs/ridges while verifying clean depenetration after the initial grace ticks).
    std::uint32_t consecutiveGroundedSteps = 0U;
    for (std::uint32_t stepIndex = 0U; stepIndex < joltProbeMaximumSettleStepCount; ++stepIndex) {
        const bool recordSignedDistance = stepIndex >= joltProbeInitialDepenetrationGraceSteps;
        if (!executeStep(0.0, false, recordSignedDistance, false)) {
            return report;
        }
        if (((stepIndex + 1U) % joltProbeWalkRenderRefreshIntervalSteps == 0U) && !refreshCollisionBubble()) {
            return report;
        }
        const auto& explorer = scene.planet.surfaceState().explorer;
        if (explorer.grounded && std::abs(explorer.radialVelocityMetersPerSecond) <=
                                     joltProbeMaximumAllowedSettledVerticalSpeedMetersPerSecond) {
            ++consecutiveGroundedSteps;
            if (consecutiveGroundedSteps >= joltProbeSettleConfirmGroundedSteps) {
                break;
            }
        } else {
            consecutiveGroundedSteps = 0U;
        }
    }
    report.settledGroundedBeforeJump = consecutiveGroundedSteps >= joltProbeSettleConfirmGroundedSteps;
    report.settledFeetElevationMeters = report.finalFeetElevationMeters;

    // 2. Dynamic jump-in-place & gravity free-fall landing catch against JPH::MeshShape.
    for (std::uint32_t stepIndex = 0U; stepIndex < joltProbeJumpLandingStepCount; ++stepIndex) {
        if (!executeStep(0.0, stepIndex == 0U, true, report.settledGroundedBeforeJump)) {
            return report;
        }
    }

    // 3. Gentle forward micro-walk with live GPU SDF bubble refresh + post-walk gravity settle.
    for (std::uint32_t stepIndex = 0U; stepIndex < joltProbeMicroWalkStepCount; ++stepIndex) {
        if (!executeStep(0.5, false, true, report.settledGroundedBeforeJump)) {
            return report;
        }
        if (((stepIndex + 1U) % joltProbeWalkRenderRefreshIntervalSteps == 0U) && !refreshCollisionBubble()) {
            return report;
        }
    }
    for (std::uint32_t stepIndex = 0U; stepIndex < joltProbePostWalkSettleStepCount; ++stepIndex) {
        if (!executeStep(0.0, false, true, report.settledGroundedBeforeJump)) {
            return report;
        }
    }

    const auto& finalExplorer = scene.planet.surfaceState().explorer;
    report.endedGrounded = finalExplorer.grounded && std::abs(finalExplorer.radialVelocityMetersPerSecond) <=
                                                         joltProbeMaximumAllowedSettledVerticalSpeedMetersPerSecond;
    finalizeJoltProbeReport(report);
    return report;
}

} // namespace derivean::application::planetTour
