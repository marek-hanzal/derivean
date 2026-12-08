#include "player/locomotion/fn/StepPlayerSwimming.hpp"

#include "material/fn/MaterialCatalog.hpp"
#include "material/type/MaterialIdentifier.hpp"
#include "player/contact/constant/LiquidContactThresholds.hpp"
#include "player/fn/StepPlayerLocomotion.hpp"

#include <algorithm>
#include <cmath>

namespace derivean::engine::player {

namespace {

// Continuous Archimedes buoyancy parameters (Archimedes, On Floating Bodies):
// Avatar mean density 680 kg/m^3 over 1.78 m collision height yields ~0.42 m equilibrium draft in
// ~2900 kg/m^3 silicate magma (+1.20 m eye clearance) and ~1.21 m draft in ~1000 kg/m^3 water (+0.41 m eye clearance).
constexpr float kAvatarReferenceDensityKilogramsPerCubicMeter = 680.0f;
constexpr float kMinimumFluidDensityKilogramsPerCubicMeter = 100.0f;
constexpr float kMaximumFluidDensityKilogramsPerCubicMeter = 25000.0f;
constexpr float kMaximumBuoyancyAccelerationRatio = 2.6f;
constexpr float kCameraSurfaceNearPlaneClearanceMeters = 0.16f;
constexpr float kSwimVerticalSpeedMetersPerSecond = 3.1f;
constexpr float kSwimSprintVerticalSpeedMetersPerSecond = 4.4f;

float resolveFootFluidDensityKilogramsPerCubicMeter(const gpu::GpuSurfaceProbeResult& probe) noexcept {
    const long clampedMaterialSlot = std::clamp(std::lround(probe.footGpuMaterialIndex), 0L, 127L);
    const auto footMaterialIdentifier = simulation::material::decodeGpuMaterialTableIndex(
        static_cast<std::uint32_t>(clampedMaterialSlot)
    );
    const double footTemperatureKelvin =
        (std::isfinite(probe.footTemperatureKelvin) && probe.footTemperatureKelvin > 1.0f)
            ? static_cast<double>(probe.footTemperatureKelvin)
            : ((std::isfinite(probe.temperatureKelvin) && probe.temperatureKelvin > 1.0f)
                   ? static_cast<double>(probe.temperatureKelvin)
                   : 293.15);
    const double densityKilogramsPerCubicMeter =
        simulation::material::computeMaterialDensityKilogramsPerCubicMeter(
            footMaterialIdentifier,
            footTemperatureKelvin
        );
    return std::clamp(
        static_cast<float>(densityKilogramsPerCubicMeter),
        kMinimumFluidDensityKilogramsPerCubicMeter,
        kMaximumFluidDensityKilogramsPerCubicMeter
    );
}

} // namespace

float stepPlayerSwimming(
    PlayerLocomotionState& locomotionState,
    const gpu::GpuSurfaceProbeResult& probe,
    const PlayerLocomotionCommand& command,
    const PlayerMovementFrame& frame,
    float gravity,
    float predictedLiquidSurfaceHeightMeters,
    float sweptSurfaceHeightMeters,
    float solidSupportHeightMeters
) noexcept {
    const auto& [stepDeltaSeconds, forwardDirection, horizontalForwardDirection, rightDirection,
        eyeHeightMeters, groundHeightMeters, startEastMeters, startNorthMeters, feetHeightMeters,
        previousEastAxis, previousNorthAxis, waveRiseLeadMeters] = frame;
    const float fluidDensityKilogramsPerCubicMeter = resolveFootFluidDensityKilogramsPerCubicMeter(probe);
    const float densityRatio =
        fluidDensityKilogramsPerCubicMeter / kAvatarReferenceDensityKilogramsPerCubicMeter;
    const float destinationSubmergeDepthMeters = std::max(0.0f, predictedLiquidSurfaceHeightMeters - feetHeightMeters);
    const float submergedVolumeFraction =
        std::clamp(destinationSubmergeDepthMeters / kAvatarCollisionHeightMeters, 0.0f, 1.0f);
    const float buoyancyAccelerationRatio =
        std::clamp(densityRatio * submergedVolumeFraction, 0.0f, kMaximumBuoyancyAccelerationRatio);
    const float buoyancySpringStiffnessPerSecondSquared =
        gravity * densityRatio / kAvatarCollisionHeightMeters;
    const float verticalDampingPerSecond =
        std::max(3.5f, 1.45f * std::sqrt(std::max(buoyancySpringStiffnessPerSecondSquared, 0.0f)));
    const float waveVerticalVelocityMetersPerSecond =
        std::isfinite(probe.footSurfaceRateMetersPerSecond)
            ? std::clamp(probe.footSurfaceRateMetersPerSecond, -12.0f, 12.0f)
            : 0.0f;

    // Intentional submersion is entered strictly via explicit dive input (C / ascendInput < 0),
    // never by an incoming wave crest momentarily washing above the camera eye (#127 P2 review fix).
    if (command.ascendInput < -0.05f) {
        locomotionState.isIntentionallySubmerged = true;
    }
    const float pitchSwim =
        (locomotionState.isIntentionallySubmerged && command.forwardInput > 0.15f) ? (command.forwardInput * forwardDirection.y) : 0.0f;
    const float verticalInput = std::clamp(command.ascendInput + pitchSwim * 1.15f, -1.0f, 1.0f);
    const bool isIntentionallyDiving =
        (command.ascendInput < -0.05f) || (locomotionState.isIntentionallySubmerged && verticalInput < -0.05f);

    if (command.jumpPressed && destinationSubmergeDepthMeters < 0.75f) {
        locomotionState.verticalVelocityMetersPerSecond =
            std::max(kPlayerSwimStrokeSpeedMetersPerSecond, kPlayerJumpSpeedMetersPerSecond * 0.85f);
        locomotionState.isIntentionallySubmerged = false;
    } else if (std::abs(verticalInput) > 0.05f) {
        const float targetSwimVelocity =
            verticalInput * (command.sprintHeld ? kSwimSprintVerticalSpeedMetersPerSecond : kSwimVerticalSpeedMetersPerSecond);
        locomotionState.verticalVelocityMetersPerSecond +=
            (targetSwimVelocity - locomotionState.verticalVelocityMetersPerSecond) * std::min(1.0f, stepDeltaSeconds * 8.0f);
    } else {
        const float relativeVerticalVelocity =
            locomotionState.verticalVelocityMetersPerSecond - waveVerticalVelocityMetersPerSecond;
        const float netBuoyancyAcceleration =
            (buoyancyAccelerationRatio - 1.0f) * gravity - verticalDampingPerSecond * relativeVerticalVelocity;
        locomotionState.verticalVelocityMetersPerSecond =
            std::clamp(locomotionState.verticalVelocityMetersPerSecond + netBuoyancyAcceleration * stepDeltaSeconds, -12.0f, 12.0f);
    }

    float nextFeetHeightMeters = feetHeightMeters + locomotionState.verticalVelocityMetersPerSecond * stepDeltaSeconds;

    // Restore surface eye clearance whenever the player has NOT intentionally dived with C,
    // even if a wave crest briefly washed above eye level while holding W with downward pitch (#127 P2).
    if (!isIntentionallyDiving && !locomotionState.isIntentionallySubmerged) {
        const float minimumUnintentionalFeetHeightMeters =
            std::max(predictedLiquidSurfaceHeightMeters, sweptSurfaceHeightMeters + waveRiseLeadMeters) +
            kCameraSurfaceNearPlaneClearanceMeters - eyeHeightMeters;
        if (nextFeetHeightMeters < minimumUnintentionalFeetHeightMeters) {
            nextFeetHeightMeters = minimumUnintentionalFeetHeightMeters;
            locomotionState.verticalVelocityMetersPerSecond =
                std::max(0.0f, std::max(locomotionState.verticalVelocityMetersPerSecond, waveVerticalVelocityMetersPerSecond));
        }
    }

    if (locomotionState.isIntentionallySubmerged && command.ascendInput >= -0.05f &&
        (nextFeetHeightMeters + eyeHeightMeters) >= (predictedLiquidSurfaceHeightMeters - 0.05f)) {
        locomotionState.isIntentionallySubmerged = false;
    }

    if (nextFeetHeightMeters <= solidSupportHeightMeters) {
        nextFeetHeightMeters = solidSupportHeightMeters;
        locomotionState.verticalVelocityMetersPerSecond = std::max(0.0f, locomotionState.verticalVelocityMetersPerSecond);
        locomotionState.isGrounded = true;
    } else {
        locomotionState.isGrounded = false;
    }
    return nextFeetHeightMeters;
}

} // namespace derivean::engine::player
