// Cohesive decoupled Newtonian impact-kinematics scheduler (#721): parabolic sub-debris trajectories and rigid-body
// multi-bounce + angular facet-wobble settling schedules parameterized by planetary gravity (264 lines).
#pragma once

#include "procedural-audio/fn/AudioSignalPrimitives.hpp"
#include "procedural-audio/schema/ScheduledSolidImpactEvent.hpp"
#include "procedural-audio/schema/SolidImpactEvent.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <span>

namespace derivean::engine::proceduralAudio {
namespace detail {

[[nodiscard]] inline double clampFiniteImpactField(double value, double fallbackValue, double minimumValue,
                                                   double maximumValue) noexcept {
    return std::isfinite(value) ? std::clamp(value, minimumValue, maximumValue) : fallbackValue;
}

[[nodiscard]] inline double sanitizePlanetaryGravityMetersPerSecondSquared(
    double surfaceGravityMetersPerSecondSquared) noexcept {
    if (std::isfinite(surfaceGravityMetersPerSecondSquared) && surfaceGravityMetersPerSecondSquared <= 0.0) {
        return 0.0;
    }
    return std::isfinite(surfaceGravityMetersPerSecondSquared)
               ? std::clamp(surfaceGravityMetersPerSecondSquared, 0.05, 100.0)
               : 9.81;
}

[[nodiscard]] inline double computeImpactCompactnessIndex(double porosityFraction,
                                                          double yieldStrengthPascals) noexcept {
    const double stiffnessIndex = std::clamp((std::log10(yieldStrengthPascals) - 4.0) / 5.0, 0.0, 1.0);
    return std::clamp((1.0 - porosityFraction) * (0.45 + 0.55 * stiffnessIndex), 0.0, 1.0);
}

[[nodiscard]] inline SolidImpactEvent buildSanitizedPrimaryImpactTemplate(const SolidImpactEvent& rawEvent,
                                                                          double fallbackRadiusMeters) noexcept {
    SolidImpactEvent sanitized = rawEvent;
    sanitized.objectMassKilograms = std::clamp(rawEvent.objectMassKilograms, 0.03, 5'000.0);
    sanitized.objectRadiusMeters =
        clampFiniteImpactField(rawEvent.objectRadiusMeters, fallbackRadiusMeters, 0.012, 6.0);
    sanitized.porosityFraction = clampFiniteImpactField(rawEvent.porosityFraction, 0.10, 0.0, 0.95);
    sanitized.moistureFraction = clampFiniteImpactField(rawEvent.moistureFraction, 0.0, 0.0, 1.0);
    sanitized.yieldStrengthPascals = clampFiniteImpactField(rawEvent.yieldStrengthPascals, 5.0e7, 1.0e4, 1.0e9);
    sanitized.distanceMeters = clampFiniteImpactField(rawEvent.distanceMeters, 3.0, 0.35, 1.0e5);
    sanitized.stereoPan = clampFiniteImpactField(rawEvent.stereoPan, 0.0, -1.0, 1.0);
    return sanitized;
}

[[nodiscard]] inline bool isValidPrimaryImpactForScheduling(const SolidImpactEvent& primaryImpactEvent,
                                                            double minimumMassKilograms, double safeGravity,
                                                            std::size_t outputCapacity) noexcept {
    return outputCapacity > 0U && !primaryImpactEvent.isFootstepContact && safeGravity > 0.0 &&
           std::isfinite(primaryImpactEvent.impactImpulseNewtonSeconds) &&
           primaryImpactEvent.impactImpulseNewtonSeconds > 0.0 &&
           std::isfinite(primaryImpactEvent.objectMassKilograms) &&
           primaryImpactEvent.objectMassKilograms >= minimumMassKilograms;
}

} // namespace detail

// Computes deterministic Newtonian parabolic trajectories (t_flight = 2 * v_y / g, v' = e * v) for sub-resolution
// mineral fragments and boulder settle contacts given actual planetary surface gravity and substrate properties.
// Returns the number of scheduled events written into outputEvents (sorted in ascending arrivalTimeOffsetSeconds).
[[nodiscard]] inline std::size_t generateBallisticSubDebrisImpactSchedule(
    const SolidImpactEvent& primaryImpactEvent, double surfaceGravityMetersPerSecondSquared,
    std::span<ScheduledSolidImpactEvent> outputEvents) noexcept {
    const double safeGravity =
        detail::sanitizePlanetaryGravityMetersPerSecondSquared(surfaceGravityMetersPerSecondSquared);
    if (!detail::isValidPrimaryImpactForScheduling(primaryImpactEvent, 2.0, safeGravity, outputEvents.size())) {
        return 0U;
    }

    const SolidImpactEvent sanitizedPrimary = detail::buildSanitizedPrimaryImpactTemplate(primaryImpactEvent, 0.30);
    const double compactnessIndex =
        detail::computeImpactCompactnessIndex(sanitizedPrimary.porosityFraction, sanitizedPrimary.yieldStrengthPascals);
    const double restitution =
        std::clamp(0.10 + 0.40 * compactnessIndex * (1.0 - 0.35 * sanitizedPrimary.moistureFraction), 0.08, 0.52);

    AudioNoiseGeneratorState generatorState{};
    generatorState.randomState = primaryImpactEvent.eventSeed * 0xBF58476D1CE4E5B9ULL + 0x94D049BB133111EBULL;

    std::size_t emittedCount = 0U;
    std::uint64_t nextSeed = primaryImpactEvent.eventSeed ^ 0x42414C4C495354ULL;

    // 1. Secondary heavy body settle/rebound thud when a massive compact solid tips onto its face.
    if (sanitizedPrimary.objectMassKilograms >= 10.0 && compactnessIndex > 0.30 && emittedCount < outputEvents.size()) {
        const double settleVerticalSpeed = 1.35 + 0.55 * nextUniformRandomUnit(generatorState);
        const double settleFlightSeconds = (2.0 * settleVerticalSpeed) / safeGravity;
        SolidImpactEvent settleEvent = sanitizedPrimary;
        settleEvent.impactImpulseNewtonSeconds = sanitizedPrimary.impactImpulseNewtonSeconds * 0.22;
        settleEvent.objectMassKilograms = sanitizedPrimary.objectMassKilograms * 0.55;
        settleEvent.objectRadiusMeters = sanitizedPrimary.objectRadiusMeters * 0.85;
        settleEvent.stereoPan =
            std::clamp(sanitizedPrimary.stereoPan + (nextUniformRandomUnit(generatorState) - 0.5) * 0.18, -1.0, 1.0);
        settleEvent.eventSeed = ++nextSeed;
        outputEvents[emittedCount++] = ScheduledSolidImpactEvent{
            .arrivalTimeOffsetSeconds = settleFlightSeconds,
            .impactEvent = settleEvent,
        };
    }

    // 2. Discrete ejected sub-resolution mineral chips arcing upward and bouncing with restitution decay.
    const std::uint32_t fragmentCount =
        compactnessIndex > 0.25 ? static_cast<std::uint32_t>(2.0 + 4.0 * compactnessIndex) : 1U;
    for (std::uint32_t fragmentIndex = 0U; fragmentIndex < fragmentCount && emittedCount < outputEvents.size();
         ++fragmentIndex) {
        const double normalizedSlot =
            (static_cast<double>(fragmentIndex) + 0.25 + 0.65 * nextUniformRandomUnit(generatorState)) /
            static_cast<double>(fragmentCount);
        double verticalSpeed = 1.45 + 2.90 * normalizedSlot;
        const double chipRadius = 0.022 + 0.038 * nextUniformRandomUnit(generatorState);
        const double chipMass = 0.08 + 0.35 * (chipRadius / 0.06);
        const double chipRestitution =
            std::clamp(restitution * (0.85 + 0.30 * nextUniformRandomUnit(generatorState)), 0.10, 0.54);
        double chipImpulse =
            sanitizedPrimary.impactImpulseNewtonSeconds * (0.018 + 0.026 * nextUniformRandomUnit(generatorState));
        const double chipPan = std::clamp(
            sanitizedPrimary.stereoPan + (nextUniformRandomUnit(generatorState) * 2.0 - 1.0) * 0.55, -1.0, 1.0);
        const std::uint32_t maximumBounces = chipRestitution > 0.28 ? (2U + (fragmentIndex & 1U)) : 1U;

        double cumulativeTimeSeconds = 0.0;
        for (std::uint32_t bounceIndex = 0U; bounceIndex <= maximumBounces && emittedCount < outputEvents.size();
             ++bounceIndex) {
            const double legFlightSeconds = (2.0 * verticalSpeed) / safeGravity;
            if (!(legFlightSeconds >= 0.025) || !(chipImpulse >= 0.08)) {
                break;
            }
            cumulativeTimeSeconds += legFlightSeconds;
            SolidImpactEvent chipEvent = sanitizedPrimary;
            chipEvent.impactImpulseNewtonSeconds = chipImpulse;
            chipEvent.objectMassKilograms = chipMass;
            chipEvent.objectRadiusMeters = chipRadius;
            chipEvent.stereoPan = chipPan;
            chipEvent.eventSeed = ++nextSeed;
            outputEvents[emittedCount++] = ScheduledSolidImpactEvent{
                .arrivalTimeOffsetSeconds = cumulativeTimeSeconds,
                .impactEvent = chipEvent,
            };
            verticalSpeed *= chipRestitution;
            chipImpulse *= std::pow(chipRestitution, 1.45);
        }
    }

    std::sort(outputEvents.begin(), outputEvents.begin() + static_cast<std::ptrdiff_t>(emittedCount),
              [](const ScheduledSolidImpactEvent& left, const ScheduledSolidImpactEvent& right) noexcept {
                  return left.arrivalTimeOffsetSeconds < right.arrivalTimeOffsetSeconds;
              });
    return emittedCount;
}

// Computes deterministic Newtonian rigid-body bounce flights (t_flight = 2 * v_y / g) followed by angular facet-wobble
// settling contacts (period scaling with sqrt(R / g)) for a single irregular solid striking a substrate under planetary
// gravity. Soft, high-porosity substrates with negligible restitution produce zero rebound events.
[[nodiscard]] inline std::size_t generateRigidBodyBounceAndSettleSchedule(
    const SolidImpactEvent& primaryImpactEvent, double surfaceGravityMetersPerSecondSquared,
    std::span<ScheduledSolidImpactEvent> outputEvents) noexcept {
    const double safeGravity =
        detail::sanitizePlanetaryGravityMetersPerSecondSquared(surfaceGravityMetersPerSecondSquared);
    if (!detail::isValidPrimaryImpactForScheduling(primaryImpactEvent, 0.02, safeGravity, outputEvents.size())) {
        return 0U;
    }

    const SolidImpactEvent sanitizedPrimary = detail::buildSanitizedPrimaryImpactTemplate(primaryImpactEvent, 0.08);
    const double compactnessIndex =
        detail::computeImpactCompactnessIndex(sanitizedPrimary.porosityFraction, sanitizedPrimary.yieldStrengthPascals);
    const double restitution =
        std::clamp(0.06 + 0.48 * compactnessIndex * (1.0 - 0.40 * sanitizedPrimary.moistureFraction), 0.05, 0.56);
    if (restitution < 0.16) {
        return 0U;
    }

    AudioNoiseGeneratorState generatorState{};
    generatorState.randomState = primaryImpactEvent.eventSeed * 0x94D049BB133111EBULL + 0xBF58476D1CE4E5B9ULL;

    const double initialSpeedMetersPerSecond =
        std::clamp(sanitizedPrimary.impactImpulseNewtonSeconds / sanitizedPrimary.objectMassKilograms, 0.45, 22.0);
    // Heavier solids expend more kinetic energy in local contact micro-crushing and rotational drag than small pebbles,
    // yielding 3..4 lively skips + rapid chatter for ~100 g pebbles vs 1..2 heavy bounces ("boom -> bom") for >=2 kg
    // rocks under the same continuous restitution law.
    const double massBounceEfficiency = 1.0 / (1.0 + 0.42 * std::pow(sanitizedPrimary.objectMassKilograms, 0.55));
    const double effectiveRestitution = restitution * massBounceEfficiency;
    double verticalReboundSpeed = std::clamp(initialSpeedMetersPerSecond * effectiveRestitution *
                                                 (0.48 + 0.16 * nextUniformRandomUnit(generatorState)),
                                             0.24, 1.95);
    double runningTimeSeconds = 0.0;
    double runningImpulse = sanitizedPrimary.impactImpulseNewtonSeconds;
    double runningPan = sanitizedPrimary.stereoPan;
    double runningDistance = sanitizedPrimary.distanceMeters;
    const double lateralDriftDirection = sanitizedPrimary.stereoPan <= 0.1 ? 1.0 : -1.0;

    std::size_t emittedCount = 0U;
    std::uint64_t nextSeed = primaryImpactEvent.eventSeed ^ 0x5245424F554E44ULL;

    // 1. Discrete parabolic skips / bounces of the tumbling solid across the ground plane.
    for (std::uint32_t bounceIndex = 0U; bounceIndex < 4U && emittedCount < outputEvents.size(); ++bounceIndex) {
        const double flightSeconds = (2.0 * verticalReboundSpeed) / safeGravity;
        const double bounceSpeedMetersPerSecond = runningImpulse / sanitizedPrimary.objectMassKilograms;
        if (!(flightSeconds >= 0.044) || !(bounceSpeedMetersPerSecond >= 0.28)) {
            break;
        }
        runningTimeSeconds += flightSeconds;
        const double stepRestitution =
            std::clamp(effectiveRestitution * (1.12 + 0.20 * nextUniformRandomUnit(generatorState)), 0.24, 0.58);
        runningImpulse *= (0.32 + 0.28 * stepRestitution);
        runningPan = std::clamp(
            runningPan + lateralDriftDirection * (0.045 + 0.045 * nextUniformRandomUnit(generatorState)), -1.0, 1.0);
        runningDistance += 0.18 + 0.26 * verticalReboundSpeed;

        SolidImpactEvent bounceEvent = sanitizedPrimary;
        bounceEvent.impactImpulseNewtonSeconds = runningImpulse;
        bounceEvent.objectRadiusMeters = std::clamp(
            sanitizedPrimary.objectRadiusMeters * (0.86 + 0.24 * nextUniformRandomUnit(generatorState)), 0.012, 6.0);
        bounceEvent.distanceMeters = runningDistance;
        bounceEvent.stereoPan = runningPan;
        bounceEvent.dopplerPitchRatio = 1.0;
        bounceEvent.eventSeed = ++nextSeed;
        outputEvents[emittedCount++] = ScheduledSolidImpactEvent{
            .arrivalTimeOffsetSeconds = runningTimeSeconds,
            .impactEvent = bounceEvent,
        };
        verticalReboundSpeed *= stepRestitution;
    }

    // 2. Rapid angular facet-wobble contacts as the irregular solid rocks onto a stable face (higher rotational
    // inertia suppresses light multi-tap chatter on heavy rocks while preserving lively pebble settling).
    double wobbleIntervalSeconds =
        std::clamp(0.48 * std::sqrt(sanitizedPrimary.objectRadiusMeters / safeGravity), 0.020, 0.095);
    double wobbleImpulse = std::min(runningImpulse * 0.48, sanitizedPrimary.impactImpulseNewtonSeconds * 0.12);
    const double minimumWobbleSpeedMetersPerSecond = 0.16 + 0.22 * (1.0 - massBounceEfficiency);
    const double wobbleStepDecay = std::clamp(0.56 * massBounceEfficiency, 0.22, 0.52);
    for (std::uint32_t wobbleIndex = 0U; wobbleIndex < 4U && emittedCount < outputEvents.size(); ++wobbleIndex) {
        const double wobbleSpeedMetersPerSecond = wobbleImpulse / sanitizedPrimary.objectMassKilograms;
        if (!(wobbleIntervalSeconds >= 0.010) || !(wobbleSpeedMetersPerSecond >= minimumWobbleSpeedMetersPerSecond)) {
            break;
        }
        runningTimeSeconds += wobbleIntervalSeconds;
        runningPan = std::clamp(runningPan + lateralDriftDirection * 0.012, -1.0, 1.0);
        runningDistance += 0.04;

        SolidImpactEvent wobbleEvent = sanitizedPrimary;
        wobbleEvent.impactImpulseNewtonSeconds = wobbleImpulse;
        wobbleEvent.objectMassKilograms = sanitizedPrimary.objectMassKilograms * 0.65;
        wobbleEvent.objectRadiusMeters = std::clamp(
            sanitizedPrimary.objectRadiusMeters * (0.72 + 0.20 * nextUniformRandomUnit(generatorState)), 0.012, 6.0);
        wobbleEvent.distanceMeters = runningDistance;
        wobbleEvent.stereoPan = runningPan;
        wobbleEvent.dopplerPitchRatio = 1.0;
        wobbleEvent.eventSeed = ++nextSeed;
        outputEvents[emittedCount++] = ScheduledSolidImpactEvent{
            .arrivalTimeOffsetSeconds = runningTimeSeconds,
            .impactEvent = wobbleEvent,
        };
        wobbleIntervalSeconds *= (0.58 + 0.12 * nextUniformRandomUnit(generatorState));
        wobbleImpulse *= wobbleStepDecay;
    }

    return emittedCount;
}

} // namespace derivean::engine::proceduralAudio
