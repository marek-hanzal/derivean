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

// Computes deterministic Newtonian parabolic trajectories (t_flight = 2 * v_y / g, v' = e * v) for sub-resolution
// mineral fragments and boulder settle contacts given actual planetary surface gravity and substrate properties.
// Returns the number of scheduled events written into outputEvents (sorted in ascending arrivalTimeOffsetSeconds).
[[nodiscard]] inline std::size_t generateBallisticSubDebrisImpactSchedule(
    const SolidImpactEvent& primaryImpactEvent, double surfaceGravityMetersPerSecondSquared,
    std::span<ScheduledSolidImpactEvent> outputEvents) noexcept {
    if (outputEvents.empty() || primaryImpactEvent.isFootstepContact ||
        !std::isfinite(primaryImpactEvent.impactImpulseNewtonSeconds) ||
        !(primaryImpactEvent.impactImpulseNewtonSeconds > 0.0) ||
        !std::isfinite(primaryImpactEvent.objectMassKilograms) || !(primaryImpactEvent.objectMassKilograms >= 2.0)) {
        return 0U;
    }
    if (std::isfinite(surfaceGravityMetersPerSecondSquared) && surfaceGravityMetersPerSecondSquared <= 0.0) {
        return 0U;
    }
    const double safeGravity = std::isfinite(surfaceGravityMetersPerSecondSquared)
                                   ? std::clamp(surfaceGravityMetersPerSecondSquared, 0.05, 100.0)
                                   : 9.81;

    const double porosity = std::isfinite(primaryImpactEvent.porosityFraction)
                                ? std::clamp(primaryImpactEvent.porosityFraction, 0.0, 0.95)
                                : 0.10;
    const double moisture = std::isfinite(primaryImpactEvent.moistureFraction)
                                ? std::clamp(primaryImpactEvent.moistureFraction, 0.0, 1.0)
                                : 0.0;
    const double safeYieldStrength = std::isfinite(primaryImpactEvent.yieldStrengthPascals)
                                         ? std::clamp(primaryImpactEvent.yieldStrengthPascals, 1.0e4, 1.0e9)
                                         : 5.0e7;
    const double safePrimaryPan =
        std::isfinite(primaryImpactEvent.stereoPan) ? std::clamp(primaryImpactEvent.stereoPan, -1.0, 1.0) : 0.0;
    const double safePrimaryRadius = std::isfinite(primaryImpactEvent.objectRadiusMeters)
                                         ? std::clamp(primaryImpactEvent.objectRadiusMeters, 0.012, 6.0)
                                         : 0.30;

    const double stiffnessIndex = std::clamp((std::log10(safeYieldStrength) - 4.0) / 5.0, 0.0, 1.0);
    const double compactnessIndex = std::clamp((1.0 - porosity) * (0.45 + 0.55 * stiffnessIndex), 0.0, 1.0);
    const double restitution = std::clamp(0.10 + 0.40 * compactnessIndex * (1.0 - 0.35 * moisture), 0.08, 0.52);

    AudioNoiseGeneratorState generatorState{};
    generatorState.randomState = primaryImpactEvent.eventSeed * 0xBF58476D1CE4E5B9ULL + 0x94D049BB133111EBULL;

    std::size_t emittedCount = 0U;
    std::uint64_t nextSeed = primaryImpactEvent.eventSeed ^ 0x42414C4C495354ULL;

    // 1. Secondary heavy body settle/rebound thud when a massive compact solid tips onto its face.
    if (primaryImpactEvent.objectMassKilograms >= 10.0 && compactnessIndex > 0.30 &&
        emittedCount < outputEvents.size()) {
        const double settleVerticalSpeed = 1.35 + 0.55 * nextUniformRandomUnit(generatorState);
        const double settleFlightSeconds = (2.0 * settleVerticalSpeed) / safeGravity;
        SolidImpactEvent settleEvent = primaryImpactEvent;
        settleEvent.impactImpulseNewtonSeconds = primaryImpactEvent.impactImpulseNewtonSeconds * 0.22;
        settleEvent.objectMassKilograms = primaryImpactEvent.objectMassKilograms * 0.55;
        settleEvent.objectRadiusMeters = safePrimaryRadius * 0.85;
        settleEvent.porosityFraction = porosity;
        settleEvent.moistureFraction = moisture;
        settleEvent.yieldStrengthPascals = safeYieldStrength;
        settleEvent.stereoPan =
            std::clamp(safePrimaryPan + (nextUniformRandomUnit(generatorState) - 0.5) * 0.18, -1.0, 1.0);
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
            primaryImpactEvent.impactImpulseNewtonSeconds * (0.018 + 0.026 * nextUniformRandomUnit(generatorState));
        const double chipPan =
            std::clamp(safePrimaryPan + (nextUniformRandomUnit(generatorState) * 2.0 - 1.0) * 0.55, -1.0, 1.0);
        const std::uint32_t maximumBounces = chipRestitution > 0.28 ? (2U + (fragmentIndex & 1U)) : 1U;

        double cumulativeTimeSeconds = 0.0;
        for (std::uint32_t bounceIndex = 0U; bounceIndex <= maximumBounces && emittedCount < outputEvents.size();
             ++bounceIndex) {
            const double legFlightSeconds = (2.0 * verticalSpeed) / safeGravity;
            if (!(legFlightSeconds >= 0.025) || !(chipImpulse >= 0.08)) {
                break;
            }
            cumulativeTimeSeconds += legFlightSeconds;
            SolidImpactEvent chipEvent = primaryImpactEvent;
            chipEvent.impactImpulseNewtonSeconds = chipImpulse;
            chipEvent.objectMassKilograms = chipMass;
            chipEvent.objectRadiusMeters = chipRadius;
            chipEvent.porosityFraction = porosity;
            chipEvent.moistureFraction = moisture;
            chipEvent.yieldStrengthPascals = safeYieldStrength;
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

} // namespace derivean::engine::proceduralAudio
