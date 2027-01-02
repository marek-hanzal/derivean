#pragma once

#include <cstdint>

namespace derivean::engine::proceduralAudio {

// Physical impulse descriptor for modal solid impact and surface contact synthesis (van den Doel et al. 2001).
struct SolidImpactEvent {
    double impactImpulseNewtonSeconds = 12.0;
    double objectMassKilograms = 5.0;
    double objectRadiusMeters = 0.25;
    double densityKilogramsPerCubicMeter = 2'700.0;
    double yieldStrengthPascals = 9.0e7;
    double porosityFraction = 0.08;
    double moistureFraction = 0.0;
    double shallowFluidDepthMeters = 0.0;
    double distanceMeters = 3.0;
    double stereoPan = 0.0;
    double dopplerPitchRatio = 1.0;
    bool isFootstepContact = false;
    std::uint64_t eventSeed = 1U;
};

} // namespace derivean::engine::proceduralAudio
