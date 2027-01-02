#pragma once

#include <cstdint>

namespace derivean::engine::proceduralAudio {

// Physical acoustic shock-wave descriptor for atmospheric discharges, thunder, detonations, and bolide airbursts
// (Ribner & Roy 1982).
struct AtmosphericShockWaveEvent {
    double blastEnergyJoules = 2.0e7;
    double propagationDistanceMeters = 250.0;
    double channelLengthMeters = 700.0;
    double atmosphericPressureScale = 1.0;
    double speedOfSoundMetersPerSecond = 343.204;
    double stereoPan = 0.0;
    bool includeSupersonicCrack = true;
    std::uint64_t eventSeed = 1U;
};

} // namespace derivean::engine::proceduralAudio
