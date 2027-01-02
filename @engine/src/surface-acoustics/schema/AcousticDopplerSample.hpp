#pragma once

namespace derivean::engine::surfaceAcoustics {

// Classical physical Doppler frequency shift, propagation delay, attenuation, and Mach-cone state for a moving source
// or moving listener in a moving atmospheric medium (#809).
struct AcousticDopplerSample {
    double distanceMeters = 0.0;
    double propagationDelaySeconds = 0.0;
    double radialSourceVelocityMetersPerSecond = 0.0;
    double radialListenerVelocityMetersPerSecond = 0.0;
    double unclampedFrequencyRatio = 1.0;
    double clampedFrequencyRatio = 1.0;
    double sourceMachNumber = 0.0;
    double distanceAttenuationGain = 1.0;
    double highFrequencyAirTransmissionGain = 1.0;
    double stereoPan = 0.0;
    bool supersonicApproach = false;
};

} // namespace derivean::engine::surfaceAcoustics
