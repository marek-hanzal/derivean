#pragma once

#include "surface-acoustics/constant/AcousticPropagationConstants.hpp"
#include "surface-acoustics/schema/AcousticEarlyReflectionTap.hpp"

#include <array>
#include <cstdint>

namespace derivean::engine::surfaceAcoustics {

// Complete real-time 3D acoustic environment snapshot produced by 16-32 ray signed-distance tracing (#809).
struct AcousticEnvironmentSnapshot {
    double speedOfSoundMetersPerSecond = standardSeaLevelSpeedOfSoundMetersPerSecond;
    double atmosphericAcousticTransmissionGain = 1.0;
    double enclosureFraction = 0.0;
    double skyEscapeFraction = 1.0;
    double upperHemisphereEnclosureFraction = 0.0;
    double opposingWallChordFraction = 0.0;
    double meanFreePathMeters = 0.0;
    double minimumWallDistanceMeters = defaultAcousticRayMaximumDistanceMeters;
    double meanSurfaceLowFrequencyAbsorptionFraction = 0.08;
    double meanSurfaceHighFrequencyAbsorptionFraction = 0.16;
    double effectiveAreaLowFrequencyAbsorptionFraction = 1.0;
    double effectiveAreaHighFrequencyAbsorptionFraction = 1.0;
    double lowFrequencyReverberationTimeSeconds = minimumAcousticReverberationTimeSeconds;
    double highFrequencyReverberationTimeSeconds = minimumAcousticReverberationTimeSeconds;
    double preDelaySeconds = 0.004;
    double earlyReflectionEnergyGain = 0.0;
    double lateReverbWetGain = 0.0;
    std::uint32_t tracedRayCount = 0U;
    std::uint32_t hitRayCount = 0U;
    std::uint32_t activeEarlyReflectionCount = 0U;
    std::array<AcousticEarlyReflectionTap, maximumAcousticEarlyReflectionTaps> earlyReflections{};
};

} // namespace derivean::engine::surfaceAcoustics
