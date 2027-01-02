#include "surface-acoustics/fn/EvaluateAcousticDoppler.hpp"

#include "surface-acoustics/constant/AcousticPropagationConstants.hpp"
#include "surface-acoustics/fn/EvaluateAcousticSurfaceProperties.hpp"

#include <algorithm>
#include <cmath>
#include <glm/geometric.hpp>

namespace derivean::engine::surfaceAcoustics {

AcousticDopplerSample evaluateAcousticDoppler(
    glm::dvec3 sourcePositionChartMeters, glm::dvec3 sourceVelocityChartMetersPerSecond,
    glm::dvec3 listenerPositionChartMeters, glm::dvec3 listenerVelocityChartMetersPerSecond,
    glm::dvec3 listenerRightChartUnit, glm::dvec3 mediumWindVelocityChartMetersPerSecond,
    double speedOfSoundMetersPerSecond, double atmosphericPressureScale, double referenceDistanceMeters) noexcept {
    AcousticDopplerSample sample{};
    const double safeSpeedOfSound = (std::isfinite(speedOfSoundMetersPerSecond) && speedOfSoundMetersPerSecond > 1.0)
                                        ? std::clamp(speedOfSoundMetersPerSecond, minimumSpeedOfSoundMetersPerSecond,
                                                     maximumSpeedOfSoundMetersPerSecond)
                                        : standardSeaLevelSpeedOfSoundMetersPerSecond;
    const double safeReferenceDistanceMeters =
        (std::isfinite(referenceDistanceMeters) && referenceDistanceMeters > 0.05) ? referenceDistanceMeters : 1.5;

    const glm::dvec3 sourceToListener = listenerPositionChartMeters - sourcePositionChartMeters;
    const double distanceMeters = glm::length(sourceToListener);
    sample.distanceMeters = std::isfinite(distanceMeters) ? distanceMeters : 0.0;
    sample.propagationDelaySeconds = sample.distanceMeters / safeSpeedOfSound;

    const double highFrequencyAbsorptionPerMeter = computeAtmosphericIntensityAbsorptionPerMeter(
        atmosphericIntensityAbsorptionHighFrequencyPerMeter, atmosphericPressureScale);
    sample.highFrequencyAirTransmissionGain =
        computeAirAmplitudeTransmission(sample.distanceMeters, highFrequencyAbsorptionPerMeter);

    const double atmosphericGain = computeAtmosphericAcousticTransmissionGain(atmosphericPressureScale);
    sample.distanceAttenuationGain =
        atmosphericGain * (safeReferenceDistanceMeters / (safeReferenceDistanceMeters + sample.distanceMeters));

    if (!std::isfinite(distanceMeters) || distanceMeters <= 1.0e-5) {
        return sample;
    }

    const glm::dvec3 propagationUnit = sourceToListener / distanceMeters;
    const double windAlongPropagationMetersPerSecond =
        glm::dot(mediumWindVelocityChartMetersPerSecond, propagationUnit);
    const double effectivePropagationSpeedMetersPerSecond =
        std::max(safeSpeedOfSound + windAlongPropagationMetersPerSecond, safeSpeedOfSound * 0.1);
    sample.propagationDelaySeconds = distanceMeters / effectivePropagationSpeedMetersPerSecond;
    const glm::dvec3 sourceRelativeVelocity =
        sourceVelocityChartMetersPerSecond - mediumWindVelocityChartMetersPerSecond;
    const glm::dvec3 listenerRelativeVelocity =
        listenerVelocityChartMetersPerSecond - mediumWindVelocityChartMetersPerSecond;

    // Positive radialSourceVelocity means the source moves toward the listener along the wave propagation direction;
    // positive radialListenerVelocity means the listener recedes from the source along the propagation direction.
    const double radialSourceVelocity = glm::dot(sourceRelativeVelocity, propagationUnit);
    const double radialListenerVelocity = glm::dot(listenerRelativeVelocity, propagationUnit);
    sample.radialSourceVelocityMetersPerSecond = radialSourceVelocity;
    sample.radialListenerVelocityMetersPerSecond = radialListenerVelocity;
    sample.sourceMachNumber = glm::length(sourceRelativeVelocity) / safeSpeedOfSound;

    const double minimumDenominatorSpeed = safeSpeedOfSound * dopplerSingularityMachMargin;
    const double numeratorSpeed = safeSpeedOfSound - radialListenerVelocity;
    const double denominatorSpeed = safeSpeedOfSound - radialSourceVelocity;

    if (denominatorSpeed <= minimumDenominatorSpeed) {
        sample.supersonicApproach = true;
        sample.unclampedFrequencyRatio = maximumDopplerPitchRatio;
        sample.clampedFrequencyRatio = maximumDopplerPitchRatio;
    } else if (numeratorSpeed <= 0.0) {
        sample.unclampedFrequencyRatio = 0.0;
        sample.clampedFrequencyRatio = minimumDopplerPitchRatio;
    } else {
        const double rawRatio = numeratorSpeed / denominatorSpeed;
        sample.unclampedFrequencyRatio = rawRatio;
        sample.clampedFrequencyRatio = std::clamp(rawRatio, minimumDopplerPitchRatio, maximumDopplerPitchRatio);
    }

    const double rightLength = glm::length(listenerRightChartUnit);
    if (std::isfinite(rightLength) && rightLength > 1.0e-6) {
        const glm::dvec3 directionToSourceUnit = -propagationUnit;
        sample.stereoPan = std::clamp(glm::dot(directionToSourceUnit, listenerRightChartUnit / rightLength), -1.0, 1.0);
    }
    return sample;
}

} // namespace derivean::engine::surfaceAcoustics
