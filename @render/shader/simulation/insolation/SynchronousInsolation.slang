#pragma once

#include "simulation/insolation/PartialRotationInsolation.slang"
#include "simulation/insolation/SolarAngles.slang"

float computeStaticHourAngleCosineZenithGpu(
    float latitudeSine,
    float latitudeCosine,
    float hourAngleCosine,
    float sineAxialObliquity,
    float longitudeRadians
) {
    const float sineDeclination = clamp(sineAxialObliquity * sin(longitudeRadians), -1.0, 1.0);
    const float cosineDeclination = sqrt(max(0.0, 1.0 - sineDeclination * sineDeclination));
    return max(0.0, latitudeSine * sineDeclination + latitudeCosine * cosineDeclination * hourAngleCosine);
}

float integrateStaticHourAngleOverLongitudeIntervalGpu(
    float latitudeSine,
    float latitudeCosine,
    float hourAngleCosine,
    float sineAxialObliquity,
    float startLongitudeRadians,
    float longitudeSpanRadians
) {
    if (longitudeSpanRadians <= 0.0) {
        return computeStaticHourAngleCosineZenithGpu(
            latitudeSine, latitudeCosine, hourAngleCosine, sineAxialObliquity, startLongitudeRadians
        );
    }

    // Whole orbits start at any phase and share the mean over [-pi/2, pi/2] because sin(pi - longitude) = sin(longitude).
    // Only the leftover longitude depends on the start phase. Its weight also avoids multiplying by a huge orbit count.
    const bool hasCompleteOrbit = longitudeSpanRadians >= kTwoPi;
    const float remainderSpanRadians = hasCompleteOrbit ? fmod(longitudeSpanRadians, kTwoPi) : longitudeSpanRadians;
    const float remainderFraction = remainderSpanRadians / longitudeSpanRadians;
    const int passCount = (hasCompleteOrbit && remainderSpanRadians > 0.0) ? 2 : 1;
    float meanCosineZenith = 0.0;
    for (int passIndex = 0; passIndex < passCount; ++passIndex) {
        const bool integrateWholeOrbits = hasCompleteOrbit && passIndex == 0;
        const float passStartRadians = integrateWholeOrbits ? (-0.5 * kPi) : startLongitudeRadians;
        const float passSpanRadians = integrateWholeOrbits ? kPi : remainderSpanRadians;
        const float passWeight = integrateWholeOrbits ? (1.0 - remainderFraction) : remainderFraction;
        const int panelCount = max(4, int(ceil(passSpanRadians / kMaximumRemainderPanelRadians)));
        const float panelWidthRadians = passSpanRadians / float(panelCount);
        float cosineZenithSum = 0.0;
        for (int panelIndex = 0; panelIndex < panelCount; ++panelIndex) {
            const float panelMidpointRadians = passStartRadians + (float(panelIndex) + 0.5) * panelWidthRadians;
            cosineZenithSum += computeStaticHourAngleCosineZenithGpu(
                latitudeSine, latitudeCosine, hourAngleCosine, sineAxialObliquity, panelMidpointRadians
            );
        }
        meanCosineZenith += passWeight * (cosineZenithSum / float(panelCount));
    }
    return meanCosineZenith;
}
