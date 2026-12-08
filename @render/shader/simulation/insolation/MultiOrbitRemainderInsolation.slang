#pragma once

#include "simulation/insolation/SolarAngles.slang"
#include "simulation/math/AccurateSinc.slang"

// Average a contiguous range of samples over the full orbit count. The finite cosine
// progression sums to count * cos(midpoint) * sinc(count * step / 2) / sinc(step / 2).
// Using sinc keeps the limit continuous when adjacent orbits barely change hour angle.
float accumulateSunlitOrbitSamplesGpu(
    float firstHourAngleRadians,
    float hourAnglePerOrbitRadians,
    float fullOrbitCount,
    float firstSample,
    float endSample,
    float verticalProjection,
    float horizontalProjection
) {
    const float sampleCount = endSample - firstSample;
    if (sampleCount <= 0.0) {
        return 0.0;
    }
    const float midpoint = firstSample + 0.5 * (sampleCount - 1.0);
    const float midpointHourAngleRadians = firstHourAngleRadians + midpoint * hourAnglePerOrbitRadians;
    const float halfSampleSweepRadians = 0.5 * sampleCount * hourAnglePerOrbitRadians;
    // A single sample can cover an orbit with almost a full turn of hour-angle travel.
    // Its cosine is exact without dividing two values close to sinc(pi) = 0.
    const float arcFactor = sampleCount == 1.0 ? 1.0
        : computeAccurateSincGpu(halfSampleSweepRadians) / computeAccurateSincGpu(0.5 * hourAnglePerOrbitRadians);
    const float meanCosine = cos(midpointHourAngleRadians) * arcFactor;
    return (sampleCount / fullOrbitCount) * max(0.0, verticalProjection + horizontalProjection * meanCosine);
}

float averageOrbitSamplesAtDeclinationGpu(
    float firstHourAngleRadians,
    float hourAnglePerOrbitRadians,
    float fullOrbitCount,
    float verticalProjection,
    float horizontalProjection
) {
    if (hourAnglePerOrbitRadians <= 0.0) {
        return max(0.0, verticalProjection + horizontalProjection * cos(firstHourAngleRadians));
    }
    const float sunsetHourAngleRadians = computeSunsetHourAngleGpu(verticalProjection, horizontalProjection);
    if (sunsetHourAngleRadians <= 0.0) {
        return 0.0;
    }
    if (sunsetHourAngleRadians >= kPi) {
        return accumulateSunlitOrbitSamplesGpu(
            firstHourAngleRadians, hourAnglePerOrbitRadians, fullOrbitCount,
            0.0, fullOrbitCount, verticalProjection, horizontalProjection
        );
    }

    // The first sample is at or after -pi, and the partial day's sweep ends by 3*pi.
    // Its only possible daylight windows center on 0 and 2*pi. Boundary samples have zero dose.
    float meanProjection = 0.0;
    for (int windowIndex = 0; windowIndex < 2; ++windowIndex) {
        const float windowCenterRadians = float(windowIndex) * kTwoPi;
        const float centerOffsetRadians = windowCenterRadians - firstHourAngleRadians;
        const float firstSample = clamp(
            ceil((centerOffsetRadians - sunsetHourAngleRadians) / hourAnglePerOrbitRadians), 0.0, fullOrbitCount
        );
        const float endSample = clamp(
            ceil((centerOffsetRadians + sunsetHourAngleRadians) / hourAnglePerOrbitRadians), 0.0, fullOrbitCount
        );
        meanProjection += accumulateSunlitOrbitSamplesGpu(
            firstHourAngleRadians, hourAnglePerOrbitRadians, fullOrbitCount,
            firstSample, endSample, verticalProjection, horizontalProjection
        );
    }
    return meanProjection;
}

// Midpoints of one complete orbit sample the declination of all complete orbits.
// The declination repeats, but each sample retains its actual phase within the hour-angle sweep.
float averageCompleteOrbitsOfSolarRemainderGpu(
    float startHourAngleRadians,
    float completeOrbitHourAngleSweepRadians,
    float latitudeSine,
    float latitudeCosine,
    float sineAxialObliquity,
    float startLongitudeRadians,
    float fullOrbitCount,
    int panelCount
) {
    const float hourAnglePerOrbitRadians = completeOrbitHourAngleSweepRadians / fullOrbitCount;
    float projectionSum = 0.0;
    for (int panelIndex = 0; panelIndex < panelCount; ++panelIndex) {
        const float orbitFraction = (float(panelIndex) + 0.5) / float(panelCount);
        const float sineDeclination = clamp(
            sineAxialObliquity * sin(startLongitudeRadians + orbitFraction * kTwoPi), -1.0, 1.0
        );
        const float cosineDeclination = sqrt(max(0.0, 1.0 - sineDeclination * sineDeclination));
        projectionSum += averageOrbitSamplesAtDeclinationGpu(
            startHourAngleRadians + orbitFraction * hourAnglePerOrbitRadians,
            hourAnglePerOrbitRadians, fullOrbitCount, latitudeSine * sineDeclination, latitudeCosine * cosineDeclination
        );
    }
    return projectionSum / float(panelCount);
}
