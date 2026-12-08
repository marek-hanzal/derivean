#pragma once

#include "simulation/insolation/DailyMeanInsolation.slang"
#include "simulation/insolation/PartialRotationInsolation.slang"
#include "simulation/insolation/SolarAngles.slang"
#include "simulation/insolation/SynchronousInsolation.slang"

// Continuous top-of-atmosphere incident solar flux [W/m^2], with evolving declination and exact polar splits
// (Berger 1978; Abramowitz & Stegun 1964, #79, #80). Reflecting a reverse hour-angle sweep preserves
// the zenith projection at each instant because cos(-H) = cos(H) (NOAA Zenith Geometry, #185).
float computeContinuousArcIncidentSolarFluxGpu(
    float3 unitNormal,
    float4 sunDirectionAndSolarConstant,
    float4 solarArcPhaseParameters,
    float4 solarArcGeometryParameters
) {
    const float solarConstant = sunDirectionAndSolarConstant.w;
    if (solarConstant <= 0.0) {
        return 0.0;
    }
    const float latitudeSine = clamp(unitNormal.y, -1.0, 1.0);
    const float latitudeCosine = sqrt(max(0.0, 1.0 - latitudeSine * latitudeSine));
    const float cellWestLongitudeRadians = (latitudeCosine > 1.0e-6) ? atan2(unitNormal.z, unitNormal.x) : 0.0;
    const float hourAngleDirection = (solarArcPhaseParameters.w < 0.0) ? -1.0 : 1.0;
    const float startHourAngleRadians =
        wrapAngleMinusPiPiGpu(hourAngleDirection * (solarArcPhaseParameters.x - cellWestLongitudeRadians));
    const float fullSolarDayCount = max(0.0, solarArcPhaseParameters.y);
    const float remainderDeltaHourAngleRadians = max(0.0, solarArcPhaseParameters.z);
    const float totalDeltaHourAngleRadians = abs(solarArcPhaseParameters.w);

    const float startOrbitalLongitudeRadians = solarArcGeometryParameters.x;
    const float deltaOrbitalLongitudeRadians = max(0.0, solarArcGeometryParameters.y);
    const float sineAxialObliquity = solarArcGeometryParameters.z;
    const float midpointSineDeclination = solarArcGeometryParameters.w;
    if (abs(deltaOrbitalLongitudeRadians * sineAxialObliquity) <= 1.0e-6) {
        if (totalDeltaHourAngleRadians <= 1.0e-7) {
            const float clampedSineDeclination = clamp(midpointSineDeclination, -1.0, 1.0);
            const float cosineDeclination = sqrt(max(0.0, 1.0 - clampedSineDeclination * clampedSineDeclination));
            return solarConstant * max(
                0.0,
                latitudeSine * clampedSineDeclination +
                    latitudeCosine * cosineDeclination * cos(startHourAngleRadians + 0.5 * totalDeltaHourAngleRadians)
            );
        }
        const float fullDayFraction = (remainderDeltaHourAngleRadians <= 0.0)
            ? 1.0
            : (kTwoPi * fullSolarDayCount / totalDeltaHourAngleRadians);
        const float fullDayContribution = (fullSolarDayCount > 0.0)
            ? (fullDayFraction *
               computeDailyMeanCosineZenithAtDeclinationGpu(latitudeSine, latitudeCosine, midpointSineDeclination))
            : 0.0;
        const float remainderIntegral = integrateSunlitRemainderArcAtDeclinationGpu(
            startHourAngleRadians, remainderDeltaHourAngleRadians, latitudeSine, latitudeCosine, midpointSineDeclination
        );
        return solarConstant * max(0.0, fullDayContribution + remainderIntegral / totalDeltaHourAngleRadians);
    }

    if (totalDeltaHourAngleRadians <= 1.0e-7) {
        const float meanCosineZenith = integrateStaticHourAngleOverLongitudeIntervalGpu(
            latitudeSine,
            latitudeCosine,
            cos(startHourAngleRadians),
            sineAxialObliquity,
            startOrbitalLongitudeRadians,
            deltaOrbitalLongitudeRadians
        );
        return solarConstant * meanCosineZenith;
    }

    const float fullDaysFraction = clamp((kTwoPi * fullSolarDayCount) / totalDeltaHourAngleRadians, 0.0, 1.0);
    const float fullDaysLongitudeSpanRadians = deltaOrbitalLongitudeRadians * fullDaysFraction;
    const float fullDaysEndLongitudeRadians = startOrbitalLongitudeRadians + fullDaysLongitudeSpanRadians;
    const float fullDayContribution =
        (fullSolarDayCount > 0.0 && fullDaysEndLongitudeRadians > startOrbitalLongitudeRadians)
            ? (fullDaysFraction * integrateDailyMeanCosineZenithOverLongitudeIntervalGpu(
                                      latitudeSine,
                                      latitudeCosine,
                                      sineAxialObliquity,
                                      startOrbitalLongitudeRadians,
                                      fullDaysEndLongitudeRadians
                                  ))
            : 0.0;
    // Compute the remainder's span directly. Subtracting large end longitudes can erase even a whole remaining orbit.
    const float remainderLongitudeSpanRadians =
        deltaOrbitalLongitudeRadians * (remainderDeltaHourAngleRadians / totalDeltaHourAngleRadians);
    const float remainderStartLongitudeRadians =
        startOrbitalLongitudeRadians + fmod(fullDaysLongitudeSpanRadians, kTwoPi);
    const float remainderIntegral = integrateSunlitRemainderArcWithEvolvingDeclinationGpu(
        startHourAngleRadians,
        remainderDeltaHourAngleRadians,
        latitudeSine,
        latitudeCosine,
        sineAxialObliquity,
        remainderStartLongitudeRadians,
        remainderLongitudeSpanRadians
    );
    const float meanCosineZenith = max(0.0, fullDayContribution + remainderIntegral / totalDeltaHourAngleRadians);
    return solarConstant * meanCosineZenith;
}
