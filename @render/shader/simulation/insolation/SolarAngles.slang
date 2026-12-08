#pragma once

static const float kPi = 3.14159265358979323846;

static const float kTwoPi = 6.28318530717958647692;

float wrapAngleMinusPiPiGpu(float angleRadians) {
    float wrapped = angleRadians - kTwoPi * floor((angleRadians + kPi) / kTwoPi);
    if (wrapped <= -kPi) {
        wrapped += kTwoPi;
    } else if (wrapped > kPi) {
        wrapped -= kTwoPi;
    }
    return wrapped;
}

float computeInstantaneousIncidentSolarFluxGpu(
    float3 unitNormal,
    float3 sunDirectionUnit,
    float solarConstantWattsPerSquareMeter
) {
    if (solarConstantWattsPerSquareMeter <= 0.0) {
        return 0.0;
    }
    const float cosineZenith = max(0.0, dot(unitNormal, sunDirectionUnit));
    return solarConstantWattsPerSquareMeter * cosineZenith;
}
