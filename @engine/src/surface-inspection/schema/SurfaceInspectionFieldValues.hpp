#pragma once

namespace derivean::engine::surfaceInspection {

// Regional / Meso / Site multiscale field values and column process observables at the inspected point.
struct SurfaceInspectionFieldValues {
    double regionalReliefMeters = 0.0;
    double signedMesoReliefMeters = 0.0;
    double slopeTangent = 0.0;
    double curvaturePerMeter = 0.0;
    double ridgeCrest = 0.0;
    double midslopeGradient = 0.0;
    double valleyFloor = 0.0;
    double plateauEscarpment = 0.0;
    double drainageAccumulation = 0.0;
    double enclosedBasin = 0.0;
    double prevailingWindAzimuthDegrees = 0.0;
    double prevailingWindSpeedMetersPerSecond = 0.0;
    double windExposure = 0.0;
    double aridityIndex = 0.0;
    double runoffCubicMetersPerSecond = 0.0;
    double impactCraterMask = 0.0;
    double faultShearStrainRatePerSecond = 0.0;
    double brittleDamage = 0.0;
    double orogenicBeltEnvelope = 0.0;
    double watershedConvergence = 0.0;
    double macroStructuralIntensity = 0.0;
    double outcropExposure = 0.0;
    double escarpmentRim = 0.0;
    double footslopeApron = 0.0;
    double channelBench = 0.0;
    double coastalPromontory = 0.0;

    [[nodiscard]] bool operator==(const SurfaceInspectionFieldValues&) const = default;
};

} // namespace derivean::engine::surfaceInspection
