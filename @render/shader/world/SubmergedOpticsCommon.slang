#pragma once

#include "simulation/PhaseEquilibriumCommon.slang"
#include "world/PhysicalBlackbodyCommon.slang"

// Renderer RGB extinction for water (Pope & Fry 1997) and the existing dense molten-rock look.
static const float3 waterExtinctionPerMeter = float3(0.42, 0.14, 0.08);
static const float3 incandescentExtinctionPerMeter = float3(2.8, 3.6, 4.8);
static const float waterRefractiveIndex = 1.333;
static const float inversePi = 0.3183098861837907;
// IAU 2015 nominal solar radius 6.957e8 m at 1 AU (1.495978707e11 m), shared with SkyDome.frag.
static const float solarAngularRadiusRadians = 0.00465047;

struct SubmergedOptics {
    float3 extinctionPerMeter;
    float3 sourceRadiance;
    bool incandescent;
};

SubmergedOptics evaluateSubmergedOptics(
    float depthMeters,
    float temperatureKelvin,
    GpuMaterialParameters material,
    float3 skyIrradiance,
    float3 directSolarIrradiance,
    float sunElevationSine
) {
    const float3 emittedRadiance = computePhysicalBlackbodyLinearColor(max(temperatureKelvin, 1.0)) *
        material.opticalSurfaceAndEmission.w;
    SubmergedOptics optics;
    optics.incandescent = emittedRadiance.x > 1.0e-5;
    optics.extinctionPerMeter = optics.incandescent ? incandescentExtinctionPerMeter : waterExtinctionPerMeter;
    // Approximate incident irradiance at camera depth as a locally uniform source along the view ray.
    // Only the diffuse sky and the Sun's projected irradiance can drive this scattering term.
    const float3 incidentIrradiance = skyIrradiance + directSolarIrradiance * saturate(sunElevationSine);
    const float3 scatteredRadiance = material.opticalSurfaceAndEmission.xyz * incidentIrradiance * inversePi *
        exp(-optics.extinctionPerMeter * depthMeters);
    optics.sourceRadiance = emittedRadiance * 0.72 + (optics.incandescent ? float3(0.0) : scatteredRadiance);
    return optics;
}

float3 transmitThroughSubmergedMedium(SubmergedOptics optics, float3 boundaryRadiance, float pathLengthMeters) {
    // Constant-source solution of the equation of transfer (Pharr, Jakob & Humphreys 2023, §14.1).
    const float3 transmittance = exp(-optics.extinctionPerMeter * pathLengthMeters);
    return boundaryRadiance * transmittance + optics.sourceRadiance * (1.0 - transmittance);
}

float3 evaluateSubmergedWaterInterface(
    float3 viewRay,
    float3 outwardNormal,
    float3 reflectedMediumRadiance,
    float3 skyIrradiance,
    float3 directSolarIrradiance,
    float3 sunDirection
) {
    const float waterCosine = saturate(dot(viewRay, outwardNormal));
    const float airSineSquared = waterRefractiveIndex * waterRefractiveIndex * (1.0 - waterCosine * waterCosine);
    // Beyond the critical angle the ray sees only the reflected radiance from the water side.
    if (airSineSquared >= 1.0) {
        return reflectedMediumRadiance;
    }

    // Snell refraction and unpolarized dielectric Fresnel reflection (Pharr et al. 2023, §9.3).
    const float airCosine = sqrt(1.0 - airSineSquared);
    const float perpendicular = (waterRefractiveIndex * waterCosine - airCosine) /
        (waterRefractiveIndex * waterCosine + airCosine);
    const float parallel = (waterCosine - waterRefractiveIndex * airCosine) /
        (waterCosine + waterRefractiveIndex * airCosine);
    const float reflectance = 0.5 * (perpendicular * perpendicular + parallel * parallel);
    const float3 refractedRay = waterRefractiveIndex * (viewRay - waterCosine * outwardNormal) + airCosine * outwardNormal;
    const float solarDiscCosine = cos(solarAngularRadiusRadians);
    const float solarDiscProjectedSolidAngle = sin(solarAngularRadiusRadians) * sin(solarAngularRadiusRadians) / inversePi;
    const float3 solarDiscRadiance = dot(refractedRay, sunDirection) >= solarDiscCosine
        ? directSolarIrradiance / solarDiscProjectedSolidAngle
        : float3(0.0);
    const float3 exteriorRadiance = skyIrradiance * inversePi + solarDiscRadiance;
    // L / n² is invariant across transmission between two optical media (Pharr et al. 2023, §9.5.2).
    return lerp(exteriorRadiance * (waterRefractiveIndex * waterRefractiveIndex), reflectedMediumRadiance, reflectance);
}
