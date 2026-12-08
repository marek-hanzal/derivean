#pragma once

#include "simulation/material/GpuMaterialParameters.slang"
#include "world/PhysicalBlackbodyCommon.slang"
#include "world/SkyRadiance.slang"
#include "world/RefractedSolarDisc.slang"

// Renderer RGB extinction for water (Pope & Fry 1997) and the existing dense molten-rock look.
static const float3 waterExtinctionPerMeter = float3(0.42, 0.14, 0.08);
static const float3 incandescentExtinctionPerMeter = float3(2.8, 3.6, 4.8);
static const float inversePi = 0.3183098861837907;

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

float waterInterfaceReflectance(float waterCosine, float airCosine, float waterRefractiveIndex) {
    const float perpendicular = (waterRefractiveIndex * waterCosine - airCosine) /
        (waterRefractiveIndex * waterCosine + airCosine);
    const float parallel = (waterCosine - waterRefractiveIndex * airCosine) /
        (waterCosine + waterRefractiveIndex * airCosine);
    return 0.5 * (perpendicular * perpendicular + parallel * parallel);
}

float3 evaluateSubmergedWaterInterface(
    SubmergedOptics optics,
    float3 waterRay, float3 waterRayRightPerPixel, float3 waterRayDownPerPixel,
    float3 outwardNormal,
    float waterPathMeters,
    float waterRefractiveIndex,
    SkyDomeUniforms skyUniforms
) {
    const float waterCosine = dot(waterRay, outwardNormal);
    if (optics.incandescent || waterCosine <= 0.0) return optics.sourceRadiance;

    // Snell refraction and unpolarized dielectric Fresnel reflection (Pharr et al. 2023, §9.3).
    const float3 airTangent = waterRefractiveIndex * (waterRay - waterCosine * outwardNormal);
    const float airSineSquared = dot(airTangent, airTangent);
    const bool centerRefracts = airSineSquared < 1.0;
    const float airCosine = sqrt(max(1.0 - airSineSquared, 0.0));
    const float3 sunDirection = normalize(skyUniforms.sunDirectionAndSolarScale.xyz);
    const float solarNormalCosine = clamp(dot(sunDirection, outwardNormal), -1.0, 1.0);
    // Submerged geometry can point a refracted ray below the planetary horizon without rasterizing its occluder.
    const bool directSunVisible = any(skyUniforms.sunDirectIrradiance.xyz > 0.0);
    float maximumPixelSpanInDiscRadii = 1.0;
    const float coverage = directSunVisible ? refractedSolarPixelCoverage(
        waterRay, waterRayRightPerPixel, waterRayDownPerPixel, outwardNormal, sunDirection, solarNormalCosine,
        waterRefractiveIndex, kSolarAngularRadiusRadians, maximumPixelSpanInDiscRadii
    ) : 0.0;
    if (!centerRefracts && coverage <= 0.0) return optics.sourceRadiance;

    const float3 airRay = centerRefracts ? airTangent + airCosine * outwardNormal : sunDirection;
    float solarDiscCoverage;
    float3 skyRadiance;
    float3 starlightTransmittance;
    float3 photosphereRadiance;
    // Transition from point-sampled limb shading to the disc mean as the radius spans eight to two pixels.
    const float unresolvedPhotosphereWeight = smoothstep(0.125, 0.5, maximumPixelSpanInDiscRadii);
    const float3 exteriorRadiance = evaluateDirectionalSkyRadiance(
        airRay, skyUniforms, directSunVisible, solarDiscCoverage, skyRadiance, starlightTransmittance,
        photosphereRadiance, coverage, unresolvedPhotosphereWeight
    );
    // L / n² is invariant across transmission between two optical media (Pharr et al. 2023, §9.5.2).
    const float indexSquared = waterRefractiveIndex * waterRefractiveIndex;
    float3 boundaryRadiance = optics.sourceRadiance;
    if (centerRefracts) {
        const float reflectance = waterInterfaceReflectance(waterCosine, airCosine, waterRefractiveIndex);
        boundaryRadiance = lerp(exteriorRadiance * indexSquared, optics.sourceRadiance, reflectance);
    }
    if (coverage > 0.0) {
        const float solarRadiusSine = sin(kSolarAngularRadiusRadians);
        // A disc crossing the horizon uses the middle of its visible range for Fresnel transmission.
        const float maximumSolarCosine = solarNormalCosine * cos(kSolarAngularRadiusRadians) +
            sqrt(1.0 - solarNormalCosine * solarNormalCosine) * solarRadiusSine;
        const float solarAirCosine = solarNormalCosine >= solarRadiusSine
            ? solarNormalCosine : max(0.0, 0.5 * maximumSolarCosine);
        const float solarWaterCosine = sqrt(1.0 - (1.0 - solarAirCosine * solarAirCosine) / indexSquared);
        const float transmission = 1.0 - waterInterfaceReflectance(solarWaterCosine, solarAirCosine, waterRefractiveIndex);
        boundaryRadiance += photosphereRadiance * (indexSquared * transmission);
    }
    return transmitThroughSubmergedMedium(optics, boundaryRadiance, waterPathMeters);
}
