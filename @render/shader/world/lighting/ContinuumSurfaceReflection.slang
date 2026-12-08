#pragma once

float3 evaluateContinuumSurfaceReflection(
    SurfaceMaterialDetail detail, float3 surfaceLocalPosition, float3 geometricNormal,
    float3 sunDirection, float3 orbitalRadialDirection, float3 viewDirection, float viewRangeMeters,
    float openOcclusion, float atmosphericWeight, bool isOrbitalGlobeView, bool isOrbitalUnlit,
    float refractiveIndexRelativeToAir
) {
    const float surfaceAtmosphericOpticalDepthScale = max(worldFragmentUniforms.sunDirectRadiance.w, 0.0);
    const float solarIrradianceScale = max(worldFragmentUniforms.groundBounceRadiance.w, 0.0);
    float3 reflectedRadiance = float3(0.0, 0.0, 0.0);

    if (isOrbitalGlobeView || atmosphericWeight < 0.001) {
        const float3 radialNormal = isOrbitalGlobeView ? orbitalRadialDirection : geometricNormal;
        const float3 orbitalLight = evaluateOrbitalGlobeLight(
            radialNormal,
            geometricNormal,
            sunDirection,
            openOcclusion,
            isOrbitalUnlit,
            surfaceAtmosphericOpticalDepthScale,
            solarIrradianceScale
        );
        reflectedRadiance = detail.texturedAlbedo * orbitalLight * kInvPi;
    } else {
        const float shadowLit = evaluateSunShadow(
            surfaceLocalPosition, geometricNormal, sunDirection, viewRangeMeters
        );
        float directSunDot = 0.0;
        const float3 surfaceLight = evaluateAtmosphericSurfaceLight(
            detail.shadingNormal, sunDirection, openOcclusion, shadowLit, directSunDot
        );
        // Normal-incidence dielectric reflectance (Pharr et al. 2018, section 8.2),
        // followed by Schlick (1994) at the angle to the reflecting microfacet.
        const float3 halfVector = normalize(sunDirection + viewDirection);
        const float normalHalfCosine = saturate(dot(detail.shadingNormal, halfVector));
        const float viewHalfCosine = saturate(dot(viewDirection, halfVector));
        const float normalIncidenceAmplitude = (refractiveIndexRelativeToAir - 1.0) / (refractiveIndexRelativeToAir + 1.0);
        const float normalIncidenceReflectance = normalIncidenceAmplitude * normalIncidenceAmplitude;
        const float fresnel = lerp(normalIncidenceReflectance, 1.0, pow(1.0 - viewHalfCosine, 5.0));
        const float roughness = lerp(0.78, 0.35, detail.magmaSkinBlendWeight);
        const float shininess = lerp(42.0, 8.0, roughness);
        const float specNorm = (shininess + 2.0) * 0.125;
        const float3 specular =
            worldFragmentUniforms.sunDirectRadiance.xyz *
            (fresnel * pow(normalHalfCosine, shininess) * specNorm * 0.16 * directSunDot * shadowLit);

        const float3 surfaceRadiance = detail.texturedAlbedo * surfaceLight * kInvPi + specular;
        if (atmosphericWeight < 0.999) {
            const float3 orbitalLight = evaluateOrbitalGlobeLight(
                geometricNormal,
                geometricNormal,
                sunDirection,
                openOcclusion,
                false,
                surfaceAtmosphericOpticalDepthScale,
                solarIrradianceScale
            );
            const float3 orbitalRadiance = detail.texturedAlbedo * orbitalLight * kInvPi;
            reflectedRadiance = lerp(orbitalRadiance, surfaceRadiance, atmosphericWeight);
        } else {
            reflectedRadiance = surfaceRadiance;
        }
    }
    return reflectedRadiance;
}
