// Shared energy-conserving isotropic GGX/Smith microfacet specular reflectance and Schlick Fresnel approximations
// for both scalar dielectrics and RGB metallic conductors (native fp16 wave math for Fresnel/lobe weighting, float32
// for GGX distribution denominator to prevent grazing/mirror highlight banding).
// References: Fresnel (1823); Schlick (1994); Walter et al. (2007); Burley (2012); Karis (2013) (docs/credits.md).
#pragma once

#include "world/AtmosphericOpticalUniforms.slang"

half evaluateDielectricSchlickFresnelHalf(half cosineIncidence, half normalReflectance) {
    const half oneMinusCosine = half(1.0h) - saturate(cosineIncidence);
    const half oneMinusSquared = oneMinusCosine * oneMinusCosine;
    return normalReflectance +
           (half(1.0h) - normalReflectance) * (oneMinusSquared * oneMinusSquared * oneMinusCosine);
}

half3 evaluateConductorAndDielectricSchlickFresnelHalf(half cosineIncidence, half3 normalReflectanceRgb) {
    const half oneMinusCosine = half(1.0h) - saturate(cosineIncidence);
    const half oneMinusSquared = oneMinusCosine * oneMinusCosine;
    const half schlickPowerFive = oneMinusSquared * oneMinusSquared * oneMinusCosine;
    return normalReflectanceRgb + (half3(1.0h, 1.0h, 1.0h) - normalReflectanceRgb) * schlickPowerFive;
}

half evaluateDielectricRoughFresnelHalf(half normalDotView, half surfaceRoughness, half normalReflectance) {
    const half grazingReflectance = max(half(1.0h) - surfaceRoughness, normalReflectance);
    const half oneMinusCosine = half(1.0h) - saturate(normalDotView);
    const half oneMinusSquared = oneMinusCosine * oneMinusCosine;
    return normalReflectance +
           (grazingReflectance - normalReflectance) * (oneMinusSquared * oneMinusSquared * oneMinusCosine);
}

half3 evaluateConductorAndDielectricRoughFresnelHalf(half normalDotView, half surfaceRoughness,
                                                     half3 normalReflectanceRgb) {
    const half3 grazingReflectanceRgb =
        max(half3(half(1.0h) - surfaceRoughness, half(1.0h) - surfaceRoughness, half(1.0h) - surfaceRoughness),
            normalReflectanceRgb);
    const half oneMinusCosine = half(1.0h) - saturate(normalDotView);
    const half oneMinusSquared = oneMinusCosine * oneMinusCosine;
    const half schlickPowerFive = oneMinusSquared * oneMinusSquared * oneMinusCosine;
    return normalReflectanceRgb + (grazingReflectanceRgb - normalReflectanceRgb) * schlickPowerFive;
}

float evaluateDielectricSchlickFresnel(float cosineIncidence, float normalReflectance) {
    return float(evaluateDielectricSchlickFresnelHalf(half(saturate(cosineIncidence)), half(saturate(normalReflectance))));
}

float3 evaluateConductorAndDielectricSchlickFresnel(float cosineIncidence, float3 normalReflectanceRgb) {
    return float3(evaluateConductorAndDielectricSchlickFresnelHalf(
        half(saturate(cosineIncidence)), half3(saturate(normalReflectanceRgb))));
}

float evaluateDielectricRoughFresnel(float normalDotView, float surfaceRoughness, float normalReflectance) {
    return float(evaluateDielectricRoughFresnelHalf(
        half(saturate(normalDotView)), half(saturate(surfaceRoughness)), half(saturate(normalReflectance))));
}

float3 evaluateConductorAndDielectricRoughFresnel(float normalDotView, float surfaceRoughness,
                                                 float3 normalReflectanceRgb) {
    return float3(evaluateConductorAndDielectricRoughFresnelHalf(
        half(saturate(normalDotView)), half(saturate(surfaceRoughness)), half3(saturate(normalReflectanceRgb))));
}

// Evaluates isotropic GGX normal distribution * height-correlated Smith visibility * (N.L) without Fresnel.
// Keeps the GGX distribution denominator in float32 to prevent catastrophic cancellation on glossy low-alpha surfaces.
float evaluateMicrofacetDistributionVisibilityCosine(float3 surfaceNormalUnit, float3 viewDirectionUnit,
                                                     float3 lightDirectionUnit, float alphaRoughness,
                                                     out float viewDotHalfOut) {
    viewDotHalfOut = 0.0;
    const float normalDotLight = dot(surfaceNormalUnit, lightDirectionUnit);
    const float3 halfVector = viewDirectionUnit + lightDirectionUnit;
    const float halfLengthSquared = dot(halfVector, halfVector);
    if (normalDotLight <= 0.0 || halfLengthSquared <= 1.0e-8) {
        return 0.0;
    }
    const float3 halfVectorUnit = halfVector * rsqrt(halfLengthSquared);
    const float normalDotView = max(dot(surfaceNormalUnit, viewDirectionUnit), 0.02);
    const float normalDotHalf = saturate(dot(surfaceNormalUnit, halfVectorUnit));
    viewDotHalfOut = saturate(dot(viewDirectionUnit, halfVectorUnit));

    const float clampedAlpha = clamp(alphaRoughness, 0.015, 0.98);
    const float alphaSquared = clampedAlpha * clampedAlpha;
    const float distributionDenominator = normalDotHalf * normalDotHalf * (alphaSquared - 1.0) + 1.0;
    const float normalDistribution =
        alphaSquared / (atmosphericPi * max(distributionDenominator * distributionDenominator, 1.0e-7));
    const float viewSlopeTerm =
        normalDotLight * sqrt(normalDotView * normalDotView * (1.0 - alphaSquared) + alphaSquared);
    const float lightSlopeTerm =
        normalDotView * sqrt(normalDotLight * normalDotLight * (1.0 - alphaSquared) + alphaSquared);
    const float visibilityTerm = 0.5 / max(viewSlopeTerm + lightSlopeTerm, 1.0e-6);
    return normalDistribution * visibilityTerm * normalDotLight;
}

// Evaluates isotropic GGX normal distribution * height-correlated Smith visibility * Schlick Fresnel * (N.L).
float evaluateDielectricMicrofacetSpecularFactor(float3 surfaceNormalUnit, float3 viewDirectionUnit,
                                                 float3 lightDirectionUnit, float alphaRoughness,
                                                 float normalReflectance) {
    float viewDotHalf = 0.0;
    const float distributionVisibility = evaluateMicrofacetDistributionVisibilityCosine(
        surfaceNormalUnit, viewDirectionUnit, lightDirectionUnit, alphaRoughness, viewDotHalf);
    if (distributionVisibility <= 0.0) {
        return 0.0;
    }
    return distributionVisibility *
           float(evaluateDielectricSchlickFresnelHalf(half(viewDotHalf), half(saturate(normalReflectance))));
}

// Evaluates RGB conductor/dielectric GGX * Smith visibility * RGB Schlick Fresnel * (N.L).
float3 evaluateConductorAndDielectricMicrofacetSpecularFactor(float3 surfaceNormalUnit, float3 viewDirectionUnit,
                                                              float3 lightDirectionUnit, float alphaRoughness,
                                                              float3 normalReflectanceRgb) {
    float viewDotHalf = 0.0;
    const float distributionVisibility = evaluateMicrofacetDistributionVisibilityCosine(
        surfaceNormalUnit, viewDirectionUnit, lightDirectionUnit, alphaRoughness, viewDotHalf);
    if (distributionVisibility <= 0.0) {
        return float3(0.0, 0.0, 0.0);
    }
    return float3(evaluateConductorAndDielectricSchlickFresnelHalf(
               half(viewDotHalf), half3(saturate(normalReflectanceRgb)))) *
           distributionVisibility;
}
