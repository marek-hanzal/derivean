// Shared energy-conserving isotropic GGX/Smith microfacet specular reflectance and Schlick Fresnel approximations
// for both scalar dielectrics and RGB metallic conductors.
// References: Fresnel (1823); Schlick (1994); Walter et al. (2007); Burley (2012); Karis (2013) (docs/credits.md).
#pragma once

#include "world/AtmosphericOpticalUniforms.slang"

float evaluateDielectricSchlickFresnel(float cosineIncidence, float normalReflectance) {
    const float oneMinusCosine = 1.0 - saturate(cosineIncidence);
    const float oneMinusSquared = oneMinusCosine * oneMinusCosine;
    return normalReflectance + (1.0 - normalReflectance) * (oneMinusSquared * oneMinusSquared * oneMinusCosine);
}

float3 evaluateConductorAndDielectricSchlickFresnel(float cosineIncidence, float3 normalReflectanceRgb) {
    const float oneMinusCosine = 1.0 - saturate(cosineIncidence);
    const float oneMinusSquared = oneMinusCosine * oneMinusCosine;
    const float schlickPowerFive = oneMinusSquared * oneMinusSquared * oneMinusCosine;
    return normalReflectanceRgb + (float3(1.0, 1.0, 1.0) - normalReflectanceRgb) * schlickPowerFive;
}

float evaluateDielectricRoughFresnel(float normalDotView, float surfaceRoughness, float normalReflectance) {
    const float grazingReflectance = max(1.0 - surfaceRoughness, normalReflectance);
    const float oneMinusCosine = 1.0 - saturate(normalDotView);
    const float oneMinusSquared = oneMinusCosine * oneMinusCosine;
    return normalReflectance +
           (grazingReflectance - normalReflectance) * (oneMinusSquared * oneMinusSquared * oneMinusCosine);
}

float3 evaluateConductorAndDielectricRoughFresnel(float normalDotView, float surfaceRoughness,
                                                 float3 normalReflectanceRgb) {
    const float3 grazingReflectanceRgb = max(float3(1.0 - surfaceRoughness), normalReflectanceRgb);
    const float oneMinusCosine = 1.0 - saturate(normalDotView);
    const float oneMinusSquared = oneMinusCosine * oneMinusCosine;
    const float schlickPowerFive = oneMinusSquared * oneMinusSquared * oneMinusCosine;
    return normalReflectanceRgb + (grazingReflectanceRgb - normalReflectanceRgb) * schlickPowerFive;
}

// Evaluates isotropic GGX normal distribution * height-correlated Smith visibility * (N.L) without Fresnel.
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
    return distributionVisibility * evaluateDielectricSchlickFresnel(viewDotHalf, normalReflectance);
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
    return evaluateConductorAndDielectricSchlickFresnel(viewDotHalf, normalReflectanceRgb) * distributionVisibility;
}
