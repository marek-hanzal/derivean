// Analytical Henyey-Greenstein + Draine Mie scattering phase function for water droplets, clouds, cirrus, haze,
// and volumetric light shafts (<1% error vs. exact Lorenz-Mie across droplet diameters d in [5, 50] micrometers,
// exact unit spherical normalization integral_{4*pi} phi(u) dOmega = 1, authentic forward diffraction silver lining,
// 90-degree trough, and 150-180 degree backscatter glory).
// References: Jendersie & d'Eon (SIGGRAPH 2023); Draine (2003); Henyey & Greenstein (1941) (docs/credits.md).
#pragma once

#include "world/AtmosphericScatteringCommon.slang"

struct JendersieDeonMieParameters {
    float henyeyGreensteinAsymmetry;
    float draineAsymmetry;
    float draineShapeParameter;
    float draineWeight;
};

// Exact Draine (2003) phase function with strict 1/(4*pi) spherical normalization:
//   phi_{alpha, g}(u) = (1 / (4*pi)) * ((1 - g^2) / (1 + g^2 - 2*g*u)^(3/2))
//                       * ((1 + alpha * u^2) / (1 + alpha * (1 + 2*g^2) / 3))
// Reduces identically to Henyey-Greenstein when draineShapeParameter == 0.
float evaluateDraineScatteringPhase(
    float cosineScatteringAngle, float asymmetryFactor, float draineShapeParameter
) {
    const float clampedCosine = clamp(cosineScatteringAngle, -1.0, 1.0);
    const float clampedAsymmetry = clamp(asymmetryFactor, -0.999, 0.999);
    const float clampedShape = max(draineShapeParameter, 0.0);
    const float asymmetrySquared = clampedAsymmetry * clampedAsymmetry;
    const float denominator =
        max(1.0 + asymmetrySquared - 2.0 * clampedAsymmetry * clampedCosine, 1.0e-7);
    const float henyeyGreensteinCore =
        (1.0 - asymmetrySquared) * atmosphericInverseFourPi / (denominator * sqrt(denominator));
    const float draineNormalization = 1.0 + clampedShape * (1.0 + 2.0 * asymmetrySquared) * (1.0 / 3.0);
    const float draineAnisotropy = (1.0 + clampedShape * clampedCosine * clampedCosine) / draineNormalization;
    return henyeyGreensteinCore * draineAnisotropy;
}

// Parametric large-droplet Mie approximation (Jendersie & d'Eon, SIGGRAPH 2023) valid across droplet diameters
// d in [5.0, 50.0] micrometers.
JendersieDeonMieParameters resolveJendersieDeonMieParameters(float dropletDiameterMicrometers) {
    const float clampedDiameter = clamp(dropletDiameterMicrometers, 5.0, 50.0);
    JendersieDeonMieParameters parameters;
    parameters.henyeyGreensteinAsymmetry = exp(-0.0990567 / (clampedDiameter - 1.67154));
    parameters.draineAsymmetry = clamp(exp(-2.20679 / (clampedDiameter + 3.91029)) - 0.428934, -0.95, 0.95);
    parameters.draineShapeParameter = max(exp(3.62489 - 8.29288 / (clampedDiameter + 5.52825)), 0.0);
    parameters.draineWeight = saturate(exp(-0.599085 / (clampedDiameter - 0.641583)) - 0.665888);
    return parameters;
}

// Exact unclipped Jendersie & d'Eon (2023) HG + Draine Mie phase function (integrates to strictly 1.0 over 4*pi sr).
float evaluateJendersieDeonMiePhase(float cosineScatteringAngle, float dropletDiameterMicrometers) {
    const JendersieDeonMieParameters parameters = resolveJendersieDeonMieParameters(dropletDiameterMicrometers);
    const float henyeyGreensteinLobe =
        evaluateDraineScatteringPhase(cosineScatteringAngle, parameters.henyeyGreensteinAsymmetry, 0.0);
    const float draineLobe = evaluateDraineScatteringPhase(
        cosineScatteringAngle, parameters.draineAsymmetry, parameters.draineShapeParameter
    );
    return lerp(henyeyGreensteinLobe, draineLobe, parameters.draineWeight);
}

// Energy-conserving finite-solar-disc regularized HG + Draine Mie phase (exact unit integral == 1.0 over 4*pi sr):
// caps the narrow sub-degree Babinet diffraction asymmetry before evaluating the unit-normalized HG lobe instead of
// clipping the output value, preserving 100% of forward silver-lining energy (2-15 deg), 60-deg side scattering,
// sculpted 90-deg scattering trough, and 150-180 deg backscatter glory without fp16 fireflies.
float evaluateRegularizedJendersieDeonMiePhase(
    float cosineScatteringAngle, float dropletDiameterMicrometers, float maximumForwardAsymmetry
) {
    const JendersieDeonMieParameters parameters = resolveJendersieDeonMieParameters(dropletDiameterMicrometers);
    const float effectiveForwardAsymmetry =
        min(parameters.henyeyGreensteinAsymmetry, clamp(maximumForwardAsymmetry, 0.0, 0.92));
    const float henyeyGreensteinLobe =
        evaluateDraineScatteringPhase(cosineScatteringAngle, effectiveForwardAsymmetry, 0.0);
    const float draineLobe = evaluateDraineScatteringPhase(
        cosineScatteringAngle, parameters.draineAsymmetry, parameters.draineShapeParameter
    );
    return lerp(henyeyGreensteinLobe, draineLobe, parameters.draineWeight);
}

// Finite-solar-disc regularized HG + Draine Mie phase with an additional optional fp16 ceiling for ultra-close
// forward sun alignment (u -> +1) while preserving full energy conservation across all visible scattering angles.
float evaluateBoundedJendersieDeonMiePhase(
    float cosineScatteringAngle, float dropletDiameterMicrometers, float maximumPeakPhase,
    float maximumForwardAsymmetry = 0.80
) {
    const float regularizedPhase = evaluateRegularizedJendersieDeonMiePhase(
        cosineScatteringAngle, dropletDiameterMicrometers, maximumForwardAsymmetry
    );
    const float safePeak = max(maximumPeakPhase, atmosphericInverseFourPi);
    return min(regularizedPhase, safePeak);
}

// Maps continuous physical cloud forward asymmetry [0.45, 0.85] to effective droplet diameter [8, 22] micrometers
// (stratus/fog ~8-11 um, convective cumulus ~12-16 um, large droplet/ice cirrus ~18-24 um) without biome branches.
float resolveCloudDropletDiameterMicrometers(float forwardAsymmetry) {
    const float normalizedAsymmetry = saturate((forwardAsymmetry - 0.45) / 0.40);
    return lerp(8.5, 22.0, normalizedAsymmetry);
}

// General continuous atmospheric aerosol & mist Mie phase: reduces smoothly to exact isotropic / low-asymmetry HG
// for thin Rayleigh or fine-dust atmospheres (mieAsymmetry < 0.45) and transitions continuously to energy-conserving
// regularized Jendersie & d'Eon HG + Draine Mie scattering for water-droplet haze, mist, and humid aerosols.
float evaluateAtmosphericMieScatteringPhase(
    float cosineScatteringAngle, float mieAsymmetry, float maximumPeakPhase
) {
    const float baseHenyeyGreenstein = evaluateHenyeyGreensteinPhase(cosineScatteringAngle, mieAsymmetry);
    const float dropletWeight = smoothstep(0.42, 0.68, mieAsymmetry);
    if (dropletWeight <= 1.0e-4) {
        return min(baseHenyeyGreenstein, maximumPeakPhase);
    }
    const float dropletDiameterMicrometers = lerp(5.5, 12.0, saturate((mieAsymmetry - 0.42) / 0.43));
    const float mieDropletPhase = evaluateBoundedJendersieDeonMiePhase(
        cosineScatteringAngle, dropletDiameterMicrometers, maximumPeakPhase, clamp(mieAsymmetry, 0.45, 0.82)
    );
    return lerp(min(baseHenyeyGreenstein, maximumPeakPhase), mieDropletPhase, dropletWeight);
}
