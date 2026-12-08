#pragma once

#include "simulation/interior/MantlePlumes.slang"
#include "simulation/interior/StableExponentialAndLogarithm.slang"
#include "simulation/material/PhaseMaterialIdentity.slang"

// Solves w + ln(w) = r (Wright omega function, w > 0) for semigroup-exact Stefan basal thermal erosion.
float solveWrightOmegaGpu(float r) {
    if (r < -20.0) {
        return 0.0;
    }
    float w = (r < -1.0) ? exp(r) : max(r - log(max(r, 1.0)), 0.1);
    [unroll]
    for (int iteration = 0; iteration < 6; ++iteration) {
        const float safeW = max(w, 1.0e-20);
        const float f = safeW + log(safeW) - r;
        const float fp = 1.0 + 1.0 / safeW;
        w = max(safeW - f / fp, 1.0e-20);
    }
    return w;
}

float computeRawActiveEquilibriumTotalThicknessGpu(
    float4 crustParameters,
    float4 convectionParameters,
    float4 plumeParameters,
    float4 twoLayerParameters,
    float currentCrustThicknessMeters,
    float mantleTemperatureKelvin,
    float surfaceTemperatureKelvin,
    out float boundaryLayerThicknessOut
) {
    const float crustConductivity = crustParameters.x;
    boundaryLayerThicknessOut = computeEffectiveBoundaryLayerThicknessGpu(
        crustParameters, convectionParameters, plumeParameters, twoLayerParameters, mantleTemperatureKelvin
    );
    const float maximumLithosphereThickness = crustParameters.w;
    const float convectiveReferenceTemperature = convectionParameters.x;
    const float convectiveReferenceFlux = convectionParameters.y;
    const float convectiveExponent = convectionParameters.z;

    const float temperatureContrast = max(mantleTemperatureKelvin - surfaceTemperatureKelvin, 1.0);
    const float referenceContrast = max(convectiveReferenceTemperature - 300.0, 1.0);
    const float normalizedContrast = temperatureContrast / referenceContrast;
    const float heatPipeFlux =
        computePlumeHeatPipeConductanceGpu(
            convectionParameters, plumeParameters, mantleTemperatureKelvin, currentCrustThicknessMeters
        ) *
        temperatureContrast;
    const float convectiveFlux =
        max(convectiveReferenceFlux * pow(normalizedContrast, convectiveExponent) + heatPipeFlux, 1.0e-5);
    return clamp(
        (crustConductivity * temperatureContrast) / convectiveFlux,
        1.0e-3,
        maximumLithosphereThickness + boundaryLayerThicknessOut
    );
}

float advanceCrustThicknessGpu(
    float4 crustParameters,
    float4 convectionParameters,
    float4 plumeParameters,
    float4 twoLayerParameters,
    float crustSolidusTemperatureKelvin,
    float currentCrustThicknessMeters,
    float mantleTemperatureKelvin,
    float surfaceTemperatureKelvin,
    float surfaceSolidFraction,
    float deltaSeconds
) {
    const float crustDiffusivity = crustParameters.z;
    const float maximumLithosphereThickness = crustParameters.w;
    const uint interiorFlags = uint(convectionParameters.w + 0.5);
    const bool enableCrustGrowth = ((interiorFlags & 2u) != 0u);
    const float clampedCrust = clamp(currentCrustThicknessMeters, 0.0, maximumLithosphereThickness);
    if (!enableCrustGrowth || deltaSeconds <= 0.0 || crustDiffusivity <= 0.0) {
        return clampedCrust;
    }

    const float twoKappaDt = 2.0 * crustDiffusivity * deltaSeconds;
    const float currentSquared = clampedCrust * clampedCrust;
    const bool isMoltenSilicateSurface =
        (surfaceSolidFraction < kRheologicalLockupSolidFraction) &&
        (surfaceTemperatureKelvin >= crustSolidusTemperatureKelvin);
    if (isMoltenSilicateSurface) {
        return sqrt(max(0.0, currentSquared - twoKappaDt));
    }
    if (mantleTemperatureKelvin - surfaceTemperatureKelvin <= 1.0e-3) {
        return clampedCrust;
    }

    float boundaryLayerThickness = 1.0;
    const float rawEquilibriumTotalThickness = computeRawActiveEquilibriumTotalThicknessGpu(
        crustParameters, convectionParameters, plumeParameters, twoLayerParameters,
        clampedCrust, mantleTemperatureKelvin, surfaceTemperatureKelvin, boundaryLayerThickness
    );
    const float equilibriumThickness = clamp(
        rawEquilibriumTotalThickness - boundaryLayerThickness,
        0.0,
        maximumLithosphereThickness
    );
    if (clampedCrust < equilibriumThickness) {
        const float equilibriumSquared = equilibriumThickness * equilibriumThickness;
        const float relaxationFactor = computeOneMinusExpMinusXGpu(twoKappaDt / equilibriumSquared);
        const float updatedSquared = max(0.0, currentSquared + (equilibriumSquared - currentSquared) * relaxationFactor);
        return clamp(sqrt(updatedSquared), clampedCrust, equilibriumThickness);
    }
    if (clampedCrust > equilibriumThickness) {
        const float currentTotalThickness = clampedCrust + boundaryLayerThickness;
        const float initialExcessRatio =
            (currentTotalThickness - rawEquilibriumTotalThickness) / rawEquilibriumTotalThickness;
        if (initialExcessRatio <= 1.0e-7) {
            return equilibriumThickness;
        }
        const float decayArgument =
            (crustDiffusivity * deltaSeconds) / (rawEquilibriumTotalThickness * rawEquilibriumTotalThickness);
        const float rhs = initialExcessRatio + log(initialExcessRatio) - decayArgument;
        const float updatedExcessRatio = solveWrightOmegaGpu(rhs);
        const float updatedTotalThickness = rawEquilibriumTotalThickness * (1.0 + updatedExcessRatio);
        return clamp(updatedTotalThickness - boundaryLayerThickness, equilibriumThickness, clampedCrust);
    }
    return clampedCrust;
}
