#pragma once

#include "simulation/material/GpuMaterialParameters.slang"
#include "simulation/material/SpecificEnthalpy.slang"
#include "simulation/radiation/RadiativeBudgetArithmetic.slang"

float computePlanetSpecificEnthalpyChange(
    float2 previousColumnEnthalpy,
    float previousDepth,
    float previousSpecificEnthalpy,
    float2 updatedColumnEnthalpy,
    float updatedDepth
) {
    if (previousDepth == updatedDepth && previousColumnEnthalpy.x == updatedColumnEnthalpy.x) {
        return (updatedColumnEnthalpy.y - previousColumnEnthalpy.y) / updatedDepth;
    }

    // Subtract the same specific enthalpy reference from both columns before dividing by their
    // own depths. The product residuals keep high-word carries and changes in column depth from
    // combining the split words at the scale of the full column under shader fast math.
    const float previousResidual = computeDoubleSingleProductResidual(
        previousColumnEnthalpy.x, previousColumnEnthalpy.y, previousDepth, previousSpecificEnthalpy
    );
    const float updatedResidual = computeDoubleSingleProductResidual(
        updatedColumnEnthalpy.x, updatedColumnEnthalpy.y, updatedDepth, previousSpecificEnthalpy
    );
    return updatedResidual / updatedDepth - previousResidual / previousDepth;
}

float computeEnthalpyChangeBelowBoundary(
    float2 previousColumnEnthalpy,
    float previousDepth,
    float2 endpointEstimateRange,
    float specificEnthalpyChange,
    float boundary
) {
    // Allow four binary32 rounding units for the approximate endpoint sum and division.
    // Close to a boundary, use the split enthalpy and the product residual to read its side.
    const float comparisonMargin = abs(boundary) * 4.76837158203125e-7;
    if (endpointEstimateRange.y < boundary - comparisonMargin) {
        return specificEnthalpyChange;
    }
    if (endpointEstimateRange.x > boundary + comparisonMargin) {
        return 0.0;
    }

    const float previousDistanceBelowBoundary = -computeDoubleSingleProductResidual(
        previousColumnEnthalpy.x, previousColumnEnthalpy.y, previousDepth, boundary
    ) / previousDepth;
    if (specificEnthalpyChange >= 0.0) {
        return clamp(previousDistanceBelowBoundary, 0.0, specificEnthalpyChange);
    }
    return specificEnthalpyChange + clamp(-previousDistanceBelowBoundary, 0.0, -specificEnthalpyChange);
}

// The step-average sensible temperature change follows the same piecewise enthalpy map as
// equilibratePhaseFromEnthalpy (Lebrun et al. 2013, Section 2.2; Voller & Prakash 1987).
float computePlanetMeanTemperatureRate(
    float2 previousColumnEnthalpy,
    float previousDepth,
    float2 updatedColumnEnthalpy,
    float updatedDepth,
    float updatedSpecificEnthalpy,
    float minimumSpecificEnthalpy,
    float maximumSpecificEnthalpy,
    float stepSeconds,
    GpuMaterialParameters material
) {
    if (previousDepth <= 0.0 || updatedDepth <= 0.0 || stepSeconds <= 0.0) {
        return 0.0;
    }
    const float previousSpecificEnthalpy = (previousColumnEnthalpy.x + previousColumnEnthalpy.y) / previousDepth;
    const float specificEnthalpyChange = computePlanetSpecificEnthalpyChange(
        previousColumnEnthalpy, previousDepth, previousSpecificEnthalpy, updatedColumnEnthalpy, updatedDepth
    );
    if (specificEnthalpyChange == 0.0) {
        return 0.0;
    }

    const float2 endpointEstimateRange = float2(
        min(previousSpecificEnthalpy, updatedSpecificEnthalpy), max(previousSpecificEnthalpy, updatedSpecificEnthalpy)
    );
    const float changeBelowMinimum = computeEnthalpyChangeBelowBoundary(
        previousColumnEnthalpy, previousDepth, endpointEstimateRange, specificEnthalpyChange, minimumSpecificEnthalpy
    );
    const float changeBelowMaximum = computeEnthalpyChangeBelowBoundary(
        previousColumnEnthalpy, previousDepth, endpointEstimateRange, specificEnthalpyChange, maximumSpecificEnthalpy
    );
    if (computeLatentTemperatureEquivalentKelvin(material) <= 0.0) {
        return (changeBelowMaximum - changeBelowMinimum) / stepSeconds;
    }

    const float solidusEnthalpy = computeSolidusSpecificEnthalpyEquivalentKelvin(material);
    const float liquidusEnthalpy = computeLiquidusSpecificEnthalpyEquivalentKelvin(material);
    const float changeBelowSolidus = computeEnthalpyChangeBelowBoundary(
        previousColumnEnthalpy, previousDepth, endpointEstimateRange, specificEnthalpyChange,
        clamp(solidusEnthalpy, minimumSpecificEnthalpy, maximumSpecificEnthalpy)
    );
    const float changeBelowLiquidus = computeEnthalpyChangeBelowBoundary(
        previousColumnEnthalpy, previousDepth, endpointEstimateRange, specificEnthalpyChange,
        clamp(liquidusEnthalpy, minimumSpecificEnthalpy, maximumSpecificEnthalpy)
    );
    const float solidusTemperature = material.densityAndThermodynamics.z;
    const float meltingInterval = max(0.0, material.densityAndThermodynamics.w - solidusTemperature);
    const float mushTemperaturePerEnthalpy = meltingInterval / max(liquidusEnthalpy - solidusEnthalpy, 1.0e-6);
    const float solidTemperatureChange = (changeBelowSolidus - changeBelowMinimum) /
        computeSolidSpecificHeatCapacityRatio(material);
    const float mushTemperatureChange = (changeBelowLiquidus - changeBelowSolidus) * mushTemperaturePerEnthalpy;
    const float liquidTemperatureChange = changeBelowMaximum - changeBelowLiquidus;
    return (solidTemperatureChange + mushTemperatureChange + liquidTemperatureChange) / stepSeconds;
}
