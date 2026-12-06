#pragma once
// Cohesive Slice 4.1 + 4.2 deep interior mantle reservoir, 4-isotope radiogenic heating, buoyant plumes/heat-pipe,
// lateral SCVT convective return flow & diffusion, and continuous Stefan growth/erosion in 48-bit double-single precision (352 lines).
// References: Turcotte & Schubert (2014); Korenaga (2008); Dye (2012); Morgan (1971); Sleep (1990); Schubert et al. (2001); Moore & Webb (2013); Corless & Jeffrey (2002).
#include "simulation/PhaseEquilibriumCommon.slang"

float computeOneMinusExpMinusXGpu(float x) {
    if (x <= 0.0) {
        return 0.0;
    }
    if (x < 1.0e-3) {
        return x * (1.0 - x * (0.5 - x * (1.0 / 6.0)));
    }
    return 1.0 - exp(-x);
}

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

float computeEffectiveBoundaryLayerThicknessGpu(
    float4 reservoirParameters,
    float4 crustParameters,
    float4 convectionParameters,
    float4 plumeParameters,
    float mantleTemperatureKelvin
) {
    const float baseThickness = max(crustParameters.y, 1.0);
    const uint interiorFlags = uint(convectionParameters.w + 0.5);
    const bool enablePlumes = ((interiorFlags & 4u) != 0u);
    const float thinningSensitivity = plumeParameters.z;
    if (!enablePlumes || thinningSensitivity <= 0.0) {
        return baseThickness;
    }
    const float anomalyKelvin = mantleTemperatureKelvin - reservoirParameters.x;
    const float exponent = clamp(-thinningSensitivity * (anomalyKelvin / 500.0), -3.5, 2.0);
    return clamp(baseThickness * exp(exponent), 1.0, baseThickness * 8.0);
}

float computePlumeHeatPipeConductanceGpu(
    float4 convectionParameters,
    float4 plumeParameters,
    float mantleTemperatureKelvin,
    float crustThicknessMeters
) {
    const uint interiorFlags = uint(convectionParameters.w + 0.5);
    const bool enablePlumes = ((interiorFlags & 4u) != 0u);
    const float referenceConductance = plumeParameters.y;
    if (!enablePlumes || referenceConductance <= 0.0) {
        return 0.0;
    }
    const float excessAboveThreshold = mantleTemperatureKelvin - plumeParameters.x;
    if (excessAboveThreshold <= 0.0) {
        return 0.0;
    }
    const float normalizedThickness = max(0.0, crustThicknessMeters) / 500.0;
    const float lithosphereTransmission = 1.0 / (1.0 + normalizedThickness * normalizedThickness);
    const float normalizedExcess = excessAboveThreshold / 200.0;
    return referenceConductance * normalizedExcess * normalizedExcess * lithosphereTransmission;
}

float computeLateralMantleEdgeHeatFluxGpu(
    float lateralDiffusivity,
    float convectiveReturnDiffusivity,
    float initialMantlePotentialTemperatureKelvin,
    float crustSolidusTemperatureKelvin,
    float firstMantleDelta,
    float secondMantleDelta,
    float firstConvectivePotential,
    float secondConvectivePotential,
    float edgeLengthMeters,
    float centerDistanceMeters,
    float minimumIncidentAreaSquareMeters,
    float deltaSeconds
) {
    const float thermalDiffusivity = max(0.0, lateralDiffusivity);
    const float returnDiffusivity = max(0.0, convectiveReturnDiffusivity);
    const float totalDiffusivity = thermalDiffusivity + returnDiffusivity;
    if (totalDiffusivity <= 0.0 || edgeLengthMeters <= 0.0 || centerDistanceMeters <= 0.0 || deltaSeconds <= 0.0) {
        return 0.0;
    }
    const float geometricFactor = edgeLengthMeters / max(centerDistanceMeters, 1.0);
    float stabilityScale = 1.0;
    if (minimumIncidentAreaSquareMeters > 0.0) {
        const float maxStableDiffusivity =
            (0.18 * minimumIncidentAreaSquareMeters) / max(6.0 * geometricFactor * deltaSeconds, 1.0e-12);
        if (totalDiffusivity > maxStableDiffusivity) {
            stabilityScale = maxStableDiffusivity / totalDiffusivity;
        }
    }
    const float effectiveThermalDiffusivity = thermalDiffusivity * stabilityScale;
    const float effectiveReturnDiffusivity = returnDiffusivity * stabilityScale;

    const float meanEdgeMantleTemperature =
        initialMantlePotentialTemperatureKelvin + 0.5 * (firstMantleDelta + secondMantleDelta);
    const float superSolidusSpan = max(initialMantlePotentialTemperatureKelvin - crustSolidusTemperatureKelvin, 1.0);
    const float vigorScale = clamp(
        (meanEdgeMantleTemperature - crustSolidusTemperatureKelvin) / superSolidusSpan,
        0.0,
        1.0
    );
    const float thermalGradient = firstMantleDelta - secondMantleDelta;
    const float ambientGradient =
        (firstMantleDelta - vigorScale * firstConvectivePotential) -
        (secondMantleDelta - vigorScale * secondConvectivePotential);
    return geometricFactor *
           (effectiveThermalDiffusivity * thermalGradient + effectiveReturnDiffusivity * ambientGradient);
}

float computeRawActiveEquilibriumTotalThicknessGpu(
    float4 reservoirParameters,
    float4 crustParameters,
    float4 convectionParameters,
    float4 plumeParameters,
    float currentCrustThicknessMeters,
    float mantleTemperatureKelvin,
    float surfaceTemperatureKelvin,
    out float boundaryLayerThicknessOut
) {
    const float crustConductivity = crustParameters.x;
    boundaryLayerThicknessOut = computeEffectiveBoundaryLayerThicknessGpu(
        reservoirParameters, crustParameters, convectionParameters, plumeParameters, mantleTemperatureKelvin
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
    float4 reservoirParameters,
    float4 crustParameters,
    float4 convectionParameters,
    float4 plumeParameters,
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
        reservoirParameters, crustParameters, convectionParameters, plumeParameters,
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
        return clamp(sqrt(updatedSquared), 0.0, maximumLithosphereThickness);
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
        return clamp(updatedTotalThickness - boundaryLayerThickness, 0.0, maximumLithosphereThickness);
    }
    return clampedCrust;
}

// Applies exact energy-conserving 48-bit two-reservoir interior thermal exchange for one SCVT cell:
//   reservoirParameters  = (initialMantleTempK, minMantleTempK, mantleArealHeatCap [J/(m^2*K)], radiogenicDeltaT [K])
//   crustParameters      = (crustConductivity, boundaryLayerMinThickness, crustDiffusivity, maxLithosphereThickness)
//   convectionParameters = (convRefTempK, convRefFlux, convNusseltExp, flags: bit0=geothermal, bit1=crust, bit2=plumes)
//   plumeParameters      = (heatPipeThresholdK, heatPipeRefConductance, boundaryLayerThinningSens, lateralDiffusivity)
void applyInteriorGeothermalExchangeGpu(
    float4 reservoirParameters,
    float4 crustParameters,
    float4 convectionParameters,
    float4 plumeParameters,
    float crustSolidusTemperatureKelvin,
    GpuMaterialParameters thermoMaterial,
    uint thermoMaterialIndex,
    float surfaceDepthMeters,
    float minimumSurfaceEnthalpy,
    float maximumSurfaceEnthalpy,
    float deltaSeconds,
    inout float surfaceEnthalpyHigh,
    inout float surfaceEnthalpyLow,
    inout float mantleDeltaHigh,
    inout float mantleDeltaLow,
    inout float crustThicknessMeters,
    out float basalGeothermalFluxOut,
    inout float cumulativeRadiogenicHigh,
    inout float cumulativeRadiogenicLow,
    inout float cumulativeGeothermalHigh,
    inout float cumulativeGeothermalLow
) {
    basalGeothermalFluxOut = 0.0;
    const uint interiorFlags = uint(convectionParameters.w + 0.5);
    const bool enableGeothermal = ((interiorFlags & 1u) != 0u);
    const float mantleArealHeatCapacity = reservoirParameters.z;
    const float invVolHeatCap = thermoMaterial.heatCapacityAndConductivity.y;
    if (!enableGeothermal || deltaSeconds <= 0.0 || mantleArealHeatCapacity <= 0.0 || invVolHeatCap <= 0.0) {
        return;
    }

    const float initialMantleTemperature = reservoirParameters.x;
    const float minimumMantleTemperature = reservoirParameters.y;
    const float radiogenicDeltaKelvin = max(0.0, reservoirParameters.w);

    // 1. Add precomputed exact analytical radiogenic heating symmetrically to mantle & radiogenic ledger.
    if (radiogenicDeltaKelvin > 0.0) {
        addDoubleSingleFastMathSafe(mantleDeltaHigh, mantleDeltaLow, radiogenicDeltaKelvin);
        addDoubleSingleFastMathSafe(cumulativeRadiogenicHigh, cumulativeRadiogenicLow, radiogenicDeltaKelvin);
    }

    const float mantleTemperatureAfterRadiogenic = max(
        initialMantleTemperature + (mantleDeltaHigh + mantleDeltaLow),
        minimumMantleTemperature
    );

    // 2. Equilibrate current surface enthalpy to evaluate conductive/convective crust thickness and temperature contrast.
    const float safeDepthMeters = max(surfaceDepthMeters, 1.0e-3);
    const float preSpecificEnthalpy = (surfaceEnthalpyHigh + surfaceEnthalpyLow) / safeDepthMeters;
    float preSurfaceTemp = preSpecificEnthalpy;
    float preSolidFraction = 0.0;
    uint preMaterialSlot = thermoMaterialIndex;
    bool preLocked = false;
    equilibratePhaseFromEnthalpy(
        preSpecificEnthalpy,
        thermoMaterial,
        thermoMaterialIndex,
        preSurfaceTemp,
        preSolidFraction,
        preMaterialSlot,
        preLocked
    );

    const float previousCrustThickness = max(0.0, crustThicknessMeters);
    const float updatedCrustThickness = advanceCrustThicknessGpu(
        reservoirParameters,
        crustParameters,
        convectionParameters,
        plumeParameters,
        crustSolidusTemperatureKelvin,
        previousCrustThickness,
        mantleTemperatureAfterRadiogenic,
        preSurfaceTemp,
        preSolidFraction,
        deltaSeconds
    );
    crustThicknessMeters = updatedCrustThickness;

    const float midpointCrustThickness = 0.5 * (previousCrustThickness + updatedCrustThickness);
    const float boundaryLayerThickness = computeEffectiveBoundaryLayerThicknessGpu(
        reservoirParameters, crustParameters, convectionParameters, plumeParameters, mantleTemperatureAfterRadiogenic
    );
    const float effectiveThickness = max(midpointCrustThickness + boundaryLayerThickness, 1.0);
    const float conductiveConductance = crustParameters.x / effectiveThickness;
    const float heatPipeConductance = computePlumeHeatPipeConductanceGpu(
        convectionParameters, plumeParameters, mantleTemperatureAfterRadiogenic, midpointCrustThickness
    );
    const float conductance = conductiveConductance + heatPipeConductance;

    // 3. Exact unconditionally-stable two-reservoir exponential exchange (overflow-safe reduced heat capacity).
    const float surfaceArealHeatCapacity = safeDepthMeters / invVolHeatCap;
    const float reducedHeatCapacity =
        surfaceArealHeatCapacity / (1.0 + surfaceArealHeatCapacity / mantleArealHeatCapacity);
    const float relaxationArgument = (conductance * deltaSeconds) / max(reducedHeatCapacity, 1.0);
    const float exchangeFactor = computeOneMinusExpMinusXGpu(relaxationArgument);
    const float requestedExchangeJPerM2 =
        reducedHeatCapacity * (mantleTemperatureAfterRadiogenic - preSurfaceTemp) * exchangeFactor;

    const float maxSurfaceGainEnthalpy = max(0.0, (maximumSurfaceEnthalpy - surfaceEnthalpyHigh) - surfaceEnthalpyLow);
    const float maxSurfaceLossEnthalpy = max(0.0, (surfaceEnthalpyHigh - minimumSurfaceEnthalpy) + surfaceEnthalpyLow);
    const float maxSurfaceGainJPerM2 = maxSurfaceGainEnthalpy / invVolHeatCap;
    const float maxSurfaceLossJPerM2 = maxSurfaceLossEnthalpy / invVolHeatCap;
    const float maxMantleLossJPerM2 =
        max(0.0, mantleTemperatureAfterRadiogenic - minimumMantleTemperature) * mantleArealHeatCapacity;

    const float appliedExchangeJPerM2 = clamp(
        requestedExchangeJPerM2,
        -maxSurfaceLossJPerM2,
        min(maxSurfaceGainJPerM2, maxMantleLossJPerM2)
    );

    // 4. Symmetric 48-bit transfer: rho_s*c_p,s * delta(h*theta) + C_m * delta(T_m) == 0 identically.
    const float surfaceDepthDeltaTheta = appliedExchangeJPerM2 * invVolHeatCap;
    const float mantleDeltaFromExchange = -appliedExchangeJPerM2 / mantleArealHeatCapacity;
    if (surfaceDepthDeltaTheta != 0.0) {
        addDoubleSingleFastMathSafe(surfaceEnthalpyHigh, surfaceEnthalpyLow, surfaceDepthDeltaTheta);
        addDoubleSingleFastMathSafe(cumulativeGeothermalHigh, cumulativeGeothermalLow, surfaceDepthDeltaTheta);
    }
    if (mantleDeltaFromExchange != 0.0) {
        addDoubleSingleFastMathSafe(mantleDeltaHigh, mantleDeltaLow, mantleDeltaFromExchange);
    }
    basalGeothermalFluxOut = appliedExchangeJPerM2 / deltaSeconds;
}
