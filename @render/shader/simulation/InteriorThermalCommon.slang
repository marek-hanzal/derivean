#pragma once
// Cohesive Slice 4.1 + 4.2b deep interior mantle reservoir, 4-isotope radiogenic heating, 2-layer emergent Rayleigh-Benard
// convection & Turing lateral inhibition, heat-pipe, and continuous Stefan growth/erosion in 48-bit double-single precision (475 lines).
// References: Rayleigh (1916); Malkus & Veronis (1958); Chandrasekhar (1961); Turing (1952); Solomatov (1995, 2000); Turcotte & Schubert (2014); Korenaga (2008); Dye (2012); Sleep (1990); Schubert et al. (2001); Moore & Webb (2013); Corless & Jeffrey (2002).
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
    float4 crustParameters,
    float4 convectionParameters,
    float4 plumeParameters,
    float4 twoLayerParameters,
    float mantleTemperatureKelvin
) {
    const float baseThickness = max(crustParameters.y, 1.0);
    const uint interiorFlags = uint(convectionParameters.w + 0.5);
    const bool enablePlumes = ((interiorFlags & 4u) != 0u);
    const float thinningSensitivity = plumeParameters.z;
    if (!enablePlumes || thinningSensitivity <= 0.0) {
        return baseThickness;
    }
    const float referenceTemperatureKelvin = twoLayerParameters.y;
    const float anomalyKelvin = mantleTemperatureKelvin - referenceTemperatureKelvin;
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
    const float normalizedExcess = excessAboveThreshold / 150.0;
    return referenceConductance * normalizedExcess * normalizedExcess * lithosphereTransmission;
}

float computePassiveMantleEdgeDiffusiveFluxGpu(
    float diffusivitySquareMetersPerSecond,
    float firstScalarKelvin,
    float secondScalarKelvin,
    float edgeLengthMeters,
    float centerDistanceMeters,
    float minimumIncidentAreaSquareMeters,
    float deltaSeconds
) {
    if (diffusivitySquareMetersPerSecond <= 0.0 ||
        edgeLengthMeters <= 0.0 || centerDistanceMeters <= 0.0 || deltaSeconds <= 0.0) {
        return 0.0;
    }
    const float geometricFactor = edgeLengthMeters / max(centerDistanceMeters, 1.0);
    float effectiveDiffusivity = diffusivitySquareMetersPerSecond;
    if (minimumIncidentAreaSquareMeters > 0.0) {
        const float maxStableDiffusivity =
            (0.18 * minimumIncidentAreaSquareMeters) / max(6.0 * geometricFactor * deltaSeconds, 1.0e-12);
        effectiveDiffusivity = min(effectiveDiffusivity, maxStableDiffusivity);
    }
    return geometricFactor * effectiveDiffusivity * (firstScalarKelvin - secondScalarKelvin);
}

void advanceBroadInhibitionRelaxationGpu(
    float4 twoLayerParameters,
    float4 rayleighBenardParameters,
    float upperMantleDeltaHigh,
    float upperMantleDeltaLow,
    float deltaSeconds,
    inout float broadUpperMantleDeltaHigh,
    inout float broadUpperMantleDeltaLow
) {
    const float broadDiffusivity = twoLayerParameters.w;
    const float broadLengthMeters = rayleighBenardParameters.x;
    if (deltaSeconds <= 0.0 || broadDiffusivity <= 0.0 || broadLengthMeters <= 0.0) {
        return;
    }
    const float safeLength = max(broadLengthMeters, 1.0);
    const float inverseTau = broadDiffusivity / (safeLength * safeLength);
    const float relaxationFactor = computeOneMinusExpMinusXGpu(inverseTau * deltaSeconds);
    const float deltaDifference =
        (upperMantleDeltaHigh - broadUpperMantleDeltaHigh) +
        (upperMantleDeltaLow - broadUpperMantleDeltaLow);
    const float broadIncrement = relaxationFactor * deltaDifference;
    if (broadIncrement != 0.0) {
        addDoubleSingleFastMathSafe(broadUpperMantleDeltaHigh, broadUpperMantleDeltaLow, broadIncrement);
    }
}

void advanceTwoLayerRayleighBenardVerticalExchangeGpu(
    float4 reservoirParameters,
    float4 twoLayerParameters,
    float4 rayleighBenardParameters,
    float4 rayleighPhysicsParameters,
    float broadUpperMantleDeltaHigh,
    float broadUpperMantleDeltaLow,
    float deltaSeconds,
    inout float upperMantleDeltaHigh,
    inout float upperMantleDeltaLow,
    inout float lowerMantleDeltaHigh,
    inout float lowerMantleDeltaLow
) {
    const float totalHeatCapacity = reservoirParameters.z;
    const float upperFraction = clamp(twoLayerParameters.x, 0.01, 0.99);
    const float lowerFraction = 1.0 - upperFraction;
    const float rayleighPrefactor = rayleighBenardParameters.y;
    const float plumeConductanceRef = rayleighBenardParameters.z;
    const float plumeConductanceMax = max(rayleighBenardParameters.w, 0.0);
    if (deltaSeconds <= 0.0 || totalHeatCapacity <= 0.0 || rayleighPrefactor <= 0.0 || plumeConductanceRef <= 0.0) {
        return;
    }
    const float upperDelta = upperMantleDeltaHigh + upperMantleDeltaLow;
    const float lowerDelta = lowerMantleDeltaHigh + lowerMantleDeltaLow;
    const float broadDelta = broadUpperMantleDeltaHigh + broadUpperMantleDeltaLow;
    const float verticalDeltaT = (lowerMantleDeltaHigh - upperMantleDeltaHigh) + (lowerMantleDeltaLow - upperMantleDeltaLow);
    const float upperReferenceDelta = twoLayerParameters.y - reservoirParameters.x;
    const float regionalPlumeHeating = max(broadDelta - upperReferenceDelta, 0.0);
    const float inhibitionExcess = max(rayleighPhysicsParameters.w - 1.0, 0.0);
    const float buoyancyAnomaly =
        ((upperMantleDeltaHigh - broadUpperMantleDeltaHigh) + (upperMantleDeltaLow - broadUpperMantleDeltaLow)) -
        inhibitionExcess * regionalPlumeHeating;
    if (verticalDeltaT <= 0.0 || buoyancyAnomaly <= 0.0) {
        return;
    }
    // Physical local Rayleigh number with Frank-Kamenetskii viscosity (Rayleigh 1916; Chandrasekhar 1961; Solomatov 2000).
    const float upperTemp = reservoirParameters.x + upperDelta;
    const float viscScale = max(rayleighPhysicsParameters.y, 1.0);
    const float viscosityFactor = exp(clamp((twoLayerParameters.y - upperTemp) / viscScale, -6.0, 6.0));
    const float localRayleigh = (rayleighPrefactor * verticalDeltaT) / viscosityFactor;
    const float criticalRayleigh = max(rayleighPhysicsParameters.x, 1.0);
    if (localRayleigh <= criticalRayleigh) {
        return;
    }
    // Malkus-Veronis linear onset crossing over to Nu ~ Ra^(1/3) at high supercriticality.
    const float supercriticalEpsilon = (localRayleigh - criticalRayleigh) / criticalRayleigh;
    const float rayleighSupercriticality =
        supercriticalEpsilon / (1.0 + pow(supercriticalEpsilon, 2.0 / 3.0));
    const float anomalyScale = max(rayleighPhysicsParameters.z, 1.0);
    const float normalizedAnomaly = buoyancyAnomaly / anomalyScale;
    const float conduitConductance = min(
        rayleighSupercriticality * plumeConductanceRef * normalizedAnomaly,
        plumeConductanceMax
    );
    if (conduitConductance <= 0.0) {
        return;
    }
    const float reducedHeatCapacity = upperFraction * lowerFraction * totalHeatCapacity;
    const float relaxationFactor =
        computeOneMinusExpMinusXGpu((conduitConductance * deltaSeconds) / max(reducedHeatCapacity, 1.0));
    const float exchangeDelta = verticalDeltaT * relaxationFactor;
    const float upperIncrement = lowerFraction * exchangeDelta;
    const float lowerDecrement = upperFraction * exchangeDelta;
    if (upperIncrement != 0.0) {
        addDoubleSingleFastMathSafe(upperMantleDeltaHigh, upperMantleDeltaLow, upperIncrement);
    }
    if (lowerDecrement != 0.0) {
        addDoubleSingleFastMathSafe(lowerMantleDeltaHigh, lowerMantleDeltaLow, -lowerDecrement);
    }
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

// Fast-math-safe 12-bit mantissa truncation so 12-bit x 12-bit products fit exactly in IEEE-754 FP32 (24 bits).
float truncateFloatMantissa12Gpu(float value) {
    return asfloat(asuint(value) & 0xFFFFF000u);
}

// Subtracts exact surface energy (surfaceDepthDeltaTheta * rho_s * c_p,s) / C_u from 48-bit (mantleDeltaHigh, Low)
// using fast-math-safe 12x12-bit exact products so multi-kyr 2-layer GPU closure stays < 1e-11.
void subtractFastMathSafeSurfaceEnergyFromMantleGpu(
    float surfaceDepthDeltaTheta,
    float volumetricHeatCapacity,
    float4 inverseUpperHeatCapacitySplit,
    inout float mantleDeltaHigh,
    inout float mantleDeltaLow
) {
    const float sHi = truncateFloatMantissa12Gpu(surfaceDepthDeltaTheta);
    const float sLo = surfaceDepthDeltaTheta - sHi;
    const float vHi = truncateFloatMantissa12Gpu(volumetricHeatCapacity);
    const float vLo = volumetricHeatCapacity - vHi;

    const float e0 = sHi * vHi;
    const float eRem = (sHi * vLo + sLo * vHi) + (sLo * vLo);
    const float e0Hi = truncateFloatMantissa12Gpu(e0);
    const float e0Lo = e0 - e0Hi;
    const float eRemHi = truncateFloatMantissa12Gpu(eRem);
    const float eRemLo = eRem - eRemHi;

    const float invHi = inverseUpperHeatCapacitySplit.x;
    const float invMid = inverseUpperHeatCapacitySplit.y;
    const float invLow = inverseUpperHeatCapacitySplit.z;

    addDoubleSingleFastMathSafe(mantleDeltaHigh, mantleDeltaLow, -e0Hi * invHi);
    addDoubleSingleFastMathSafe(mantleDeltaHigh, mantleDeltaLow, -e0Lo * invHi);
    addDoubleSingleFastMathSafe(mantleDeltaHigh, mantleDeltaLow, -e0Hi * invMid);
    addDoubleSingleFastMathSafe(mantleDeltaHigh, mantleDeltaLow, -e0Lo * invMid);
    addDoubleSingleFastMathSafe(mantleDeltaHigh, mantleDeltaLow, -e0 * invLow);
    addDoubleSingleFastMathSafe(mantleDeltaHigh, mantleDeltaLow, -eRemHi * invHi);
    addDoubleSingleFastMathSafe(mantleDeltaHigh, mantleDeltaLow, -eRemLo * invHi);
    addDoubleSingleFastMathSafe(mantleDeltaHigh, mantleDeltaLow, -eRem * invMid);
}

// Applies exact energy-conserving 48-bit two-reservoir interior thermal exchange for one SCVT cell:
//   reservoirParameters  = (initialMantleTempK, minMantleTempK, totalMantleArealHeatCap [J/(m^2*K)], radiogenicDeltaT [K])
//   crustParameters      = (crustConductivity, boundaryLayerMinThickness, crustDiffusivity, maxLithosphereThickness)
//   convectionParameters = (convRefTempK, convRefFlux, convNusseltExp, flags: bit0=geothermal, bit1=crust, bit2=plumes, bit3=twoLayer)
//   plumeParameters      = (heatPipeThresholdK, heatPipeRefConductance, boundaryLayerThinningSens, upperLateralDiffusivity)
//   twoLayerParameters   = (activeUpperHeatCapFraction, upperMantleRefTempK, lowerLateralDiffusivity, broadInhibitionDiffusivity)
//   inverseUpperHeatCapacitySplit = (invCuHigh12, invCuMid12, invCuLow24, 0)
void applyInteriorGeothermalExchangeGpu(
    float4 reservoirParameters,
    float4 crustParameters,
    float4 convectionParameters,
    float4 plumeParameters,
    float4 twoLayerParameters,
    float4 inverseUpperHeatCapacitySplit,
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
    const float activeUpperFraction = clamp(twoLayerParameters.x, 0.01, 1.0);
    const float mantleArealHeatCapacity = reservoirParameters.z * activeUpperFraction;
    const float invVolHeatCap = thermoMaterial.heatCapacityAndConductivity.y;
    if (!enableGeothermal || deltaSeconds <= 0.0 || mantleArealHeatCapacity <= 0.0 || invVolHeatCap <= 0.0) {
        return;
    }

    const float initialMantleTemperature = reservoirParameters.x;
    const float minimumMantleTemperature = reservoirParameters.y;
    const float radiogenicDeltaKelvin = max(0.0, reservoirParameters.w);

    // 1. Add precomputed exact analytical radiogenic heating symmetrically to upper mantle & radiogenic ledger.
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
        crustParameters,
        convectionParameters,
        plumeParameters,
        twoLayerParameters,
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
        crustParameters, convectionParameters, plumeParameters, twoLayerParameters, mantleTemperatureAfterRadiogenic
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

    // 4. Symmetric 48-bit transfer: rho_s*c_p,s * delta(h*theta) + C_u * delta(T_u) == 0 to < 1e-11 even under fast-math.
    const float surfaceDepthDeltaTheta = appliedExchangeJPerM2 * invVolHeatCap;
    const float volumetricHeatCapacity =
        thermoMaterial.densityAndThermodynamics.x * thermoMaterial.heatCapacityAndConductivity.x;
    if (surfaceDepthDeltaTheta != 0.0) {
        addDoubleSingleFastMathSafe(surfaceEnthalpyHigh, surfaceEnthalpyLow, surfaceDepthDeltaTheta);
        addDoubleSingleFastMathSafe(cumulativeGeothermalHigh, cumulativeGeothermalLow, surfaceDepthDeltaTheta);
        subtractFastMathSafeSurfaceEnergyFromMantleGpu(
            surfaceDepthDeltaTheta,
            volumetricHeatCapacity,
            inverseUpperHeatCapacitySplit,
            mantleDeltaHigh,
            mantleDeltaLow
        );
    }
    basalGeothermalFluxOut = appliedExchangeJPerM2 / deltaSeconds;
}
