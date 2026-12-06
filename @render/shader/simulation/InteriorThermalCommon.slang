#pragma once
// Slice 4.1: Deep interior mantle thermal reservoir, 4-isotope radiogenic heating, conductive/convective
// crust heat flux, and Stefan crustal growth in 48-bit double-single precision (Turcotte & Schubert 2014;
// Korenaga 2008; Dye 2012).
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

float computeConvectiveEquilibriumCrustThicknessGpu(
    float4 crustParameters,
    float4 convectionParameters,
    float mantleTemperatureKelvin,
    float surfaceTemperatureKelvin
) {
    const float crustConductivity = crustParameters.x;
    const float boundaryLayerThickness = crustParameters.y;
    const float maximumLithosphereThickness = crustParameters.w;
    const float convectiveReferenceTemperature = convectionParameters.x;
    const float convectiveReferenceFlux = convectionParameters.y;
    const float convectiveExponent = convectionParameters.z;

    const float temperatureContrast = max(mantleTemperatureKelvin - surfaceTemperatureKelvin, 1.0);
    const float referenceContrast = max(convectiveReferenceTemperature - 300.0, 1.0);
    const float normalizedContrast = temperatureContrast / referenceContrast;
    const float convectiveFlux = max(convectiveReferenceFlux * pow(normalizedContrast, convectiveExponent), 1.0e-5);
    const float rawThickness = (crustConductivity * temperatureContrast) / convectiveFlux - boundaryLayerThickness;
    return clamp(rawThickness, 0.0, maximumLithosphereThickness);
}

float advanceCrustThicknessGpu(
    float4 crustParameters,
    float4 convectionParameters,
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
    if (surfaceSolidFraction < kRheologicalLockupSolidFraction) {
        return sqrt(max(0.0, currentSquared - twoKappaDt));
    }

    const float equilibriumThickness = computeConvectiveEquilibriumCrustThicknessGpu(
        crustParameters, convectionParameters, mantleTemperatureKelvin, surfaceTemperatureKelvin
    );
    const float equilibriumSquared = equilibriumThickness * equilibriumThickness;
    if (equilibriumSquared <= 1.0e-6) {
        return 0.0;
    }
    const float relaxationFactor = computeOneMinusExpMinusXGpu(twoKappaDt / equilibriumSquared);
    const float updatedSquared = max(0.0, currentSquared + (equilibriumSquared - currentSquared) * relaxationFactor);
    return clamp(sqrt(updatedSquared), 0.0, maximumLithosphereThickness);
}

// Applies exact energy-conserving 48-bit two-reservoir interior thermal exchange for one SCVT cell:
//   reservoirParameters  = (initialMantleTempK, minMantleTempK, mantleArealHeatCap [J/(m^2*K)], radiogenicDeltaT [K])
//   crustParameters      = (crustConductivity, boundaryLayerMinThickness, crustDiffusivity, maxLithosphereThickness)
//   convectionParameters = (convRefTempK, convRefFlux, convNusseltExp, flags: bit0=enableGeothermal, bit1=enableCrustGrowth)
void applyInteriorGeothermalExchangeGpu(
    float4 reservoirParameters,
    float4 crustParameters,
    float4 convectionParameters,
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
        crustParameters,
        convectionParameters,
        previousCrustThickness,
        mantleTemperatureAfterRadiogenic,
        preSurfaceTemp,
        preSolidFraction,
        deltaSeconds
    );
    crustThicknessMeters = updatedCrustThickness;

    const float midpointCrustThickness = 0.5 * (previousCrustThickness + updatedCrustThickness);
    const float effectiveThickness = max(midpointCrustThickness + max(crustParameters.y, 1.0), 1.0);
    const float conductance = crustParameters.x / effectiveThickness;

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
