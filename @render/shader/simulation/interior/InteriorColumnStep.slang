#pragma once

#include "simulation/DoubleSingleCommon.slang"
#include "simulation/interior/ConductiveLid.slang"
#include "simulation/interior/GeothermalColumnBudget.slang"
#include "simulation/interior/GeothermalEnergyAccounting.slang"
#include "simulation/interior/MantlePlumes.slang"
#include "simulation/interior/RadiogenicHeating.slang"
#include "simulation/material/GpuMaterialParameters.slang"
#include "simulation/material/PhaseEquilibrium.slang"

// Applies radiogenic heating and exact energy-conserving 48-bit thermal exchange for one column:
//   reservoirParameters  = (initialMantleTempK, minMantleTempK, totalMantleArealHeatCap [J/(m^2*K)], radiogenicDeltaT [K])
//   crustParameters      = (crustConductivity, boundaryLayerMinThickness, crustDiffusivity, maxLithosphereThickness)
//   convectionParameters = (convRefTempK, convRefFlux, convNusseltExp, flags: bit0=geothermal, bit1=crust, bit2=plumes, bit3=twoLayer)
//   plumeParameters      = (heatPipeThresholdK, heatPipeRefConductance, boundaryLayerThinningSens, upperLateralDiffusivity)
//   twoLayerParameters   = (activeUpperHeatCapFraction, upperMantleRefTempK, lowerLateralDiffusivity, broadInhibitionDiffusivity)
//   inverseUpperHeatCapacitySplit = (invCuHigh12, invCuMid12, invCuLow24, initialMantleTemperatureLow)
void advanceInteriorThermalColumnGpu(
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
    const float activeUpperFraction = clamp(twoLayerParameters.x, 0.01, 1.0);
    const float mantleArealHeatCapacity = reservoirParameters.z * activeUpperFraction;
    if (deltaSeconds <= 0.0 || mantleArealHeatCapacity <= 0.0) {
        return;
    }

    const float radiogenicDeltaKelvin = max(0.0, reservoirParameters.w);
    const uint interiorFlags = uint(convectionParameters.w + 0.5);
    const bool enableGeothermal = ((interiorFlags & 1u) != 0u);
    const float invVolHeatCap = thermoMaterial.heatCapacityAndConductivity.y;
    if (!enableGeothermal || surfaceDepthMeters <= 0.0 || invVolHeatCap <= 0.0) {
        applyRadiogenicMantleHeatingGpu(
            radiogenicDeltaKelvin, mantleDeltaHigh, mantleDeltaLow, cumulativeRadiogenicHigh, cumulativeRadiogenicLow
        );
        return;
    }

    const float initialMantleTemperature = reservoirParameters.x;
    const float minimumMantleTemperature = reservoirParameters.y;
    // Use the source midpoint to estimate the coefficients held constant during this exchange.
    const float midpointMantleTemperatureKelvin = max(
        initialMantleTemperature + (mantleDeltaHigh + mantleDeltaLow + 0.5 * radiogenicDeltaKelvin),
        minimumMantleTemperature
    );

    // 2. Equilibrate current surface enthalpy to evaluate conductive/convective crust thickness and temperature contrast.
    const float preSpecificEnthalpy = (surfaceEnthalpyHigh + surfaceEnthalpyLow) / surfaceDepthMeters;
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
        midpointMantleTemperatureKelvin,
        preSurfaceTemp,
        preSolidFraction,
        deltaSeconds
    );
    crustThicknessMeters = updatedCrustThickness;

    const float midpointCrustThickness = 0.5 * (previousCrustThickness + updatedCrustThickness);
    const float boundaryLayerThickness = computeEffectiveBoundaryLayerThicknessGpu(
        crustParameters, convectionParameters, plumeParameters, twoLayerParameters, midpointMantleTemperatureKelvin
    );
    const float effectiveThickness = max(midpointCrustThickness + boundaryLayerThickness, 1.0);
    const float conductiveConductance = crustParameters.x / effectiveThickness;
    const float heatPipeConductance = computePlumeHeatPipeConductanceGpu(
        convectionParameters, plumeParameters, midpointMantleTemperatureKelvin, midpointCrustThickness
    );
    const float conductance = conductiveConductance + heatPipeConductance;

    // Distribute the analytically integrated isotope dose at its mean rate within this thermal step.
    // The piecewise exchange integrates that source as it is produced (Voller, Cross & Markatos 1987 for the enthalpy regimes).
    const float rawMantleDeltaKelvin =
        (mantleDeltaHigh + mantleDeltaLow) + inverseUpperHeatCapacitySplit.w;
    const bool isMantleAtMinimumFloor =
        (initialMantleTemperature + rawMantleDeltaKelvin <= minimumMantleTemperature);
    const float initialTemperatureContrastKelvin = isMantleAtMinimumFloor
        ? (minimumMantleTemperature - preSurfaceTemp)
        : ((initialMantleTemperature - preSurfaceTemp) + rawMantleDeltaKelvin);
    const float initialHeadroomKelvin = (initialMantleTemperature - minimumMantleTemperature) + rawMantleDeltaKelvin;
    // The contrast is bounded above by its initial value or the forced equilibrium. At that
    // equilibrium the mantle still warms, so only the initial flux can deplete the headroom.
    const float maximumHeadroomLossKelvin =
        max(0.0, conductance * initialTemperatureContrastKelvin * deltaSeconds / mantleArealHeatCapacity - radiogenicDeltaKelvin);
    // With both reservoirs at or above the floor, passive exchange and a positive source preserve that bound.
    const bool mayReachMantleFloor = radiogenicDeltaKelvin > 0.0 && conductance > 0.0 &&
        (initialHeadroomKelvin < 0.0 || preSurfaceTemp < minimumMantleTemperature) &&
        initialHeadroomKelvin < maximumHeadroomLossKelvin;
    const float requestedExchangeJPerM2 = mayReachMantleFloor
        ? computeFloorLimitedGeothermalExchangeJoulesPerSquareMeterGpu(
            thermoMaterial, thermoMaterialIndex, surfaceDepthMeters, invVolHeatCap,
            surfaceEnthalpyHigh, surfaceEnthalpyLow, minimumSurfaceEnthalpy, maximumSurfaceEnthalpy,
            mantleArealHeatCapacity, minimumMantleTemperature, initialHeadroomKelvin,
            conductance, deltaSeconds, radiogenicDeltaKelvin
        )
        : computePiecewiseGeothermalExchangeJoulesPerSquareMeterGpu(
            thermoMaterial, surfaceDepthMeters, invVolHeatCap, surfaceEnthalpyHigh, surfaceEnthalpyLow,
            mantleArealHeatCapacity, initialTemperatureContrastKelvin, conductance, deltaSeconds, radiogenicDeltaKelvin
        );

    applyRadiogenicMantleHeatingGpu(
        radiogenicDeltaKelvin, mantleDeltaHigh, mantleDeltaLow, cumulativeRadiogenicHigh, cumulativeRadiogenicLow
    );
    const float finalUncoupledMantleDeltaKelvin =
        (mantleDeltaHigh + mantleDeltaLow) + inverseUpperHeatCapacitySplit.w;
    const float maxSurfaceGainEnthalpy = max(0.0, (maximumSurfaceEnthalpy - surfaceEnthalpyHigh) - surfaceEnthalpyLow);
    const float maxSurfaceLossEnthalpy = max(0.0, (surfaceEnthalpyHigh - minimumSurfaceEnthalpy) + surfaceEnthalpyLow);
    const float maxSurfaceGainJPerM2 = maxSurfaceGainEnthalpy / invVolHeatCap;
    const float maxSurfaceLossJPerM2 = maxSurfaceLossEnthalpy / invVolHeatCap;
    const float mantleHeadroomAboveMinimumKelvin = max(
        0.0, (initialMantleTemperature - minimumMantleTemperature) + finalUncoupledMantleDeltaKelvin
    );
    const float maxMantleLossJPerM2 = mantleHeadroomAboveMinimumKelvin * mantleArealHeatCapacity;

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
