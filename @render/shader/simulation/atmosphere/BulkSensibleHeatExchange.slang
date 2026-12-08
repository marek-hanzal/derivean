#pragma once

#include "simulation/DoubleSingleCommon.slang"
#include "simulation/atmosphere/AtmosphereEnergyAccounting.slang"
#include "simulation/atmosphere/AtmosphereSurfacePhaseBridge.slang"
#include "simulation/interior/StableExponentialAndLogarithm.slang"

// Ideal-gas near-surface air density rho_air = ((m_lower + m_upper) * g) / (R_d * max(T_lower, T_min, 1 K)).
float computeAtmosphereNearSurfaceAirDensityGpu(
    float lowerLayerMassKilogramsPerSquareMeter,
    float upperLayerMassKilogramsPerSquareMeter,
    float surfaceGravityMetersPerSecondSquared,
    float specificGasConstantJoulesPerKilogramKelvin,
    float lowerLayerTemperatureKelvin,
    float minimumAtmosphereTemperatureKelvin
) {
    const float totalColumnMass =
        max(lowerLayerMassKilogramsPerSquareMeter, 0.0) + max(upperLayerMassKilogramsPerSquareMeter, 0.0);
    if (totalColumnMass <= 0.0 ||
        surfaceGravityMetersPerSecondSquared <= 0.0 ||
        specificGasConstantJoulesPerKilogramKelvin <= 0.0) {
        return 0.0;
    }
    const float effectiveTemperatureKelvin =
        max(lowerLayerTemperatureKelvin, max(minimumAtmosphereTemperatureKelvin, 1.0));
    const float surfacePressurePascals = totalColumnMass * surfaceGravityMetersPerSecondSquared;
    return surfacePressurePascals /
           (specificGasConstantJoulesPerKilogramKelvin * effectiveTemperatureKelvin);
}

// Bulk aerodynamic sensible heat conductance k_H = rho_air * c_p * C_H * sqrt(|P_1 / m_1|^2 + U_min^2)
// [W/(m^2*K)] (Garratt 1992 Ch. 4-5 & 9). Vanishes identically when lowerLayerMass <= 0 or C_H <= 0.
float computeBulkSensibleHeatConductanceGpu(
    float lowerLayerMassKilogramsPerSquareMeter,
    float upperLayerMassKilogramsPerSquareMeter,
    float3 lowerLayerMomentum,
    float lowerLayerTemperatureKelvin,
    float specificHeatCapacityJoulesPerKilogramKelvin,
    float specificGasConstantJoulesPerKilogramKelvin,
    float surfaceGravityMetersPerSecondSquared,
    float sensibleHeatTransferCoefficient,
    float minimumSurfaceWindSpeedMetersPerSecond,
    float minimumAtmosphereTemperatureKelvin
) {
    if (lowerLayerMassKilogramsPerSquareMeter <= 0.0 ||
        sensibleHeatTransferCoefficient <= 0.0 ||
        specificHeatCapacityJoulesPerKilogramKelvin <= 0.0) {
        return 0.0;
    }
    const float nearSurfaceAirDensity = computeAtmosphereNearSurfaceAirDensityGpu(
        lowerLayerMassKilogramsPerSquareMeter,
        upperLayerMassKilogramsPerSquareMeter,
        surfaceGravityMetersPerSecondSquared,
        specificGasConstantJoulesPerKilogramKelvin,
        lowerLayerTemperatureKelvin,
        minimumAtmosphereTemperatureKelvin
    );
    const float3 lowerLayerVelocity = lowerLayerMomentum / lowerLayerMassKilogramsPerSquareMeter;
    const float clampedMinimumWindSpeed = max(minimumSurfaceWindSpeedMetersPerSecond, 0.0);
    const float effectiveWindSpeed = sqrt(
        dot(lowerLayerVelocity, lowerLayerVelocity) + clampedMinimumWindSpeed * clampedMinimumWindSpeed
    );
    return nearSurfaceAirDensity *
           specificHeatCapacityJoulesPerKilogramKelvin *
           sensibleHeatTransferCoefficient *
           effectiveWindSpeed;
}

// Exact piecewise-phase closed-form bulk sensible heat exchange (Garratt 1992; Voller & Prakash 1987)
// when radiation is disabled. Integrates analytically across solid / mush (linear or isothermal) / liquid
// phase boundaries so isolated 2-reservoir transfer never overshoots thermal equilibrium for arbitrary
// step durations while conserving rho_s * c_p,s * delta(h * theta) + delta(E_lower) == 0 to 48-bit precision.
void applyClosedFormSensibleHeatExchangeGpu(
    GpuMaterialParameters thermodynamicMaterial,
    float surfaceFluidDepthMeters,
    float minimumSurfaceEnthalpy,
    float maximumSurfaceEnthalpy,
    float lowerLayerMassKilogramsPerSquareMeter,
    float upperLayerMassKilogramsPerSquareMeter,
    float3 lowerLayerMomentum,
    float specificHeatCapacityJoulesPerKilogramKelvin,
    float specificGasConstantJoulesPerKilogramKelvin,
    float surfaceGravityMetersPerSecondSquared,
    float sensibleHeatTransferCoefficient,
    float minimumSurfaceWindSpeedMetersPerSecond,
    float configuredMinimumTemperatureKelvin,
    float minimumLowerLayerEnthalpy,
    float maximumLowerLayerEnthalpy,
    float deltaSeconds,
    inout float surfaceEnthalpyHigh,
    inout float surfaceEnthalpyLow,
    inout float lowerLayerEnthalpyHigh,
    inout float lowerLayerEnthalpyLow
) {
    const float surfaceReferenceDensity = thermodynamicMaterial.densityAndThermodynamics.x;
    const float surfaceSpecificHeatCapacity = thermodynamicMaterial.heatCapacityAndConductivity.x;
    const float surfaceInverseVolumetricHeatCapacity = thermodynamicMaterial.heatCapacityAndConductivity.y;
    const float surfaceVolumetricHeatCapacity = surfaceReferenceDensity * surfaceSpecificHeatCapacity;
    const float lowerLayerHeatCapacity =
        lowerLayerMassKilogramsPerSquareMeter * specificHeatCapacityJoulesPerKilogramKelvin;
    if (deltaSeconds <= 0.0 ||
        sensibleHeatTransferCoefficient <= 0.0 ||
        surfaceFluidDepthMeters <= 0.0 ||
        surfaceVolumetricHeatCapacity <= 0.0 ||
        surfaceInverseVolumetricHeatCapacity <= 0.0 ||
        lowerLayerHeatCapacity <= 0.0) {
        return;
    }

    const float initialSurfaceSpecificEnthalpy = (surfaceEnthalpyHigh + surfaceEnthalpyLow) / surfaceFluidDepthMeters;
    float initialSurfaceTemperature = 0.0;
    float ignoredInitialSlope = 0.0;
    evaluateSurfaceTemperatureAndSlopeFromSpecificEnthalpyGpu(
        initialSurfaceSpecificEnthalpy, thermodynamicMaterial, initialSurfaceTemperature, ignoredInitialSlope
    );
    const float initialLowerTemperature = max((lowerLayerEnthalpyHigh + lowerLayerEnthalpyLow) / lowerLayerHeatCapacity, 0.0);
    const float initialTemperatureDifference = initialSurfaceTemperature - initialLowerTemperature;
    if (initialTemperatureDifference == 0.0) {
        return;
    }

    const bool coolingSurface = (initialTemperatureDifference > 0.0);
    const SurfacePhaseSegmentsGpu phaseSegments = computeSurfacePhaseSegmentsGpu(thermodynamicMaterial);
    const float solidusDepthEnthalpy = surfaceFluidDepthMeters * phaseSegments.solidusSpecificEnthalpy;
    const float liquidusDepthEnthalpy = surfaceFluidDepthMeters * phaseSegments.liquidusSpecificEnthalpy;
    const float surfaceReferenceColumnCapacity = surfaceVolumetricHeatCapacity * surfaceFluidDepthMeters;

    int segmentIndex = 2;
    if (phaseSegments.hasPhaseTransition) {
        if (coolingSurface) {
            segmentIndex = (initialSurfaceSpecificEnthalpy > phaseSegments.liquidusSpecificEnthalpy)
                ? 2
                : ((initialSurfaceSpecificEnthalpy > phaseSegments.solidusSpecificEnthalpy) ? 1 : 0);
        } else {
            segmentIndex = (initialSurfaceSpecificEnthalpy < phaseSegments.solidusSpecificEnthalpy)
                ? 0
                : ((initialSurfaceSpecificEnthalpy < phaseSegments.liquidusSpecificEnthalpy) ? 1 : 2);
        }
    }

    const uint maximumSegmentCount = phaseSegments.hasPhaseTransition ? 3u : 1u;
    float remainingSeconds = deltaSeconds;
    for (uint segmentStep = 0u; segmentStep < maximumSegmentCount && remainingSeconds > 0.0; ++segmentStep) {
        const float currentSurfaceSpecificEnthalpy = (surfaceEnthalpyHigh + surfaceEnthalpyLow) / surfaceFluidDepthMeters;
        float currentSurfaceTemperature = 0.0;
        float ignoredSlope = 0.0;
        evaluateSurfaceTemperatureAndSlopeFromSpecificEnthalpyGpu(
            currentSurfaceSpecificEnthalpy, thermodynamicMaterial, currentSurfaceTemperature, ignoredSlope
        );
        const float currentLowerTemperature = max((lowerLayerEnthalpyHigh + lowerLayerEnthalpyLow) / lowerLayerHeatCapacity, 0.0);
        const float signedTemperatureDifference = currentSurfaceTemperature - currentLowerTemperature;
        if ((coolingSurface && signedTemperatureDifference <= 0.0) ||
            (!coolingSurface && signedTemperatureDifference >= 0.0)) {
            break;
        }

        const float sensibleHeatConductance = computeBulkSensibleHeatConductanceGpu(
            lowerLayerMassKilogramsPerSquareMeter, upperLayerMassKilogramsPerSquareMeter, lowerLayerMomentum,
            currentLowerTemperature, specificHeatCapacityJoulesPerKilogramKelvin, specificGasConstantJoulesPerKilogramKelvin,
            surfaceGravityMetersPerSecondSquared, sensibleHeatTransferCoefficient, minimumSurfaceWindSpeedMetersPerSecond,
            configuredMinimumTemperatureKelvin
        );
        if (sensibleHeatConductance <= 0.0) {
            break;
        }

        float segmentSlope = 1.0;
        float segmentBoundaryDepthEnthalpy = 0.0;
        bool hasNextPhaseSegment = false;
        resolveSurfaceSensiblePhaseSegmentGpu(
            phaseSegments, segmentIndex, coolingSurface, solidusDepthEnthalpy, liquidusDepthEnthalpy,
            minimumSurfaceEnthalpy, maximumSurfaceEnthalpy,
            segmentSlope, segmentBoundaryDepthEnthalpy, hasNextPhaseSegment
        );

        // Unifies sloped segments (C_eff = harmonic(C_ref/slope, C_1)) and isothermal plateaus (slope == 0 -> C_eff = C_1).
        const float effectiveCoupledHeatCapacity =
            lowerLayerHeatCapacity / (1.0 + (lowerLayerHeatCapacity / surfaceReferenceColumnCapacity) * segmentSlope);
        const float segmentEquilibriumTransferJoules =
            effectiveCoupledHeatCapacity * abs(signedTemperatureDifference);
        const float decayArgument = (sensibleHeatConductance * remainingSeconds) / effectiveCoupledHeatCapacity;
        const float fullStepTransferJoules =
            segmentEquilibriumTransferJoules * computeOneMinusExpMinusXGpu(decayArgument);

        const float availableBoundaryDepthEnthalpy = coolingSurface
            ? max(0.0, (surfaceEnthalpyHigh - segmentBoundaryDepthEnthalpy) + surfaceEnthalpyLow)
            : max(0.0, (segmentBoundaryDepthEnthalpy - surfaceEnthalpyHigh) - surfaceEnthalpyLow);
        const float availableGlobalSurfaceDepthEnthalpy = coolingSurface
            ? max(0.0, (surfaceEnthalpyHigh - minimumSurfaceEnthalpy) + surfaceEnthalpyLow)
            : max(0.0, (maximumSurfaceEnthalpy - surfaceEnthalpyHigh) - surfaceEnthalpyLow);
        const float availableLowerEnthalpyJoules = coolingSurface
            ? max(0.0, (maximumLowerLayerEnthalpy - lowerLayerEnthalpyHigh) - lowerLayerEnthalpyLow)
            : max(0.0, (lowerLayerEnthalpyHigh - minimumLowerLayerEnthalpy) + lowerLayerEnthalpyLow);
        const float maximumGlobalDepthDelta = min(
            availableGlobalSurfaceDepthEnthalpy,
            availableLowerEnthalpyJoules * surfaceInverseVolumetricHeatCapacity
        );
        const float boundaryTransferJoules = availableBoundaryDepthEnthalpy * surfaceVolumetricHeatCapacity;
        const bool crossesPhaseBoundary =
            hasNextPhaseSegment &&
            (fullStepTransferJoules > boundaryTransferJoules) &&
            (availableBoundaryDepthEnthalpy < maximumGlobalDepthDelta);

        float desiredDepthDeltaMagnitude = 0.0;
        if (crossesPhaseBoundary) {
            const float knotFraction = (segmentEquilibriumTransferJoules > 0.0)
                ? clamp(boundaryTransferJoules / segmentEquilibriumTransferJoules, 0.0, 1.0)
                : 0.0;
            const float timeToBoundarySeconds = min(
                remainingSeconds,
                (effectiveCoupledHeatCapacity / sensibleHeatConductance) *
                    computeNegativeLogarithmOneMinusFractionGpu(knotFraction)
            );
            desiredDepthDeltaMagnitude = availableBoundaryDepthEnthalpy;
            remainingSeconds = max(0.0, remainingSeconds - timeToBoundarySeconds);
            segmentIndex += coolingSurface ? -1 : 1;
        } else {
            desiredDepthDeltaMagnitude = fullStepTransferJoules * surfaceInverseVolumetricHeatCapacity;
            remainingSeconds = 0.0;
        }

        const float appliedDepthDeltaMagnitude = clamp(desiredDepthDeltaMagnitude, 0.0, maximumGlobalDepthDelta);
        const float appliedSurfaceDepthDeltaTheta = coolingSurface ? -appliedDepthDeltaMagnitude : appliedDepthDeltaMagnitude;
        if (appliedSurfaceDepthDeltaTheta != 0.0) {
            addDoubleSingleFastMathSafe(surfaceEnthalpyHigh, surfaceEnthalpyLow, appliedSurfaceDepthDeltaTheta);
            float exactSurfaceEnergyChangeHigh = 0.0;
            float exactSurfaceEnergyChangeLow = 0.0;
            convertSurfaceDepthDeltaThetaToJoulesExactGpu(
                appliedSurfaceDepthDeltaTheta, surfaceReferenceDensity, surfaceSpecificHeatCapacity,
                exactSurfaceEnergyChangeHigh, exactSurfaceEnergyChangeLow
            );
            addDoubleSingleFastMathSafe(lowerLayerEnthalpyHigh, lowerLayerEnthalpyLow, -exactSurfaceEnergyChangeHigh);
            if (exactSurfaceEnergyChangeLow != 0.0) {
                addDoubleSingleFastMathSafe(lowerLayerEnthalpyHigh, lowerLayerEnthalpyLow, -exactSurfaceEnergyChangeLow);
            }
        }
        if (!crossesPhaseBoundary) {
            break;
        }
    }
}
