#pragma once

#include "simulation/material/GpuMaterialParameters.slang"
#include "simulation/material/PhaseMaterialIdentity.slang"
#include "simulation/material/SpecificEnthalpy.slang"
#include "simulation/radiation/ColumnRadiativeBalance.slang"

// Solves a 3x3 linear system using row-scaled Gaussian elimination with partial pivoting
// so stiffness ratios up to 1e12 across geological jumps never overflow FP32 determinants.
float3 solveLinearSystem3x3Gpu(
    float3 matrixRow0,
    float3 matrixRow1,
    float3 matrixRow2,
    float3 rightHandSide
) {
    float augmented[3][4];
    augmented[0][0] = matrixRow0.x; augmented[0][1] = matrixRow0.y; augmented[0][2] = matrixRow0.z; augmented[0][3] = rightHandSide.x;
    augmented[1][0] = matrixRow1.x; augmented[1][1] = matrixRow1.y; augmented[1][2] = matrixRow1.z; augmented[1][3] = rightHandSide.y;
    augmented[2][0] = matrixRow2.x; augmented[2][1] = matrixRow2.y; augmented[2][2] = matrixRow2.z; augmented[2][3] = rightHandSide.z;

    for (uint rowIndex = 0u; rowIndex < 3u; ++rowIndex) {
        const float rowScale = max(
            abs(augmented[rowIndex][0]),
            max(abs(augmented[rowIndex][1]), abs(augmented[rowIndex][2]))
        );
        if (rowScale > 0.0) {
            const float inverseRowScale = 1.0 / rowScale;
            augmented[rowIndex][0] *= inverseRowScale;
            augmented[rowIndex][1] *= inverseRowScale;
            augmented[rowIndex][2] *= inverseRowScale;
            augmented[rowIndex][3] *= inverseRowScale;
        }
    }

    for (uint pivotColumn = 0u; pivotColumn < 3u; ++pivotColumn) {
        uint bestRow = pivotColumn;
        float bestMagnitude = abs(augmented[pivotColumn][pivotColumn]);
        for (uint candidateRow = pivotColumn + 1u; candidateRow < 3u; ++candidateRow) {
            const float candidateMagnitude = abs(augmented[candidateRow][pivotColumn]);
            if (candidateMagnitude > bestMagnitude) {
                bestMagnitude = candidateMagnitude;
                bestRow = candidateRow;
            }
        }
        if (bestRow != pivotColumn) {
            for (uint columnIndex = pivotColumn; columnIndex < 4u; ++columnIndex) {
                const float swappedEntry = augmented[pivotColumn][columnIndex];
                augmented[pivotColumn][columnIndex] = augmented[bestRow][columnIndex];
                augmented[bestRow][columnIndex] = swappedEntry;
            }
        }
        const float pivotValue = augmented[pivotColumn][pivotColumn];
        if (abs(pivotValue) <= 1.0e-30) {
            return float3(0.0, 0.0, 0.0);
        }
        for (uint targetRow = pivotColumn + 1u; targetRow < 3u; ++targetRow) {
            const float eliminationFactor = augmented[targetRow][pivotColumn] / pivotValue;
            for (uint columnIndex = pivotColumn + 1u; columnIndex < 4u; ++columnIndex) {
                augmented[targetRow][columnIndex] -= eliminationFactor * augmented[pivotColumn][columnIndex];
            }
        }
    }

    float solution[3];
    solution[2] = augmented[2][3] / augmented[2][2];
    solution[1] = (augmented[1][3] - augmented[1][2] * solution[2]) / augmented[1][1];
    solution[0] = (augmented[0][3] - augmented[0][1] * solution[1] - augmented[0][2] * solution[2]) / augmented[0][0];
    return float3(solution[0], solution[1], solution[2]);
}

// Piecewise Voller-Prakash surface temperature T(theta) and slope dT/dtheta matching PhaseEquilibrium.slang.
void evaluateSurfaceTemperatureAndSlopeFromSpecificEnthalpyGpu(
    float specificEnthalpyEquivalentKelvin,
    GpuMaterialParameters thermodynamicMaterial,
    out float surfaceTemperatureKelvinOut,
    out float temperatureSlopeOut
) {
    const float latentTemperatureEquivalent = computeLatentTemperatureEquivalentKelvin(thermodynamicMaterial);
    if (latentTemperatureEquivalent <= 0.0) {
        surfaceTemperatureKelvinOut = max(specificEnthalpyEquivalentKelvin, 0.0);
        temperatureSlopeOut = 1.0;
        return;
    }

    const float solidHeatCapacityRatio = computeSolidSpecificHeatCapacityRatio(thermodynamicMaterial);
    const float solidusTemperatureKelvin = thermodynamicMaterial.densityAndThermodynamics.z;
    const float liquidusTemperatureKelvin = max(thermodynamicMaterial.densityAndThermodynamics.w, solidusTemperatureKelvin);
    const float solidusEnthalpy = solidHeatCapacityRatio * solidusTemperatureKelvin;
    const float liquidEnthalpyOffset =
        latentTemperatureEquivalent -
        0.5 * (1.0 - solidHeatCapacityRatio) * (solidusTemperatureKelvin + liquidusTemperatureKelvin);
    const float liquidusEnthalpy = liquidusTemperatureKelvin + liquidEnthalpyOffset;

    if (specificEnthalpyEquivalentKelvin <= solidusEnthalpy) {
        surfaceTemperatureKelvinOut = max(specificEnthalpyEquivalentKelvin / solidHeatCapacityRatio, 0.0);
        temperatureSlopeOut = 1.0 / solidHeatCapacityRatio;
        return;
    }
    if (specificEnthalpyEquivalentKelvin >= liquidusEnthalpy) {
        surfaceTemperatureKelvinOut = max(specificEnthalpyEquivalentKelvin - liquidEnthalpyOffset, 0.0);
        temperatureSlopeOut = 1.0;
        return;
    }

    const float meltingIntervalKelvin = liquidusTemperatureKelvin - solidusTemperatureKelvin;
    if (meltingIntervalKelvin <= 1.0e-4) {
        surfaceTemperatureKelvinOut = solidusTemperatureKelvin;
        temperatureSlopeOut = 0.0;
        return;
    }
    const float denominator = max(liquidusEnthalpy - solidusEnthalpy, 1.0e-6);
    const float meltFraction = clamp((specificEnthalpyEquivalentKelvin - solidusEnthalpy) / denominator, 0.0, 1.0);
    surfaceTemperatureKelvinOut = solidusTemperatureKelvin + meltFraction * meltingIntervalKelvin;
    temperatureSlopeOut = meltingIntervalKelvin / denominator;
}

// Resolves phase-coupled surface albedo and thermal emissivity matching PhaseCoupledRadiativeBalance.slang.
void resolveAtmosphereSurfaceOpticalPropertiesGpu(
    float surfaceSpecificEnthalpyEquivalentKelvin,
    GpuMaterialParameters thermodynamicMaterial,
    GpuMaterialParameters opticalMaterialWithoutPhaseTransition,
    float liquidSurfaceAlbedo,
    float solidSurfaceAlbedo,
    float liquidThermalEmissivity,
    float solidThermalEmissivity,
    bool hasFluidColumn,
    out float surfaceAlbedoOut,
    out float surfaceThermalEmissivityOut
) {
    if (!hasFluidColumn) {
        surfaceAlbedoOut = 1.0;
        surfaceThermalEmissivityOut = 0.0;
        return;
    }
    const float latentTemperatureEquivalent = computeLatentTemperatureEquivalentKelvin(thermodynamicMaterial);
    if (latentTemperatureEquivalent <= 0.0) {
        surfaceAlbedoOut = computeSurfaceSolarAlbedoGpu(opticalMaterialWithoutPhaseTransition);
        surfaceThermalEmissivityOut = clamp(opticalMaterialWithoutPhaseTransition.opticalSurfaceAndEmission.w, 0.0, 1.0);
        return;
    }

    const float solidusEnthalpy = computeSolidusSpecificEnthalpyEquivalentKelvin(thermodynamicMaterial);
    const float liquidusEnthalpy = computeLiquidusSpecificEnthalpyEquivalentKelvin(thermodynamicMaterial);
    const float lockupMeltFraction = 1.0 - kRheologicalLockupSolidFraction;
    const float enthalpyLockup = solidusEnthalpy + lockupMeltFraction * (liquidusEnthalpy - solidusEnthalpy);
    const bool isLocked = surfaceSpecificEnthalpyEquivalentKelvin <= enthalpyLockup;

    surfaceAlbedoOut = isLocked ? solidSurfaceAlbedo : liquidSurfaceAlbedo;
    surfaceThermalEmissivityOut = clamp(isLocked ? solidThermalEmissivity : liquidThermalEmissivity, 0.0, 1.0);
}

// Limits a Newton enthalpy step so no active reservoir temperature changes by more than 50% per iteration.
float computeNewtonTemperatureDampingFactorGpu(
    float3 newtonStepJoules,
    float3 temperatureSlopesWithRespectToEnergy,
    float3 candidateTemperaturesKelvin
) {
    float dampingFactor = 1.0;
    const float3 stepTemperatures = abs(newtonStepJoules * temperatureSlopesWithRespectToEnergy);
    const float3 stepLimits = 0.5 * max(candidateTemperaturesKelvin, float3(25.0, 25.0, 25.0));
    if (stepTemperatures.x > stepLimits.x) {
        dampingFactor = min(dampingFactor, stepLimits.x / stepTemperatures.x);
    }
    if (stepTemperatures.y > stepLimits.y) {
        dampingFactor = min(dampingFactor, stepLimits.y / stepTemperatures.y);
    }
    if (stepTemperatures.z > stepLimits.z) {
        dampingFactor = min(dampingFactor, stepLimits.z / stepTemperatures.z);
    }
    return dampingFactor;
}
