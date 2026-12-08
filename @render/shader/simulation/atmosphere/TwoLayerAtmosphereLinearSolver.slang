#pragma once

#include "simulation/atmosphere/AtmosphereSurfacePhaseBridge.slang"
#include "simulation/radiation/RadiativeEquilibrium.slang"

// Solves a 3x3 linear system using row-scaled Gaussian elimination with partial pivoting
// so stiffness ratios up to 1e12 across geological jumps never overflow FP32 determinants.
// Returns false if any pivot is singular or the resulting solution is non-finite.
bool solveLinearSystem3x3Gpu(
    float3 matrixRow0,
    float3 matrixRow1,
    float3 matrixRow2,
    float3 rightHandSide,
    out float3 solutionOut
) {
    solutionOut = float3(0.0, 0.0, 0.0);
    float augmented[3][4];
    augmented[0][0] = matrixRow0.x; augmented[0][1] = matrixRow0.y; augmented[0][2] = matrixRow0.z; augmented[0][3] = rightHandSide.x;
    augmented[1][0] = matrixRow1.x; augmented[1][1] = matrixRow1.y; augmented[1][2] = matrixRow1.z; augmented[1][3] = rightHandSide.y;
    augmented[2][0] = matrixRow2.x; augmented[2][1] = matrixRow2.y; augmented[2][2] = matrixRow2.z; augmented[2][3] = rightHandSide.z;

    for (uint rowIndex = 0u; rowIndex < 3u; ++rowIndex) {
        const float rowScale = max(
            abs(augmented[rowIndex][0]),
            max(abs(augmented[rowIndex][1]), abs(augmented[rowIndex][2]))
        );
        if (rowScale <= 1.0e-30) {
            return false;
        }
        const float inverseRowScale = 1.0 / rowScale;
        augmented[rowIndex][0] *= inverseRowScale;
        augmented[rowIndex][1] *= inverseRowScale;
        augmented[rowIndex][2] *= inverseRowScale;
        augmented[rowIndex][3] *= inverseRowScale;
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
            return false;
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
    const float3 solvedVector = float3(solution[0], solution[1], solution[2]);
    if (!(abs(solvedVector.x) < 1.0e38 && abs(solvedVector.y) < 1.0e38 && abs(solvedVector.z) < 1.0e38)) {
        return false;
    }
    solutionOut = solvedVector;
    return true;
}

// Limits a Newton enthalpy step asymmetrically (50% cooling to preserve positivity, 100% warming with
// >= 50 K floor for cold starts) using effective slopes that stay strictly positive on isothermal plateaus.
float computeNewtonTemperatureDampingFactorGpu(
    float3 newtonStepJoules,
    float3 effectiveDampingSlopesWithRespectToEnergy,
    float3 candidateTemperaturesKelvin,
    bool surfaceActive,
    SurfacePhaseSegmentsGpu surfacePhaseSegments,
    float currentSurfaceSpecificEnthalpy,
    float inverseSurfaceColumnHeatCapacity
) {
    float dampingFactor = 1.0;
    const float3 signedStepTemperatures = newtonStepJoules * effectiveDampingSlopesWithRespectToEnergy;
    const float3 coolingLimits = 0.5 * max(candidateTemperaturesKelvin, float3(25.0, 25.0, 25.0));
    const float3 warmingLimits = 1.0 * max(candidateTemperaturesKelvin, float3(50.0, 50.0, 50.0));
    const float3 stepLimits = float3(
        (signedStepTemperatures.x < 0.0) ? coolingLimits.x : warmingLimits.x,
        (signedStepTemperatures.y < 0.0) ? coolingLimits.y : warmingLimits.y,
        (signedStepTemperatures.z < 0.0) ? coolingLimits.z : warmingLimits.z
    );
    const float3 stepMagnitudes = abs(signedStepTemperatures);
    if (stepMagnitudes.x > stepLimits.x) {
        dampingFactor = min(dampingFactor, stepLimits.x / stepMagnitudes.x);
    }
    if (stepMagnitudes.y > stepLimits.y) {
        dampingFactor = min(dampingFactor, stepLimits.y / stepMagnitudes.y);
    }
    if (stepMagnitudes.z > stepLimits.z) {
        dampingFactor = min(dampingFactor, stepLimits.z / stepMagnitudes.z);
    }

    // Prevent Newton from jumping completely over an isothermal phase plateau without sampling it.
    if (surfaceActive && surfacePhaseSegments.hasIsothermalPlateau) {
        const float fullSurfaceSpecificEnthalpyStep = newtonStepJoules.x * inverseSurfaceColumnHeatCapacity;
        const float proposedSpecificEnthalpy =
            currentSurfaceSpecificEnthalpy + dampingFactor * fullSurfaceSpecificEnthalpyStep;
        const bool jumpsOverPlateauUpward =
            (currentSurfaceSpecificEnthalpy < surfacePhaseSegments.solidusSpecificEnthalpy) &&
            (proposedSpecificEnthalpy > surfacePhaseSegments.liquidusSpecificEnthalpy);
        const bool jumpsOverPlateauDownward =
            (currentSurfaceSpecificEnthalpy > surfacePhaseSegments.liquidusSpecificEnthalpy) &&
            (proposedSpecificEnthalpy < surfacePhaseSegments.solidusSpecificEnthalpy);
        if ((jumpsOverPlateauUpward || jumpsOverPlateauDownward) && abs(fullSurfaceSpecificEnthalpyStep) > 1.0e-12) {
            const float plateauMidpointSpecificEnthalpy =
                0.5 * (surfacePhaseSegments.solidusSpecificEnthalpy + surfacePhaseSegments.liquidusSpecificEnthalpy);
            const float targetFraction =
                (plateauMidpointSpecificEnthalpy - currentSurfaceSpecificEnthalpy) / fullSurfaceSpecificEnthalpyStep;
            dampingFactor = min(dampingFactor, clamp(targetFraction, 0.05, 1.0));
        }
    }
    return dampingFactor;
}

// Assembles the 3x3 Backward Euler Jacobian (respecting active box-constraint clamps) and solves
// J * newtonStep = -projectedResidual, returning false on a singular or non-finite solve.
bool solveTwoLayerBackwardEulerNewtonStepGpu(
    bool surfaceActive,
    bool lowerActive,
    bool upperActive,
    bool surfaceClamped,
    bool lowerClamped,
    bool upperClamped,
    bool applyLongwaveExchange,
    float3 candidateTemperaturesKelvin,
    float3 temperatureSlopesWithRespectToEnergy,
    float3 longwaveJacobianSurfaceRow,
    float3 longwaveJacobianLowerRow,
    float3 longwaveJacobianUpperRow,
    float sensibleHeatConductance,
    float convectiveConductance,
    float exnerPressureRatio,
    float substepDeltaSeconds,
    float3 projectedResidual,
    out float3 newtonStepOut
) {
    const float3 radiationSlopes = applyLongwaveExchange
        ? (4.0 * kStefanBoltzmannConstantWattsPerSquareMeterKelvinFourth * float3(
              surfaceActive ? (candidateTemperaturesKelvin.x * candidateTemperaturesKelvin.x * candidateTemperaturesKelvin.x) : 0.0,
              lowerActive ? (candidateTemperaturesKelvin.y * candidateTemperaturesKelvin.y * candidateTemperaturesKelvin.y) : 0.0,
              upperActive ? (candidateTemperaturesKelvin.z * candidateTemperaturesKelvin.z * candidateTemperaturesKelvin.z) : 0.0))
        : float3(0.0, 0.0, 0.0);
    const float3 fluxDerivativeSurfaceRow =
        longwaveJacobianSurfaceRow * radiationSlopes + float3(sensibleHeatConductance, -sensibleHeatConductance, 0.0);
    const float3 fluxDerivativeLowerRow =
        longwaveJacobianLowerRow * radiationSlopes +
        float3(-sensibleHeatConductance, sensibleHeatConductance + convectiveConductance * exnerPressureRatio, -convectiveConductance);
    const float3 fluxDerivativeUpperRow =
        longwaveJacobianUpperRow * radiationSlopes +
        float3(0.0, -convectiveConductance * exnerPressureRatio, convectiveConductance);
    const float3 jacobianRow0 = !surfaceClamped
        ? (float3(1.0, 0.0, 0.0) + substepDeltaSeconds * (fluxDerivativeSurfaceRow * temperatureSlopesWithRespectToEnergy))
        : float3(1.0, 0.0, 0.0);
    const float3 jacobianRow1 = !lowerClamped
        ? (float3(0.0, 1.0, 0.0) + substepDeltaSeconds * (fluxDerivativeLowerRow * temperatureSlopesWithRespectToEnergy))
        : float3(0.0, 1.0, 0.0);
    const float3 jacobianRow2 = !upperClamped
        ? (float3(0.0, 0.0, 1.0) + substepDeltaSeconds * (fluxDerivativeUpperRow * temperatureSlopesWithRespectToEnergy))
        : float3(0.0, 0.0, 1.0);
    return solveLinearSystem3x3Gpu(jacobianRow0, jacobianRow1, jacobianRow2, -projectedResidual, newtonStepOut);
}
