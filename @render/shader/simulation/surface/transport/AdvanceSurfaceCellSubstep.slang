#pragma once

#include "simulation/surface/transport/SurfaceConservedFlux.slang"
#include "simulation/SurfaceCellState.slang"
#include "simulation/material/SpecificEnthalpy.slang"
#include "simulation/material/PhaseEquilibrium.slang"
#include "simulation/DoubleSingleCommon.slang"
#include "simulation/ContinuumViscosity.slang"
#include "simulation/math/CoriolisRotation.slang"
#include "simulation/radiation/RadiativeBudgetArithmetic.slang"

SurfaceCellState advanceSurfaceCellSubstep(
    SurfaceCellState centerState,
    CompactStencilCell centerStencil,
    CompactStencilCell eastNeighbor,
    CompactStencilCell westNeighbor,
    CompactStencilCell northNeighbor,
    CompactStencilCell southNeighbor,
    float centerDonorOutflowScale,
    float eastDonorOutflowScale,
    float westDonorOutflowScale,
    float northDonorOutflowScale,
    float southDonorOutflowScale,
    float inverseSpacing,
    float stepSeconds,
    float gravity,
    float minimumTurbulentDragCoefficient,
    float coriolisParameter,
    StructuredBuffer<GpuMaterialParameters> materialTable
) {
    const uint currentMaterialIndex = min(uint(centerState.substrateAndMaterial.y + 0.5), 127u);
    const uint thermodynamicMaterialIndex =
        resolveStoredThermodynamicMaterialIndex(centerState.precisionAndThermodynamics.z, currentMaterialIndex, materialTable);
    const GpuMaterialParameters material = materialTable[thermodynamicMaterialIndex];
    const float centerDepth = max(centerState.depthMomentumTemperature.x, 0.0);

    float eastLeftPressure, eastRightPressure;
    float westLeftPressure, westRightPressure;
    float northLeftPressure, northRightPressure;
    float southLeftPressure, southRightPressure;
    float eastLowerEnthalpyFlux, westLowerEnthalpyFlux, northLowerEnthalpyFlux, southLowerEnthalpyFlux;
    const float4 fluxEast = computeInterfaceFlux(
        centerStencil, eastNeighbor, true, gravity, centerDonorOutflowScale, eastDonorOutflowScale,
        eastLeftPressure, eastRightPressure, eastLowerEnthalpyFlux
    );
    const float4 fluxWest = computeInterfaceFlux(
        westNeighbor, centerStencil, true, gravity, westDonorOutflowScale, centerDonorOutflowScale,
        westLeftPressure, westRightPressure, westLowerEnthalpyFlux
    );
    const float4 fluxNorth = computeInterfaceFlux(
        centerStencil, northNeighbor, false, gravity, centerDonorOutflowScale, northDonorOutflowScale,
        northLeftPressure, northRightPressure, northLowerEnthalpyFlux
    );
    const float4 fluxSouth = computeInterfaceFlux(
        southNeighbor, centerStencil, false, gravity, southDonorOutflowScale, centerDonorOutflowScale,
        southLeftPressure, southRightPressure, southLowerEnthalpyFlux
    );

    const float depthRate = ((fluxWest.x - fluxEast.x) + (fluxSouth.x - fluxNorth.x)) * inverseSpacing;
    const float momentumEastRate =
        (((fluxWest.y - westRightPressure) - (fluxEast.y - eastLeftPressure)) + (fluxSouth.z - fluxNorth.z)) * inverseSpacing;
    const float momentumNorthRate =
        ((fluxWest.z - fluxEast.z) + ((fluxSouth.y - southRightPressure) - (fluxNorth.y - northLeftPressure))) * inverseSpacing;
    const float enthalpyRate = ((fluxWest.w - fluxEast.w) + (fluxSouth.w - fluxNorth.w)) * inverseSpacing;
    const float lowerEnthalpyRate =
        ((westLowerEnthalpyFlux - eastLowerEnthalpyFlux) + (southLowerEnthalpyFlux - northLowerEnthalpyFlux)) * inverseSpacing;

    // Shared donor-sum outflow limiting guarantees centerDepth + stepSeconds * depthRate >= 0;
    // max(0.0, ...) guards only against signed -0.0 without injecting fluid mass (Zalesak 1979, #131).
    const float updatedDepth = max(0.0, centerDepth + stepSeconds * depthRate);
    float conservedEnthalpyHigh = centerState.enthalpyAndRates.x;
    float conservedEnthalpyLow = 0.0;
    // Save the upper update's roundoff before adding both the stored and transported thermal residuals.
    addDoubleSingleFastMathSafe(conservedEnthalpyHigh, conservedEnthalpyLow, stepSeconds * enthalpyRate);
    addDoubleSingleFastMathSafe(
        conservedEnthalpyHigh,
        conservedEnthalpyLow,
        centerState.precisionAndThermodynamics.x + stepSeconds * lowerEnthalpyRate
    );

    float updatedTemperature = centerState.depthMomentumTemperature.w;
    float updatedSolidFraction = centerState.enthalpyAndRates.w;
    uint updatedMaterialIndex = currentMaterialIndex;
    bool isRheologicallyLocked = (updatedSolidFraction >= kRheologicalLockupSolidFraction);
    float specificEnthalpyBeforeResistance = 0.0;
    float maximumSpecificEnthalpy = 0.0;
    if (updatedDepth > 0.0) {
        const float rawSpecificEnthalpy = (conservedEnthalpyHigh + conservedEnthalpyLow) / updatedDepth;
        const float minimumSpecificEnthalpy = computeMinimumSpecificEnthalpyEquivalentKelvin(material);
        maximumSpecificEnthalpy = computeMaximumSpecificEnthalpyEquivalentKelvin(material);
        specificEnthalpyBeforeResistance = clamp(
            rawSpecificEnthalpy,
            minimumSpecificEnthalpy,
            maximumSpecificEnthalpy
        );
        if (specificEnthalpyBeforeResistance != rawSpecificEnthalpy) {
            conservedEnthalpyHigh = updatedDepth * specificEnthalpyBeforeResistance;
            conservedEnthalpyLow = 0.0;
        }

        // Mandatory Equilibration pass: derive true temperature, solidFraction, and material phase from conserved enthalpy.
        equilibratePhaseFromEnthalpy(
            specificEnthalpyBeforeResistance,
            material,
            thermodynamicMaterialIndex,
            updatedTemperature,
            updatedSolidFraction,
            updatedMaterialIndex,
            isRheologicallyLocked
        );
        updatedMaterialIndex = preserveDifferentiatedSolidMaterialIndex(
            currentMaterialIndex,
            centerState.enthalpyAndRates.w,
            updatedMaterialIndex,
            isRheologicallyLocked, materialTable
        );
    } else {
        conservedEnthalpyHigh = 0.0;
        conservedEnthalpyLow = 0.0;
    }
    float updatedMomentumEast = 0.0;
    float updatedMomentumNorth = 0.0;
    if (!isRheologicallyLocked && updatedDepth > kDryDepthThresholdMeters) {
        updatedMomentumEast = centerState.depthMomentumTemperature.y + stepSeconds * momentumEastRate;
        updatedMomentumNorth = centerState.depthMomentumTemperature.z + stepSeconds * momentumNorthRate;

        // Slice 3: Energy-conserving local f-plane Coriolis rotation (f = 2 * Omega * sin(latitude)).
        if (coriolisParameter != 0.0) {
            const float rotationAngle = coriolisParameter * stepSeconds;
            float cosineAngle, sineAngle;
            computeCoriolisRotationCoefficients(rotationAngle, cosineAngle, sineAngle);
            const float rotatedMomentumEast = cosineAngle * updatedMomentumEast + sineAngle * updatedMomentumNorth;
            const float rotatedMomentumNorth = -sineAngle * updatedMomentumEast + cosineAngle * updatedMomentumNorth;
            updatedMomentumEast = rotatedMomentumEast;
            updatedMomentumNorth = rotatedMomentumNorth;
        }

        const float viscosity = evaluateSuspensionViscosityPascalSeconds(material, thermodynamicMaterialIndex, updatedTemperature, updatedSolidFraction);
        const float kinematicViscosity = viscosity * material.densityAndThermodynamics.y;
        const float inverseDragDepth = 1.0 / max(updatedDepth, kVelocityDivisionDepthFloorMeters);
        const float flowSpeed =
            sqrt(updatedMomentumEast * updatedMomentumEast + updatedMomentumNorth * updatedMomentumNorth) * inverseDragDepth;
        const float dragCoefficient = max(minimumTurbulentDragCoefficient, material.dragAndTemperatureBounds.x);
        const float molecularDrag = 3.0 * kinematicViscosity * inverseDragDepth * inverseDragDepth;
        const float turbulentDrag = dragCoefficient * flowSpeed * inverseDragDepth;
        const float dampingScale = 1.0 / (1.0 + stepSeconds * (molecularDrag + turbulentDrag));

        const float2 momentumBeforeResistance = float2(updatedMomentumEast, updatedMomentumNorth);
        updatedMomentumEast *= dampingScale;
        updatedMomentumNorth *= dampingScale;

        // Savage & Hutter (1989) Coulomb basal friction for granular materials (sand, snow, avalanches).
        const float coulombTangent = material.dragAndTemperatureBounds.y;
        if (coulombTangent > 0.0 && flowSpeed > 0.0) {
            const float dampedSpeed = flowSpeed * dampingScale;
            const float coulombDeceleration = coulombTangent * gravity * stepSeconds;
            const float granularScale = (dampedSpeed <= coulombDeceleration) ? 0.0 : ((dampedSpeed - coulombDeceleration) / dampedSpeed);
            updatedMomentumEast *= granularScale;
            updatedMomentumNorth *= granularScale;
        }

        // Cantwell (2022), Chapters 6–7: work dissipated by local resistance heats the column.
        // The difference of squares uses the momenta before and after damping, excluding Coriolis rotation.
        const float2 momentumAfterResistance = float2(updatedMomentumEast, updatedMomentumNorth);
        const float dissipatedDepthEnthalpy = dot(
            momentumBeforeResistance - momentumAfterResistance,
            momentumBeforeResistance + momentumAfterResistance
        ) / (2.0 * updatedDepth * material.heatCapacityAndConductivity.x);
        if (dissipatedDepthEnthalpy > 0.0) {
            const float availableDepthEnthalpy = -computeDoubleSingleProductResidual(
                conservedEnthalpyHigh, conservedEnthalpyLow, updatedDepth, maximumSpecificEnthalpy
            );
            addDoubleSingleFastMathSafe(
                conservedEnthalpyHigh, conservedEnthalpyLow, min(dissipatedDepthEnthalpy, max(0.0, availableDepthEnthalpy))
            );
            const float heatedSpecificEnthalpy = min(
                maximumSpecificEnthalpy, (conservedEnthalpyHigh + conservedEnthalpyLow) / updatedDepth
            );
            if (heatedSpecificEnthalpy != specificEnthalpyBeforeResistance) {
                equilibratePhaseFromEnthalpy(
                    heatedSpecificEnthalpy, material, thermodynamicMaterialIndex, updatedTemperature,
                    updatedSolidFraction, updatedMaterialIndex, isRheologicallyLocked
                );
            }
        }
    }

    // DXIL precise (docs/credits.md) keeps both temperature samples rounded to FP32 before
    // subtraction, whether the preceding substep is fused or loaded from the surface buffer.
#ifdef DERIVEAN_DXIL
    precise
#endif
    const float temperatureRateKelvinPerSecond =
        (updatedTemperature - centerState.depthMomentumTemperature.w) / max(stepSeconds, 1.0e-5);
    SurfaceCellState outputState = centerState;
    outputState.depthMomentumTemperature = float4(updatedDepth, updatedMomentumEast, updatedMomentumNorth, updatedTemperature);
    outputState.enthalpyAndRates = float4(conservedEnthalpyHigh, depthRate, temperatureRateKelvinPerSecond, updatedSolidFraction);
    outputState.substrateAndMaterial = float4(
        centerState.substrateAndMaterial.x,
        float(updatedMaterialIndex),
        centerState.substrateAndMaterial.z,
        centerState.substrateAndMaterial.w
    );
    outputState.precisionAndThermodynamics = float4(
        conservedEnthalpyLow,
        centerState.precisionAndThermodynamics.y,
        float(thermodynamicMaterialIndex),
        centerState.precisionAndThermodynamics.w
    );
    return outputState;
}
