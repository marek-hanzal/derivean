#include "simulation/InteriorThermalCommon.slang"
#include "simulation/SolarInsolationCommon.slang"
#include "simulation/SurfaceThermalDepth.slang"

struct SurfaceAnchorInteriorState {
    float4 enthalpyAndColumnParameters; // x = depth*theta (high), y = depth*theta (low), z = thermalColumnDepthMeters, w = thermoMaterialIndex
    float4 mantleAndCrustState;         // x = mantleDelta (high), y = mantleDelta (low), z = crustThicknessMeters, w = currentMaterialIndex
};

struct RadiativeJumpUniforms {
    uint elementCount;
    float jumpDeltaSeconds;
    float spaceBackgroundTemperatureKelvin;
    float thermalMixedLayerReferenceDepthMeters;
    float4 sunDirectionAndSolarConstant;
    float4 solarArcPhaseParameters;
    float4 solarArcGeometryParameters;
    float4 surfaceAnchorDirection;
    float4 interiorReservoirParameters;
    float4 interiorCrustParameters;
    float4 interiorConvectionParameters;
    float4 surfaceInteriorAnchorState;
    float4 interiorPlumeParameters;
    float4 interiorTwoLayerParameters;
    float4 interiorRayleighBenardParameters;
    float4 interiorInverseHeatCapacitySplit;
    float4 interiorRayleighPhysicsParameters;
    float4 interiorDifferentiationDensityParameters;
    float4 interiorDifferentiationRateParameters;
    float4 interiorIsostasyParameters;
    float4 interiorIsostasyBoundsParameters;
};

#ifdef DERIVEAN_DXIL
ConstantBuffer<RadiativeJumpUniforms> uniforms : register(b0, space2);
StructuredBuffer<GpuMaterialParameters> materialTable : register(t0, space0);
RWStructuredBuffer<SurfaceAnchorInteriorState> surfaceAnchorInteriorState : register(u0, space1);
#else
ConstantBuffer<RadiativeJumpUniforms> uniforms;
StructuredBuffer<GpuMaterialParameters> materialTable;
RWStructuredBuffer<SurfaceAnchorInteriorState> surfaceAnchorInteriorState;
#endif

[shader("compute")]
[numthreads(1, 1, 1)]
void csMain(uint3 dispatchThreadIdentifier : SV_DispatchThreadID) {
    if (dispatchThreadIdentifier.x != 0u || uniforms.jumpDeltaSeconds <= 0.0) {
        return;
    }

    SurfaceAnchorInteriorState columnState = surfaceAnchorInteriorState[0];
    const uint currentMaterialIndex = min(uint(columnState.mantleAndCrustState.w + 0.5), 127u);
    const uint thermoMaterialIndex =
        resolveStoredThermodynamicMaterialIndex(columnState.enthalpyAndColumnParameters.w, currentMaterialIndex, materialTable);
    const GpuMaterialParameters material = materialTable[thermoMaterialIndex];

    const float columnDepthMeters = max(0.0, resolveSurfaceThermalColumnDepthMeters(
        columnState.enthalpyAndColumnParameters.z, uniforms.thermalMixedLayerReferenceDepthMeters
    ));
    const bool hasThermalColumn = columnDepthMeters > 0.0;
    float enthalpyHigh = columnState.enthalpyAndColumnParameters.x;
    float enthalpyLow = columnState.enthalpyAndColumnParameters.y;
    const float spaceTemperature = max(uniforms.spaceBackgroundTemperatureKelvin, 0.0);
    const float effectiveFloorSpecificEnthalpy = computeSpecificEnthalpyEquivalentKelvin(
        min(spaceTemperature, material.dragAndTemperatureBounds.z),
        material
    );
    const float maximumSpecificEnthalpy = computeMaximumSpecificEnthalpyEquivalentKelvin(material);
    const float minimumEnthalpy = columnDepthMeters * effectiveFloorSpecificEnthalpy;
    const float maximumEnthalpy = columnDepthMeters * maximumSpecificEnthalpy;

    uint liquidOpticalSlot = currentMaterialIndex;
    uint solidOpticalSlot = currentMaterialIndex;
    resolvePhaseOpticalMaterialIndices(
        thermoMaterialIndex,
        currentMaterialIndex,
        materialTable,
        liquidOpticalSlot,
        solidOpticalSlot
    );
    const bool applyRadiativeCooling = (uniforms.surfaceAnchorDirection.w > 0.5);
    if (hasThermalColumn && (applyRadiativeCooling || uniforms.sunDirectionAndSolarConstant.w > 0.0)) {
        const float initialSpecificEnthalpy = (enthalpyHigh + enthalpyLow) / columnDepthMeters;
        const GpuMaterialParameters liquidOpticalMaterial = materialTable[liquidOpticalSlot];
        const GpuMaterialParameters solidOpticalMaterial = materialTable[solidOpticalSlot];
        const float liquidAlbedo = computeSurfaceSolarAlbedoGpu(liquidOpticalMaterial);
        const float solidAlbedo = computeSurfaceSolarAlbedoGpu(solidOpticalMaterial);
        const float liquidThermalEmissivity = liquidOpticalMaterial.opticalSurfaceAndEmission.w;
        const float solidThermalEmissivity = solidOpticalMaterial.opticalSurfaceAndEmission.w;
        const float incidentSolarFlux = computeContinuousArcIncidentSolarFluxGpu(
            uniforms.surfaceAnchorDirection.xyz,
            uniforms.sunDirectionAndSolarConstant,
            uniforms.solarArcPhaseParameters,
            uniforms.solarArcGeometryParameters
        );

        float netDeltaTheta = 0.0;
        float absorbedSolarTheta = 0.0;
        float radiatedTheta = 0.0;
        computePhaseCoupledRadiativeBalanceGpu(
            initialSpecificEnthalpy,
            material,
            material,
            columnDepthMeters,
            incidentSolarFlux,
            liquidAlbedo,
            solidAlbedo,
            liquidThermalEmissivity,
            solidThermalEmissivity,
            applyRadiativeCooling,
            spaceTemperature,
            uniforms.jumpDeltaSeconds,
            netDeltaTheta,
            absorbedSolarTheta,
            radiatedTheta
        );

        float dummyRadiatedHigh = 0.0;
        float dummyRadiatedLow = 0.0;
        float dummySolarHigh = 0.0;
        float dummySolarLow = 0.0;
        applyDoubleSingleNetRadiativeBalance(
            enthalpyHigh,
            enthalpyLow,
            dummyRadiatedHigh,
            dummyRadiatedLow,
            dummySolarHigh,
            dummySolarLow,
            minimumEnthalpy,
            maximumEnthalpy,
            columnDepthMeters * netDeltaTheta,
            columnDepthMeters * absorbedSolarTheta,
            applyRadiativeCooling
        );
    }

    float mantleDeltaHigh = columnState.mantleAndCrustState.x;
    float mantleDeltaLow = columnState.mantleAndCrustState.y;
    float crustThicknessMeters = columnState.mantleAndCrustState.z;
    float basalGeothermalFlux = 0.0;
    float dummyRadiogenicHigh = 0.0;
    float dummyRadiogenicLow = 0.0;
    float dummyGeothermalHigh = 0.0;
    float dummyGeothermalLow = 0.0;
    // The shared interior step accepts zero depth and evolves mantle radiogenic heating without basal exchange.
    advanceInteriorThermalColumnGpu(
        uniforms.interiorReservoirParameters,
        uniforms.interiorCrustParameters,
        uniforms.interiorConvectionParameters,
        uniforms.interiorPlumeParameters,
        uniforms.interiorTwoLayerParameters,
        uniforms.interiorInverseHeatCapacitySplit,
        uniforms.surfaceInteriorAnchorState.z,
        material,
        thermoMaterialIndex,
        columnDepthMeters,
        minimumEnthalpy,
        maximumEnthalpy,
        uniforms.jumpDeltaSeconds,
        enthalpyHigh,
        enthalpyLow,
        mantleDeltaHigh,
        mantleDeltaLow,
        crustThicknessMeters,
        basalGeothermalFlux,
        dummyRadiogenicHigh,
        dummyRadiogenicLow,
        dummyGeothermalHigh,
        dummyGeothermalLow
    );

    uint updatedMaterialIndex = currentMaterialIndex;
    if (hasThermalColumn) {
        const float updatedSpecificEnthalpy = clamp(
            (enthalpyHigh + enthalpyLow) / columnDepthMeters,
            effectiveFloorSpecificEnthalpy,
            maximumSpecificEnthalpy
        );
        float updatedTemperature = updatedSpecificEnthalpy;
        float updatedSolidFraction = 0.0;
        bool isRheologicallyLocked = false;
        equilibratePhaseFromEnthalpy(
            updatedSpecificEnthalpy,
            material,
            thermoMaterialIndex,
            updatedTemperature,
            updatedSolidFraction,
            updatedMaterialIndex,
            isRheologicallyLocked
        );
        if (isRheologicallyLocked) {
            updatedMaterialIndex = solidOpticalSlot;
        }
    }

    columnState.enthalpyAndColumnParameters = float4(
        enthalpyHigh,
        enthalpyLow,
        columnDepthMeters,
        float(thermoMaterialIndex)
    );
    columnState.mantleAndCrustState = float4(
        mantleDeltaHigh,
        mantleDeltaLow,
        crustThicknessMeters,
        float(updatedMaterialIndex)
    );
    surfaceAnchorInteriorState[0] = columnState;
}
