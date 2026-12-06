#include "simulation/SolarInsolationCommon.slang"

struct PlanetCellTopology {
    float4 directionAndInverseArea;
    float4 areaAndCounts;
    uint4 incidentEdgesLow;
    uint4 incidentEdgesHigh;
    float4 incidentSignsLow;
    float4 incidentSignsHigh;
};

struct PlanetCellState {
    float4 depthAndMomentum;
    float4 thermalAndRates;
    float4 substrateAndMaterial;
    float4 radiativeBudget;
    float4 doubleSingleLow;
};

struct RadiativeJumpUniforms {
    uint elementCount;
    float jumpDeltaSeconds;
    float spaceBackgroundTemperatureKelvin;
    float thermalMixedLayerReferenceDepthMeters;
    float4 sunDirectionAndSolarConstant;
    float4 seasonalDeclinationsRadians;
    float4 seasonalWeights;
    float4 solarJumpModeAndAnchor;
    float4 surfaceAnchorDirection;
};

#ifdef DERIVEAN_DXIL
ConstantBuffer<RadiativeJumpUniforms> uniforms : register(b0, space2);
StructuredBuffer<GpuMaterialParameters> materialTable : register(t0, space0);
StructuredBuffer<PlanetCellTopology> planetTopology : register(t1, space0);
RWStructuredBuffer<PlanetCellState> planetCellStates : register(u0, space1);
#else
ConstantBuffer<RadiativeJumpUniforms> uniforms;
StructuredBuffer<GpuMaterialParameters> materialTable;
StructuredBuffer<PlanetCellTopology> planetTopology;
RWStructuredBuffer<PlanetCellState> planetCellStates;
#endif

[shader("compute")]
[numthreads(64, 1, 1)]
void csMain(uint3 dispatchThreadIdentifier : SV_DispatchThreadID) {
    const uint cellIndex = dispatchThreadIdentifier.x;
    if (cellIndex >= uniforms.elementCount || uniforms.jumpDeltaSeconds <= 0.0) {
        return;
    }

    PlanetCellState cellState = planetCellStates[cellIndex];
    const uint currentMaterialIndex = min(uint(cellState.substrateAndMaterial.z + 0.5), 127u);
    const uint thermoMaterialIndex =
        resolveStoredThermodynamicMaterialIndex(cellState.doubleSingleLow.w, currentMaterialIndex, materialTable);
    const GpuMaterialParameters material = materialTable[thermoMaterialIndex];

    const float fluidDepthMeters = max(cellState.depthAndMomentum.x, 1.0e-3);
    float enthalpyHigh = cellState.thermalAndRates.x;
    float enthalpyLow = cellState.doubleSingleLow.x;
    float radiatedHigh = cellState.radiativeBudget.x;
    float radiatedLow = cellState.doubleSingleLow.y;
    float solarHigh = cellState.radiativeBudget.w;
    float solarLow = cellState.doubleSingleLow.z;
    const float initialSpecificEnthalpy = (enthalpyHigh + enthalpyLow) / fluidDepthMeters;
    const float spaceTemperature = max(uniforms.spaceBackgroundTemperatureKelvin, 0.1);
    const float minimumSpecificEnthalpy = computeMinimumSpecificEnthalpyEquivalentKelvin(material);
    const float maximumSpecificEnthalpy = computeMaximumSpecificEnthalpyEquivalentKelvin(material);

    const float3 unitNormal = planetTopology[cellIndex].directionAndInverseArea.xyz;
    const float surfaceAlbedo = computeSurfaceSolarAlbedoGpu(materialTable[currentMaterialIndex]);
    const float absorbedSolarFlux = computeJumpSolarFluxGpu(
        unitNormal,
        uniforms.sunDirectionAndSolarConstant,
        uniforms.seasonalDeclinationsRadians,
        uniforms.seasonalWeights,
        uniforms.solarJumpModeAndAnchor,
        surfaceAlbedo
    );

    float netDeltaTheta = 0.0;
    float absorbedSolarTheta = 0.0;
    float radiatedTheta = 0.0;
    computeNetRadiativeBalanceEnthalpyGpu(
        initialSpecificEnthalpy,
        material,
        fluidDepthMeters,
        absorbedSolarFlux,
        spaceTemperature,
        uniforms.jumpDeltaSeconds,
        netDeltaTheta,
        absorbedSolarTheta,
        radiatedTheta
    );

    const float minimumEnthalpy = fluidDepthMeters * min(spaceTemperature, minimumSpecificEnthalpy);
    const float maximumEnthalpy = fluidDepthMeters * maximumSpecificEnthalpy;
    applyDoubleSingleNetRadiativeBalance(
        enthalpyHigh,
        enthalpyLow,
        radiatedHigh,
        radiatedLow,
        solarHigh,
        solarLow,
        minimumEnthalpy,
        maximumEnthalpy,
        fluidDepthMeters * netDeltaTheta,
        fluidDepthMeters * absorbedSolarTheta
    );

    // Mandatory Equilibration pass: derive true T, solidFraction, and material phase from conserved enthalpy.
    const float updatedSpecificEnthalpy = clamp(
        (enthalpyHigh + enthalpyLow) / fluidDepthMeters,
        min(spaceTemperature, minimumSpecificEnthalpy),
        maximumSpecificEnthalpy
    );
    float updatedTemperature = updatedSpecificEnthalpy;
    float updatedSolidFraction = 0.0;
    uint updatedMaterialIndex = currentMaterialIndex;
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

    const float outgoingFlux = computeOutgoingRadiativeFluxWattsPerSquareMeter(
        material.opticalSurfaceAndEmission.w,
        updatedTemperature,
        spaceTemperature
    );
    const float instantaneousNetRate =
        (absorbedSolarFlux - outgoingFlux) * material.heatCapacityAndConductivity.y / fluidDepthMeters;

    if (isRheologicallyLocked) {
        cellState.depthAndMomentum.yzw = float3(0.0, 0.0, 0.0);
    }
    cellState.thermalAndRates.x = enthalpyHigh;
    cellState.thermalAndRates.y = updatedTemperature;
    cellState.thermalAndRates.w = instantaneousNetRate;
    cellState.substrateAndMaterial.y = updatedSolidFraction;
    cellState.substrateAndMaterial.z = float(updatedMaterialIndex);
    cellState.radiativeBudget.x = radiatedHigh;
    cellState.radiativeBudget.y = outgoingFlux;
    cellState.radiativeBudget.z = absorbedSolarFlux;
    cellState.radiativeBudget.w = solarHigh;
    cellState.doubleSingleLow.x = enthalpyLow;
    cellState.doubleSingleLow.y = radiatedLow;
    cellState.doubleSingleLow.z = solarLow;
    cellState.doubleSingleLow.w = float(thermoMaterialIndex);
    planetCellStates[cellIndex] = cellState;
}
