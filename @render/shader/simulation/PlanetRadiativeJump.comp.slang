#include "simulation/RadiativeTransferCommon.slang"

struct GpuMaterialParameters {
    float4 densityAndThermodynamics;
    float4 rheologyParameters;
    float4 dragAndTemperatureBounds;
    float4 opticalSurfaceAndEmission;
    float4 heatCapacityAndConductivity;
};

struct PlanetCellState {
    float4 depthAndMomentum;
    float4 thermalAndRates;
    float4 substrateAndMaterial;
    float4 radiativeBudget;
};

struct RadiativeJumpUniforms {
    uint elementCount;
    float jumpDeltaSeconds;
    float spaceBackgroundTemperatureKelvin;
    float thermalMixedLayerReferenceDepthMeters;
};

#ifdef DERIVEAN_DXIL
ConstantBuffer<RadiativeJumpUniforms> uniforms : register(b0, space2);
StructuredBuffer<GpuMaterialParameters> materialTable : register(t0, space0);
RWStructuredBuffer<PlanetCellState> planetCellStates : register(u0, space1);
#else
ConstantBuffer<RadiativeJumpUniforms> uniforms;
StructuredBuffer<GpuMaterialParameters> materialTable;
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
    const uint materialIndex = min(uint(cellState.substrateAndMaterial.z + 0.5), 127u);
    const GpuMaterialParameters material = materialTable[materialIndex];

    const float fluidDepthMeters = max(cellState.depthAndMomentum.x, 1.0e-3);
    const float initialEnthalpy = cellState.thermalAndRates.x;
    const float initialTemperature = cellState.thermalAndRates.y;
    const float spaceTemperature = max(uniforms.spaceBackgroundTemperatureKelvin, 0.1);

    const float temperatureDrop = computeRadiativeTemperatureDropKelvin(
        initialTemperature,
        material.opticalSurfaceAndEmission.w,
        material.heatCapacityAndConductivity.y,
        fluidDepthMeters,
        spaceTemperature,
        uniforms.jumpDeltaSeconds
    );

    const float minimumEnthalpy = fluidDepthMeters * spaceTemperature;
    float radiativeResidual = cellState.radiativeBudget.w;
    float cooledEnthalpy = initialEnthalpy;
    float appliedRadiatedEnthalpy = 0.0;
    applyCompensatedRadiativeCooling(
        initialEnthalpy,
        minimumEnthalpy,
        fluidDepthMeters * temperatureDrop,
        radiativeResidual,
        cooledEnthalpy,
        appliedRadiatedEnthalpy
    );
    const float updatedTemperature = clamp(
        cooledEnthalpy / fluidDepthMeters,
        spaceTemperature,
        material.dragAndTemperatureBounds.w
    );
    const float outgoingFlux = computeOutgoingRadiativeFluxWattsPerSquareMeter(
        material.opticalSurfaceAndEmission.w,
        updatedTemperature,
        spaceTemperature
    );
    const float instantaneousCoolingRate =
        -outgoingFlux * material.heatCapacityAndConductivity.y / fluidDepthMeters;

    cellState.thermalAndRates.x = cooledEnthalpy;
    cellState.thermalAndRates.y = updatedTemperature;
    cellState.thermalAndRates.w = instantaneousCoolingRate;
    cellState.radiativeBudget.x += appliedRadiatedEnthalpy;
    cellState.radiativeBudget.y = outgoingFlux;
    cellState.radiativeBudget.w = radiativeResidual;
    planetCellStates[cellIndex] = cellState;
}
