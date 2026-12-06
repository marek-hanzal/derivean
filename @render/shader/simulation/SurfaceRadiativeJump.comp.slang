#include "simulation/RadiativeTransferCommon.slang"

struct GpuMaterialParameters {
    float4 densityAndThermodynamics;
    float4 rheologyParameters;
    float4 dragAndTemperatureBounds;
    float4 opticalSurfaceAndEmission;
    float4 heatCapacityAndConductivity;
};

struct SurfaceCellState {
    float4 depthMomentumTemperature; // x = fluidDepth, y = momentumEast, z = momentumNorth, w = temperatureKelvin
    float4 enthalpyAndRates;         // x = depth*T, y = dh/dt, z = dT/dt, w = solidFraction
    float4 substrateAndMaterial;     // x = bedrockElevation, y = gpuMaterialIndex, z = poreMoisture, w = cumulativeRadiatedDepthT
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
RWStructuredBuffer<SurfaceCellState> surfaceCellStates : register(u0, space1);
#else
ConstantBuffer<RadiativeJumpUniforms> uniforms;
StructuredBuffer<GpuMaterialParameters> materialTable;
RWStructuredBuffer<SurfaceCellState> surfaceCellStates;
#endif

static const uint kDomainDimension = 512u;
static const uint kCellsPerDomain = 512u * 512u;

[shader("compute")]
[numthreads(8, 8, 1)]
void csMain(uint3 dispatchThreadIdentifier : SV_DispatchThreadID) {
    const uint eastIndex = dispatchThreadIdentifier.x;
    const uint northIndex = dispatchThreadIdentifier.y;
    const uint domainIndex = dispatchThreadIdentifier.z;
    if (eastIndex >= kDomainDimension || northIndex >= kDomainDimension || domainIndex >= 4u ||
        uniforms.jumpDeltaSeconds <= 0.0) {
        return;
    }

    const uint flatIndex = domainIndex * kCellsPerDomain + northIndex * kDomainDimension + eastIndex;
    SurfaceCellState cellState = surfaceCellStates[flatIndex];
    const uint materialIndex = min(uint(cellState.substrateAndMaterial.y + 0.5), 127u);
    const GpuMaterialParameters material = materialTable[materialIndex];

    const float fluidDepthMeters = max(cellState.depthMomentumTemperature.x, 1.0e-3);
    const float thermalLayerDepthMeters = max(fluidDepthMeters, uniforms.thermalMixedLayerReferenceDepthMeters);
    const float initialEnthalpy = cellState.enthalpyAndRates.x;
    const float initialTemperature = cellState.depthMomentumTemperature.w;
    const float spaceTemperature = max(uniforms.spaceBackgroundTemperatureKelvin, 0.1);

    const float temperatureDrop = computeRadiativeTemperatureDropKelvin(
        initialTemperature,
        material.opticalSurfaceAndEmission.w,
        material.heatCapacityAndConductivity.y,
        thermalLayerDepthMeters,
        spaceTemperature,
        uniforms.jumpDeltaSeconds
    );

    const float minimumEnthalpy = fluidDepthMeters * spaceTemperature;
    const float cooledEnthalpy = max(minimumEnthalpy, initialEnthalpy - fluidDepthMeters * temperatureDrop);
    const float appliedRadiatedEnthalpy = max(0.0, initialEnthalpy - cooledEnthalpy);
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
        -outgoingFlux * material.heatCapacityAndConductivity.y / thermalLayerDepthMeters;

    cellState.depthMomentumTemperature.w = updatedTemperature;
    cellState.enthalpyAndRates.x = cooledEnthalpy;
    cellState.enthalpyAndRates.z = instantaneousCoolingRate;
    cellState.substrateAndMaterial.w += appliedRadiatedEnthalpy;
    surfaceCellStates[flatIndex] = cellState;
}
