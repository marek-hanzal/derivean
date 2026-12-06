#include "simulation/PhaseEquilibriumCommon.slang"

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
    const uint currentMaterialIndex = min(uint(cellState.substrateAndMaterial.y + 0.5), 127u);
    const uint thermoMaterialIndex = resolveThermodynamicMaterialIndex(currentMaterialIndex, materialTable);
    const GpuMaterialParameters material = materialTable[thermoMaterialIndex];

    const float fluidDepthMeters = max(cellState.depthMomentumTemperature.x, 1.0e-3);
    const float thermalLayerDepthMeters = max(fluidDepthMeters, uniforms.thermalMixedLayerReferenceDepthMeters);
    const float initialEnthalpy = cellState.enthalpyAndRates.x;
    const float initialSpecificEnthalpy = initialEnthalpy / fluidDepthMeters;
    const float spaceTemperature = max(uniforms.spaceBackgroundTemperatureKelvin, 0.1);
    const float maximumSpecificEnthalpy = computeMaximumSpecificEnthalpyEquivalentKelvin(material);

    const float specificEnthalpyDrop = computeRadiativeEnthalpyDropKelvin(
        initialSpecificEnthalpy,
        material,
        thermalLayerDepthMeters,
        spaceTemperature,
        uniforms.jumpDeltaSeconds
    );

    const float minimumEnthalpy = fluidDepthMeters * spaceTemperature;
    const float cooledEnthalpy = max(minimumEnthalpy, initialEnthalpy - fluidDepthMeters * specificEnthalpyDrop);
    const float appliedRadiatedEnthalpy = max(0.0, initialEnthalpy - cooledEnthalpy);
    const float updatedSpecificEnthalpy = clamp(
        cooledEnthalpy / fluidDepthMeters,
        spaceTemperature,
        maximumSpecificEnthalpy
    );

    // Mandatory Equilibration pass: derive true T, solidFraction, and material phase from conserved enthalpy.
    float updatedTemperature = updatedSpecificEnthalpy;
    float updatedSolidFraction = 0.0;
    uint updatedMaterialIndex = currentMaterialIndex;
    bool isRheologicallyLocked = false;
    equilibratePhaseFromEnthalpy(
        updatedSpecificEnthalpy,
        material,
        currentMaterialIndex,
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
    const float instantaneousCoolingRate =
        -outgoingFlux * material.heatCapacityAndConductivity.y / thermalLayerDepthMeters;

    if (isRheologicallyLocked) {
        cellState.depthMomentumTemperature.yz = float2(0.0, 0.0);
    }
    cellState.depthMomentumTemperature.w = updatedTemperature;
    cellState.enthalpyAndRates.x = cooledEnthalpy;
    cellState.enthalpyAndRates.z = instantaneousCoolingRate;
    cellState.enthalpyAndRates.w = updatedSolidFraction;
    cellState.substrateAndMaterial.y = float(updatedMaterialIndex);
    cellState.substrateAndMaterial.w += appliedRadiatedEnthalpy;
    surfaceCellStates[flatIndex] = cellState;
}
