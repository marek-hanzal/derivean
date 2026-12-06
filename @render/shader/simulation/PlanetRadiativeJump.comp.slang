#include "simulation/PhaseEquilibriumCommon.slang"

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
    const uint currentMaterialIndex = min(uint(cellState.substrateAndMaterial.z + 0.5), 127u);
    const uint thermoMaterialIndex = resolveThermodynamicMaterialIndex(currentMaterialIndex, materialTable);
    const GpuMaterialParameters material = materialTable[thermoMaterialIndex];

    const float fluidDepthMeters = max(cellState.depthAndMomentum.x, 1.0e-3);
    const float initialEnthalpy = cellState.thermalAndRates.x;
    const float initialSpecificEnthalpy = initialEnthalpy / fluidDepthMeters;
    const float spaceTemperature = max(uniforms.spaceBackgroundTemperatureKelvin, 0.1);
    const float maximumSpecificEnthalpy = computeMaximumSpecificEnthalpyEquivalentKelvin(material);

    const float specificEnthalpyDrop = computeRadiativeEnthalpyDropKelvin(
        initialSpecificEnthalpy,
        material,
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
        cellState.radiativeBudget.x,
        fluidDepthMeters * specificEnthalpyDrop,
        radiativeResidual,
        cooledEnthalpy,
        appliedRadiatedEnthalpy
    );

    // Mandatory Equilibration pass: derive true T, solidFraction, and material phase from conserved enthalpy.
    const float updatedSpecificEnthalpy = clamp(
        cooledEnthalpy / fluidDepthMeters,
        spaceTemperature,
        maximumSpecificEnthalpy
    );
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
        -outgoingFlux * material.heatCapacityAndConductivity.y / fluidDepthMeters;

    if (isRheologicallyLocked) {
        cellState.depthAndMomentum.yzw = float3(0.0, 0.0, 0.0);
    }
    cellState.thermalAndRates.x = cooledEnthalpy;
    cellState.thermalAndRates.y = updatedTemperature;
    cellState.thermalAndRates.w = instantaneousCoolingRate;
    cellState.substrateAndMaterial.y = updatedSolidFraction;
    cellState.substrateAndMaterial.z = float(updatedMaterialIndex);
    cellState.radiativeBudget.x += appliedRadiatedEnthalpy;
    cellState.radiativeBudget.y = outgoingFlux;
    cellState.radiativeBudget.w = radiativeResidual;
    planetCellStates[cellIndex] = cellState;
}
