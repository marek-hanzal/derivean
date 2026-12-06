#include "simulation/SolarInsolationCommon.slang"

struct SurfaceCellState {
    float4 depthMomentumTemperature;   // x = fluidDepth, y = momentumEast, z = momentumNorth, w = temperatureKelvin
    float4 enthalpyAndRates;           // x = depth*T (high), y = dh/dt, z = dT/dt, w = solidFraction
    float4 substrateAndMaterial;       // x = bedrockElevation, y = gpuMaterialIndex, z = poreMoisture, w = cumulativeRadiatedDepthT (high)
    float4 precisionAndThermodynamics; // x = depth*T (low), y = cumulativeRadiated (low), z = thermoMaterialIndex, w = thermalColumnDepthMeters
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
    const uint thermoMaterialIndex =
        resolveStoredThermodynamicMaterialIndex(cellState.precisionAndThermodynamics.z, currentMaterialIndex, materialTable);
    const GpuMaterialParameters material = materialTable[thermoMaterialIndex];

    const float fluidDepthMeters = max(cellState.depthMomentumTemperature.x, 1.0e-3);
    // Physical planetary mixed-layer thermal column depth (Cyriac et al., #85), independent of local AMR wave depth.
    const float thermalLayerDepthMeters = max(
        (cellState.precisionAndThermodynamics.w > 0.0)
            ? cellState.precisionAndThermodynamics.w
            : uniforms.thermalMixedLayerReferenceDepthMeters,
        1.0e-3
    );
    float enthalpyHigh = cellState.enthalpyAndRates.x;
    float enthalpyLow = cellState.precisionAndThermodynamics.x;
    float netRadiatedHigh = cellState.substrateAndMaterial.w;
    float netRadiatedLow = cellState.precisionAndThermodynamics.y;
    const float initialSpecificEnthalpy = (enthalpyHigh + enthalpyLow) / fluidDepthMeters;
    const float spaceTemperature = max(uniforms.spaceBackgroundTemperatureKelvin, 0.1);
    const float minimumSpecificEnthalpy = computeMinimumSpecificEnthalpyEquivalentKelvin(material);
    const float maximumSpecificEnthalpy = computeMaximumSpecificEnthalpyEquivalentKelvin(material);

    uint liquidOpticalSlot = currentMaterialIndex;
    uint solidOpticalSlot = currentMaterialIndex;
    resolvePhaseOpticalMaterialIndices(thermoMaterialIndex, liquidOpticalSlot, solidOpticalSlot);
    const float liquidAlbedo = computeSurfaceSolarAlbedoGpu(materialTable[liquidOpticalSlot]);
    const float solidAlbedo = computeSurfaceSolarAlbedoGpu(materialTable[solidOpticalSlot]);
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
        thermalLayerDepthMeters,
        incidentSolarFlux,
        liquidAlbedo,
        solidAlbedo,
        spaceTemperature,
        uniforms.jumpDeltaSeconds,
        netDeltaTheta,
        absorbedSolarTheta,
        radiatedTheta
    );

    // 48-bit double-single surface radiative update (#86): preserves tiny 60 Hz transfers on cold solid crust
    // and eliminates FP32 rounding bias on hot molten columns while keeping enthalpy + netRadiated == initial exact.
    const float minEnthalpy = fluidDepthMeters * min(spaceTemperature, minimumSpecificEnthalpy);
    const float maxEnthalpy = fluidDepthMeters * maximumSpecificEnthalpy;
    const float maxDropAvailable = max(0.0, (enthalpyHigh - minEnthalpy) + enthalpyLow);
    const float maxGainAvailable = max(0.0, (maxEnthalpy - enthalpyHigh) - enthalpyLow);
    const float appliedNetDelta = clamp(fluidDepthMeters * netDeltaTheta, -maxDropAvailable, maxGainAvailable);
    if (appliedNetDelta != 0.0) {
        addDoubleSingleFastMathSafe(enthalpyHigh, enthalpyLow, appliedNetDelta);
        addDoubleSingleFastMathSafe(netRadiatedHigh, netRadiatedLow, -appliedNetDelta);
    }

    const float updatedSpecificEnthalpy = clamp(
        (enthalpyHigh + enthalpyLow) / fluidDepthMeters,
        min(spaceTemperature, minimumSpecificEnthalpy),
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
    const float meanAbsorbedSolarFlux =
        (material.heatCapacityAndConductivity.y > 0.0 && uniforms.jumpDeltaSeconds > 0.0)
            ? ((absorbedSolarTheta * thermalLayerDepthMeters) / (material.heatCapacityAndConductivity.y * uniforms.jumpDeltaSeconds))
            : 0.0;
    const float instantaneousNetRate =
        (meanAbsorbedSolarFlux - outgoingFlux) * material.heatCapacityAndConductivity.y / thermalLayerDepthMeters;

    if (isRheologicallyLocked) {
        cellState.depthMomentumTemperature.yz = float2(0.0, 0.0);
    }
    cellState.depthMomentumTemperature.w = updatedTemperature;
    cellState.enthalpyAndRates.x = enthalpyHigh;
    cellState.enthalpyAndRates.z = instantaneousNetRate;
    cellState.enthalpyAndRates.w = updatedSolidFraction;
    cellState.substrateAndMaterial.y = float(updatedMaterialIndex);
    cellState.substrateAndMaterial.w = netRadiatedHigh;
    cellState.precisionAndThermodynamics.x = enthalpyLow;
    cellState.precisionAndThermodynamics.y = netRadiatedLow;
    cellState.precisionAndThermodynamics.z = float(thermoMaterialIndex);
    cellState.precisionAndThermodynamics.w = thermalLayerDepthMeters;
    surfaceCellStates[flatIndex] = cellState;
}
