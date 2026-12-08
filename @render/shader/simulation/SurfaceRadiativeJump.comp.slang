// Cohesive 4-domain GPU surface radiative cooling, group-shared anchor solar insolation, and basal geothermal exchange shader (290 lines).
#include "simulation/InteriorThermalCommon.slang"
#include "simulation/SolarInsolationCommon.slang"
#include "simulation/SurfaceThermalDepth.slang"

struct SurfaceCellState {
    float4 depthMomentumTemperature;   // x = fluidDepth, y = momentumEast, z = momentumNorth, w = temperatureKelvin
    float4 enthalpyAndRates;           // x = depth*T (high), y = dh/dt, z = dT/dt, w = solidFraction
    float4 substrateAndMaterial;       // x = bedrockElevation, y = gpuMaterialIndex, z = poreMoisture, w = cumulativeRadiatedDepthT (high)
    float4 precisionAndThermodynamics; // x = depth*T (low), y = cumulativeRadiated (low), z = thermoMaterialIndex, w = thermalColumnDepthMeters
};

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
StructuredBuffer<SurfaceAnchorInteriorState> surfaceAnchorInteriorState : register(t1, space0);
RWStructuredBuffer<SurfaceCellState> surfaceCellStates : register(u0, space1);
#else
ConstantBuffer<RadiativeJumpUniforms> uniforms;
StructuredBuffer<GpuMaterialParameters> materialTable;
StructuredBuffer<SurfaceAnchorInteriorState> surfaceAnchorInteriorState;
RWStructuredBuffer<SurfaceCellState> surfaceCellStates;
#endif

static const uint kDomainDimension = 512u;
static const uint kCellsPerDomain = 512u * 512u;

// Anchor incident solar flux is identical for all 256 threads in a threadgroup; computing it once per group
// removes 255x redundant GPU quadrature evaluations across the 1,048,576-cell 4-domain surface grid (#79, #130).
groupshared float sharedAnchorIncidentSolarFlux;

[shader("compute")]
[numthreads(16, 16, 1)]
void csMain(
    uint3 dispatchThreadIdentifier : SV_DispatchThreadID,
    uint groupThreadIndex : SV_GroupIndex
) {
    if (uniforms.jumpDeltaSeconds <= 0.0) {
        return;
    }
    const bool applyRadiativeCooling = (uniforms.surfaceAnchorDirection.w > 0.5);
    if (groupThreadIndex == 0u) {
        sharedAnchorIncidentSolarFlux = computeContinuousArcIncidentSolarFluxGpu(
            uniforms.surfaceAnchorDirection.xyz,
            uniforms.sunDirectionAndSolarConstant,
            uniforms.solarArcPhaseParameters,
            uniforms.solarArcGeometryParameters
        );
    }
    GroupMemoryBarrierWithGroupSync();

    const uint eastIndex = dispatchThreadIdentifier.x;
    const uint northIndex = dispatchThreadIdentifier.y;
    const uint domainIndex = dispatchThreadIdentifier.z;
    if (eastIndex >= kDomainDimension || northIndex >= kDomainDimension || domainIndex >= 4u) {
        return;
    }

    const uint flatIndex = domainIndex * kCellsPerDomain + northIndex * kDomainDimension + eastIndex;
    SurfaceCellState cellState = surfaceCellStates[flatIndex];
    const float fluidDepthMeters = cellState.depthMomentumTemperature.x;
    if (fluidDepthMeters <= 0.0) {
        // A dry bed retains its substrate phase, temperature, and heat ledger. The mobile reservoir is empty.
        cellState.depthMomentumTemperature.xyz = float3(0.0, 0.0, 0.0);
        cellState.enthalpyAndRates.xz = float2(0.0, 0.0);
        cellState.precisionAndThermodynamics.x = 0.0;
        surfaceCellStates[flatIndex] = cellState;
        return;
    }
    // Physical planetary mixed-layer thermal column depth (Cyriac et al., #85), independent of local AMR wave depth.
    const float thermalLayerDepthMeters = resolveSurfaceThermalColumnDepthMeters(
        cellState.precisionAndThermodynamics.w, uniforms.thermalMixedLayerReferenceDepthMeters
    );
    if (thermalLayerDepthMeters <= 0.0) {
        // With no thermal reservoir, leave the mobile state and its accumulated energy unchanged.
        cellState.enthalpyAndRates.z = 0.0;
        surfaceCellStates[flatIndex] = cellState;
        return;
    }
    const uint currentMaterialIndex = min(uint(cellState.substrateAndMaterial.y + 0.5), 127u);
    const uint thermoMaterialIndex =
        resolveStoredThermodynamicMaterialIndex(cellState.precisionAndThermodynamics.z, currentMaterialIndex, materialTable);
    const GpuMaterialParameters material = materialTable[thermoMaterialIndex];
    float enthalpyHigh = cellState.enthalpyAndRates.x;
    float enthalpyLow = cellState.precisionAndThermodynamics.x;
    float netRadiatedHigh = cellState.substrateAndMaterial.w;
    float netRadiatedLow = cellState.precisionAndThermodynamics.y;
    const float initialSpecificEnthalpy = (enthalpyHigh + enthalpyLow) / fluidDepthMeters;
    const float spaceTemperature = max(uniforms.spaceBackgroundTemperatureKelvin, 0.0);
    const float effectiveFloorSpecificEnthalpy = computeSpecificEnthalpyEquivalentKelvin(
        min(spaceTemperature, material.dragAndTemperatureBounds.z),
        material
    );
    const float maximumSpecificEnthalpy = computeMaximumSpecificEnthalpyEquivalentKelvin(material);

    float netDeltaTheta = 0.0;
    float absorbedSolarTheta = 0.0;
    float radiatedTheta = 0.0;
    if (applyRadiativeCooling || uniforms.sunDirectionAndSolarConstant.w > 0.0) {
        uint liquidOpticalSlot = currentMaterialIndex;
        uint solidOpticalSlot = currentMaterialIndex;
        resolvePhaseOpticalMaterialIndices(
            thermoMaterialIndex,
            currentMaterialIndex,
            materialTable,
            liquidOpticalSlot,
            solidOpticalSlot
        );
        const GpuMaterialParameters liquidOpticalMaterial = materialTable[liquidOpticalSlot];
        const GpuMaterialParameters solidOpticalMaterial = materialTable[solidOpticalSlot];
        const float liquidAlbedo = computeSurfaceSolarAlbedoGpu(liquidOpticalMaterial);
        const float solidAlbedo = computeSurfaceSolarAlbedoGpu(solidOpticalMaterial);
        const float liquidThermalEmissivity = liquidOpticalMaterial.opticalSurfaceAndEmission.w;
        const float solidThermalEmissivity = solidOpticalMaterial.opticalSurfaceAndEmission.w;
        const float incidentSolarFlux = sharedAnchorIncidentSolarFlux;

        computePhaseCoupledRadiativeBalanceGpu(
            initialSpecificEnthalpy,
            material,
            material,
            thermalLayerDepthMeters,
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
    }

    // 48-bit double-single surface radiative + deep-interior geothermal update (#86, #87, #93):
    // preserves tiny 60 Hz transfers and keeps landed surface columns locked to the hosting planet cell.
    const float minEnthalpy = fluidDepthMeters * effectiveFloorSpecificEnthalpy;
    const float maxEnthalpy = fluidDepthMeters * maximumSpecificEnthalpy;
    const float maxDropAvailable = max(0.0, (enthalpyHigh - minEnthalpy) + enthalpyLow);
    const float maxGainAvailable = max(0.0, (maxEnthalpy - enthalpyHigh) - enthalpyLow);
    const float appliedRadiativeDelta = clamp(fluidDepthMeters * netDeltaTheta, -maxDropAvailable, maxGainAvailable);
    if (appliedRadiativeDelta != 0.0) {
        addDoubleSingleFastMathSafe(enthalpyHigh, enthalpyLow, appliedRadiativeDelta);
        addDoubleSingleFastMathSafe(netRadiatedHigh, netRadiatedLow, -appliedRadiativeDelta);
    }

    // Slice 4.1: Apply the exact hosting mantle-to-surface geothermal heat exchange scaled by
    // physical mixed-layer thermalColumnDepthMeters so all 4 AMR domains match the global SCVT planet.
    float basalGeothermalFlux = 0.0;
    {
        // Form specific enthalpy first, since the ratio of two normal depths can flush to zero.
        precise float thermalColumnEnthalpyHigh = (enthalpyHigh / fluidDepthMeters) * thermalLayerDepthMeters;
        precise float thermalColumnEnthalpyLow = (enthalpyLow / fluidDepthMeters) * thermalLayerDepthMeters;
        const SurfaceAnchorInteriorState anchorInterior = surfaceAnchorInteriorState[0];
        float localMantleDeltaHigh = anchorInterior.mantleAndCrustState.x;
        float localMantleDeltaLow = anchorInterior.mantleAndCrustState.y;
        float localCrustThickness = anchorInterior.mantleAndCrustState.z;
        float dummyRadHigh = 0.0;
        float dummyRadLow = 0.0;
        float geothermalColumnDeltaHigh = 0.0;
        float geothermalColumnDeltaLow = 0.0;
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
            thermalLayerDepthMeters,
            thermalLayerDepthMeters * effectiveFloorSpecificEnthalpy,
            thermalLayerDepthMeters * maximumSpecificEnthalpy,
            uniforms.jumpDeltaSeconds,
            thermalColumnEnthalpyHigh,
            thermalColumnEnthalpyLow,
            localMantleDeltaHigh,
            localMantleDeltaLow,
            localCrustThickness,
            basalGeothermalFlux,
            dummyRadHigh,
            dummyRadLow,
            geothermalColumnDeltaHigh,
            geothermalColumnDeltaLow
        );
        precise float geothermalSpecificDelta = (geothermalColumnDeltaHigh + geothermalColumnDeltaLow) / thermalLayerDepthMeters;
        precise float geothermalSurfaceDelta = geothermalSpecificDelta * fluidDepthMeters;
        if (geothermalSurfaceDelta != 0.0) {
            const float geoMaxDrop = max(0.0, (enthalpyHigh - minEnthalpy) + enthalpyLow);
            const float geoMaxGain = max(0.0, (maxEnthalpy - enthalpyHigh) - enthalpyLow);
            const float appliedGeothermalDelta = clamp(geothermalSurfaceDelta, -geoMaxDrop, geoMaxGain);
            if (appliedGeothermalDelta != 0.0) {
                addDoubleSingleFastMathSafe(enthalpyHigh, enthalpyLow, appliedGeothermalDelta);
                addDoubleSingleFastMathSafe(netRadiatedHigh, netRadiatedLow, -appliedGeothermalDelta);
            }
        }
    }

    const float updatedSpecificEnthalpy = clamp(
        (enthalpyHigh + enthalpyLow) / fluidDepthMeters,
        effectiveFloorSpecificEnthalpy,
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
    updatedMaterialIndex = preserveDifferentiatedSolidMaterialIndex(
        currentMaterialIndex,
        cellState.enthalpyAndRates.w,
        updatedMaterialIndex,
        isRheologicallyLocked
    );

    const float outgoingFlux = applyRadiativeCooling
        ? computeOutgoingRadiativeFluxWattsPerSquareMeter(
              materialTable[updatedMaterialIndex].opticalSurfaceAndEmission.w,
              updatedTemperature,
              spaceTemperature
          )
        : 0.0;
    const float acceptedSolarTheta = applyRadiativeCooling ? absorbedSolarTheta : appliedRadiativeDelta / fluidDepthMeters;
    const float meanAbsorbedSolarFlux =
        (material.heatCapacityAndConductivity.y > 0.0 && uniforms.jumpDeltaSeconds > 0.0)
            ? ((acceptedSolarTheta * thermalLayerDepthMeters) / (material.heatCapacityAndConductivity.y * uniforms.jumpDeltaSeconds))
            : 0.0;
    const float instantaneousEnthalpyRate =
        (meanAbsorbedSolarFlux + basalGeothermalFlux - outgoingFlux) * material.heatCapacityAndConductivity.y / thermalLayerDepthMeters;
    const float instantaneousNetRate = computeTemperatureRateFromEnthalpyRate(
        updatedSpecificEnthalpy,
        instantaneousEnthalpyRate,
        material
    );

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
    surfaceCellStates[flatIndex] = cellState;
}
