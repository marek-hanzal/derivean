#include "simulation/RadiativeTransferCommon.slang"

struct GpuMaterialParameters {
    float4 densityAndThermodynamics;   // x = refDensity, y = invRefDensity, z = solidusK, w = liquidusK
    float4 rheologyParameters;         // x = model (0=Newtonian,1=VFT,2=Coulomb,3=Solid), y = vftA/refVisc, z = vftB, w = vftC
    float4 dragAndTemperatureBounds;   // x = basalDrag, y = coulombTangent, z = minTempK, w = maxTempK
    float4 opticalSurfaceAndEmission;  // xyz = linearAlbedo, w = thermalEmissivity
    float4 heatCapacityAndConductivity;// x = specificHeat, y = invVolumetricHeatCap, z = conductivity, w = latentHeat
};

struct PlanetCellTopology {
    float4 directionAndInverseArea;
    float4 areaAndCounts;
    uint4 incidentEdgesLow;
    uint4 incidentEdgesHigh;
    float4 incidentSignsLow;
    float4 incidentSignsHigh;
};

struct PlanetEdgeGeometry {
    uint firstCellIndex;
    uint secondCellIndex;
    float edgeLengthMeters;
    float centerDistanceMeters;
    float4 outwardFirst;
    float4 outwardSecond;
};

struct PlanetCellState {
    float4 depthAndMomentum;
    float4 thermalAndRates;
    float4 substrateAndMaterial;
    float4 radiativeBudget; // x = cumulativeRadiatedDepthT, y = outgoingLongwaveFlux, z = incomingShortwave, w = residual
};

struct PlanetEdgeFlux {
    float4 scalarAndNormalFluxes;
    float4 tangentialFlux;
};

struct CellUpdateUniforms {
    uint cellCount;
    float stepDeltaSeconds;
    float gravityMetersPerSecondSquared;
    float minimumTurbulentDragCoefficient;
    float spaceBackgroundTemperatureKelvin;
    float radiativeCoolingEnabledFlag;
    float reservedPadding0;
    float reservedPadding1;
};

#ifdef DERIVEAN_DXIL
ConstantBuffer<CellUpdateUniforms> uniforms : register(b0, space2);
StructuredBuffer<PlanetCellTopology> planetTopologies : register(t0, space0);
StructuredBuffer<PlanetEdgeGeometry> planetEdges : register(t1, space0);
StructuredBuffer<PlanetCellState> planetCellStatesInput : register(t2, space0);
StructuredBuffer<PlanetEdgeFlux> planetEdgeFluxes : register(t3, space0);
StructuredBuffer<GpuMaterialParameters> materialTable : register(t4, space0);
RWStructuredBuffer<PlanetCellState> planetCellStatesOutput : register(u0, space1);
#else
ConstantBuffer<CellUpdateUniforms> uniforms;
StructuredBuffer<PlanetCellTopology> planetTopologies;
StructuredBuffer<PlanetEdgeGeometry> planetEdges;
StructuredBuffer<PlanetCellState> planetCellStatesInput;
StructuredBuffer<PlanetEdgeFlux> planetEdgeFluxes;
StructuredBuffer<GpuMaterialParameters> materialTable;
RWStructuredBuffer<PlanetCellState> planetCellStatesOutput;
#endif

// Universal constitutive viscosity from GPU MaterialTable (Newtonian / VFT Giordano et al. 2008 / Granular).
float evaluateDynamicViscosityPascalSeconds(GpuMaterialParameters material, float temperatureKelvin) {
    const uint rheologyModel = uint(material.rheologyParameters.x + 0.5);
    if (rheologyModel == 1u) {
        const float clampedTemperature = max(temperatureKelvin, material.rheologyParameters.w + 120.0);
        const float log10Viscosity = clamp(
            material.rheologyParameters.y + material.rheologyParameters.z / (clampedTemperature - material.rheologyParameters.w),
            -3.0,
            12.0
        );
        return exp(log10Viscosity * 2.302585093);
    }
    if (rheologyModel == 0u) {
        return max(material.rheologyParameters.y, 1.0e-6);
    }
    if (rheologyModel == 2u) {
        return max(material.rheologyParameters.y, 0.1);
    }
    return 1.0e12;
}

[shader("compute")]
[numthreads(64, 1, 1)]
void csMain(uint3 dispatchThreadIdentifier : SV_DispatchThreadID) {
    const uint cellIndex = dispatchThreadIdentifier.x;
    if (cellIndex >= uniforms.cellCount) {
        return;
    }

    const PlanetCellTopology topology = planetTopologies[cellIndex];
    const PlanetCellState currentState = planetCellStatesInput[cellIndex];
    const uint materialIndex = min(uint(currentState.substrateAndMaterial.z + 0.5), 127u);
    const GpuMaterialParameters material = materialTable[materialIndex];

    const uint edgeIndices[6] = {
        topology.incidentEdgesLow.x,
        topology.incidentEdgesLow.y,
        topology.incidentEdgesLow.z,
        topology.incidentEdgesLow.w,
        topology.incidentEdgesHigh.x,
        topology.incidentEdgesHigh.y,
    };
    const float edgeSigns[6] = {
        topology.incidentSignsLow.x,
        topology.incidentSignsLow.y,
        topology.incidentSignsLow.z,
        topology.incidentSignsLow.w,
        topology.incidentSignsHigh.x,
        topology.incidentSignsHigh.y,
    };

    const uint incidentCount = min(uint(topology.areaAndCounts.z + 0.5), 6u);
    float accumulatedVolumeFlux = 0.0;
    float accumulatedEnthalpyFlux = 0.0;
    float3 accumulatedMomentumFlux = float3(0.0, 0.0, 0.0);

    for (uint slotIndex = 0u; slotIndex < incidentCount; ++slotIndex) {
        const uint edgeIndex = edgeIndices[slotIndex];
        const float edgeSign = edgeSigns[slotIndex];
        const PlanetEdgeFlux flux = planetEdgeFluxes[edgeIndex];
        const PlanetEdgeGeometry edge = planetEdges[edgeIndex];

        accumulatedVolumeFlux -= edgeSign * flux.scalarAndNormalFluxes.x;
        accumulatedEnthalpyFlux -= edgeSign * flux.scalarAndNormalFluxes.y;

        if (edgeSign > 0.0) {
            accumulatedMomentumFlux -= flux.scalarAndNormalFluxes.z * edge.outwardFirst.xyz + flux.tangentialFlux.xyz;
        } else {
            accumulatedMomentumFlux -= flux.scalarAndNormalFluxes.w * edge.outwardSecond.xyz - flux.tangentialFlux.xyz;
        }
    }

    const float inverseArea = topology.directionAndInverseArea.w;
    const float stepSeconds = uniforms.stepDeltaSeconds;
    const float depthRate = accumulatedVolumeFlux * inverseArea;
    const float enthalpyRate = accumulatedEnthalpyFlux * inverseArea;

    const float updatedDepth = max(1.0e-3, currentState.depthAndMomentum.x + stepSeconds * depthRate);
    const float advectedDepthTemperature = currentState.thermalAndRates.x + stepSeconds * enthalpyRate;
    const float rawAdvectedTemperature = advectedDepthTemperature / updatedDepth;
    const float clampedAdvectedTemperature = clamp(
        rawAdvectedTemperature,
        material.dragAndTemperatureBounds.z,
        material.dragAndTemperatureBounds.w
    );
    const float advectedConservedEnthalpy =
        (clampedAdvectedTemperature == rawAdvectedTemperature)
            ? advectedDepthTemperature
            : (updatedDepth * clampedAdvectedTemperature);

    // Slice 1: Stefan-Boltzmann radiative cooling to space with compensated FP32 residual accounting
    // so E_thermal + E_radiated == E_0 holds exactly at both 60 Hz real-time steps and multi-year jumps.
    float conservedEnthalpy = advectedConservedEnthalpy;
    float updatedTemperature = clampedAdvectedTemperature;
    float cumulativeRadiatedDepthTemperature = currentState.radiativeBudget.x;
    float radiativeResidualDepthTemperature = currentState.radiativeBudget.w;
    float outgoingLongwaveFlux = 0.0;

    if (uniforms.radiativeCoolingEnabledFlag > 0.5) {
        const float spaceTemperature = max(uniforms.spaceBackgroundTemperatureKelvin, 0.1);
        const float temperatureDrop = computeRadiativeTemperatureDropKelvin(
            clampedAdvectedTemperature,
            material.opticalSurfaceAndEmission.w,
            material.heatCapacityAndConductivity.y,
            updatedDepth,
            spaceTemperature,
            stepSeconds
        );
        const float pendingRadiatedEnthalpy = radiativeResidualDepthTemperature + updatedDepth * temperatureDrop;
        const float minimumEnthalpy = updatedDepth * spaceTemperature;
        const float cooledEnthalpy = max(minimumEnthalpy, advectedConservedEnthalpy - pendingRadiatedEnthalpy);
        const float appliedRadiatedEnthalpy = max(0.0, advectedConservedEnthalpy - cooledEnthalpy);
        conservedEnthalpy = cooledEnthalpy;
        updatedTemperature = clamp(
            conservedEnthalpy / updatedDepth,
            spaceTemperature,
            material.dragAndTemperatureBounds.w
        );
        cumulativeRadiatedDepthTemperature += appliedRadiatedEnthalpy;
        radiativeResidualDepthTemperature = max(0.0, pendingRadiatedEnthalpy - appliedRadiatedEnthalpy);
        outgoingLongwaveFlux = computeOutgoingRadiativeFluxWattsPerSquareMeter(
            material.opticalSurfaceAndEmission.w,
            updatedTemperature,
            spaceTemperature
        );
    }

    const float temperatureRate = (updatedTemperature - currentState.thermalAndRates.y) / max(stepSeconds, 1.0e-5);

    float3 updatedMomentum = currentState.depthAndMomentum.yzw + stepSeconds * accumulatedMomentumFlux * inverseArea;
    const float3 unitNormal = topology.directionAndInverseArea.xyz;
    updatedMomentum -= unitNormal * dot(updatedMomentum, unitNormal);

    const float viscosity = evaluateDynamicViscosityPascalSeconds(material, updatedTemperature);
    const float kinematicViscosity = viscosity * material.densityAndThermodynamics.y;
    const float inverseDepth = 1.0 / updatedDepth;
    const float flowSpeed = length(updatedMomentum) * inverseDepth;
    const float dragCoefficient = max(uniforms.minimumTurbulentDragCoefficient, material.dragAndTemperatureBounds.x);
    const float molecularDrag = 3.0 * kinematicViscosity * inverseDepth * inverseDepth;
    const float turbulentDrag = dragCoefficient * flowSpeed * inverseDepth;
    const float dampingScale = 1.0 / (1.0 + stepSeconds * (molecularDrag + turbulentDrag));
    updatedMomentum *= dampingScale;

    // Savage & Hutter (1989) Coulomb basal friction for granular materials.
    const float coulombTangent = material.dragAndTemperatureBounds.y;
    if (coulombTangent > 0.0 && flowSpeed > 0.0) {
        const float dampedSpeed = flowSpeed * dampingScale;
        const float coulombDeceleration = coulombTangent * uniforms.gravityMetersPerSecondSquared * stepSeconds;
        updatedMomentum *= (dampedSpeed <= coulombDeceleration) ? 0.0 : ((dampedSpeed - coulombDeceleration) / dampedSpeed);
    }

    PlanetCellState outputState;
    outputState.depthAndMomentum = float4(updatedDepth, updatedMomentum);
    outputState.thermalAndRates = float4(conservedEnthalpy, updatedTemperature, depthRate, temperatureRate);
    outputState.substrateAndMaterial = currentState.substrateAndMaterial;
    outputState.radiativeBudget = float4(
        cumulativeRadiatedDepthTemperature,
        outgoingLongwaveFlux,
        currentState.radiativeBudget.z,
        radiativeResidualDepthTemperature
    );
    planetCellStatesOutput[cellIndex] = outputState;
}
