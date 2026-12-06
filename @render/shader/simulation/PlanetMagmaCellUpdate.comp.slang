struct PlanetCellTopology {
    float4 directionAndInverseArea; // xyz = unit normal, w = 1 / area
    float4 areaAndCounts;           // x = area, y = refDepth, z = incidentEdgeCount, w = pad
    uint4 incidentEdgesLow;         // edges 0..3
    uint4 incidentEdgesHigh;        // edges 4..5, polygonVertexCount, pad
    float4 incidentSignsLow;        // signs 0..3 (+1 if firstCell, -1 if secondCell)
    float4 incidentSignsHigh;       // signs 4..5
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
};

struct PlanetEdgeFlux {
    float4 scalarAndNormalFluxes;
    float4 tangentialFlux;
};

struct CellUpdateUniforms {
    uint cellCount;
    float stepDeltaSeconds;
    float turbulentDragCoefficient;
    float inverseReferenceDensity;
};

#ifdef DERIVEAN_DXIL
ConstantBuffer<CellUpdateUniforms> uniforms : register(b0, space2);
StructuredBuffer<PlanetCellTopology> planetTopologies : register(t0, space0);
StructuredBuffer<PlanetEdgeGeometry> planetEdges : register(t1, space0);
StructuredBuffer<PlanetCellState> planetCellStatesInput : register(t2, space0);
StructuredBuffer<PlanetEdgeFlux> planetEdgeFluxes : register(t3, space0);
RWStructuredBuffer<PlanetCellState> planetCellStatesOutput : register(u0, space1);
#else
ConstantBuffer<CellUpdateUniforms> uniforms;
StructuredBuffer<PlanetCellTopology> planetTopologies;
StructuredBuffer<PlanetEdgeGeometry> planetEdges;
StructuredBuffer<PlanetCellState> planetCellStatesInput;
StructuredBuffer<PlanetEdgeFlux> planetEdgeFluxes;
RWStructuredBuffer<PlanetCellState> planetCellStatesOutput;
#endif

// Vogel-Fulcher-Tammann silicate melt viscosity model (Giordano, Russell & Dingwell 2008).
float computeSilicateMeltViscosityPascalSeconds(float temperatureKelvin) {
    const float clampedTemperature = max(temperatureKelvin, 700.0);
    const float log10Viscosity = clamp(-4.55 + 5200.0 / (clampedTemperature - 580.0), -3.0, 12.0);
    return exp(log10Viscosity * 2.302585093);
}

[shader("compute")]
[numthreads(64, 1, 1)]
void csMain(uint3 dispatchThreadId : SV_DispatchThreadID) {
    const uint cellIndex = dispatchThreadId.x;
    if (cellIndex >= uniforms.cellCount) {
        return;
    }

    const PlanetCellTopology topology = planetTopologies[cellIndex];
    const PlanetCellState currentState = planetCellStatesInput[cellIndex];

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

        // Exact antisymmetry: firstCell subtracts volumeFlux (+1 sign -> -flux), secondCell adds (-1 sign -> +flux).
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

    const float updatedDepth = max(1.0, currentState.depthAndMomentum.x + stepSeconds * depthRate);
    const float updatedDepthTemperature = currentState.thermalAndRates.x + stepSeconds * enthalpyRate;
    const float updatedTemperature = clamp(updatedDepthTemperature / updatedDepth, 1200.0, 3200.0);
    const float temperatureRate = (updatedTemperature - currentState.thermalAndRates.y) / max(stepSeconds, 1.0e-5);

    float3 updatedMomentum = currentState.depthAndMomentum.yzw + stepSeconds * accumulatedMomentumFlux * inverseArea;
    const float3 unitNormal = topology.directionAndInverseArea.xyz;
    updatedMomentum -= unitNormal * dot(updatedMomentum, unitNormal);

    const float viscosity = computeSilicateMeltViscosityPascalSeconds(updatedTemperature);
    const float kinematicViscosity = viscosity * uniforms.inverseReferenceDensity;
    const float inverseDepth = 1.0 / updatedDepth;
    const float flowSpeed = length(updatedMomentum) * inverseDepth;
    const float molecularDrag = 3.0 * kinematicViscosity * inverseDepth * inverseDepth;
    const float turbulentDrag = uniforms.turbulentDragCoefficient * flowSpeed * inverseDepth;
    const float dampingScale = 1.0 / (1.0 + stepSeconds * (molecularDrag + turbulentDrag));
    updatedMomentum *= dampingScale;

    PlanetCellState outputState;
    outputState.depthAndMomentum = float4(updatedDepth, updatedMomentum);
    outputState.thermalAndRates = float4(updatedDepth * updatedTemperature, updatedTemperature, depthRate, temperatureRate);
    planetCellStatesOutput[cellIndex] = outputState;
}
