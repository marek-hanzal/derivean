#include "simulation/InteriorThermalCommon.slang"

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
    float4 depthAndMomentum;      // x = fluidDepth, yzw = momentum (m^2/s)
    float4 thermalAndRates;       // x = depth*theta high, y = T, z = dh/dt, w = dT/dt
    float4 substrateAndMaterial;  // x = bedrockElevation, y = solidFraction, z = gpuMaterialIndex, w = poreMoisture
    float4 radiativeBudget;       // x = cumulativeRadiated high, y = outgoingLongwaveFlux, z = incomingShortwave, w = cumulativeSolar high
    float4 doubleSingleLow;       // x = depth*theta low, y = cumulativeRadiated low, z = cumulativeSolar low, w = thermoMaterialIndex
    float4 interiorThermalState;  // x = mantleDeltaT high, y = mantleDeltaT low, z = crustThicknessMeters, w = basalGeothermalFlux
    float4 interiorEnergyLedger;  // x = cumRadiogenicDeltaT high, y = low, z = cumGeothermalDepthTheta high, w = low
};

struct PlanetEdgeFlux {
    float4 scalarAndNormalFluxes; // x = volumeFlux, y = enthalpyFlux, z = netNormalFirst, w = netNormalSecond
    float4 tangentialFlux;        // xyz = upwind tangential momentum flux, w = lateral mantle heat flux [K*m^2/s]
};

struct EdgeFluxUniforms {
    uint edgeCount;
    float gravityMetersPerSecondSquared;
    float mantleLateralDiffusivitySquareMetersPerSecond;
    float stepDeltaSeconds;
    float mantleConvectiveReturnDiffusivitySquareMetersPerSecond;
    float initialMantlePotentialTemperatureKelvin;
    float crustSolidusTemperatureKelvin;
    float paddingEdgeFlux;
};

#ifdef DERIVEAN_DXIL
ConstantBuffer<EdgeFluxUniforms> uniforms : register(b0, space2);
StructuredBuffer<PlanetEdgeGeometry> planetEdges : register(t0, space0);
StructuredBuffer<PlanetCellState> planetCellStates : register(t1, space0);
StructuredBuffer<PlanetCellTopology> planetTopology : register(t2, space0);
RWStructuredBuffer<PlanetEdgeFlux> planetEdgeFluxes : register(u0, space1);
#else
ConstantBuffer<EdgeFluxUniforms> uniforms;
StructuredBuffer<PlanetEdgeGeometry> planetEdges;
StructuredBuffer<PlanetCellState> planetCellStates;
StructuredBuffer<PlanetCellTopology> planetTopology;
RWStructuredBuffer<PlanetEdgeFlux> planetEdgeFluxes;
#endif

// Material-agnostic SCVT continuum edge flux with Audusse et al. (2004) well-balanced hydrostatic
// reconstruction over bedrock topography and LeVeque (2002) Local Lax-Friedrichs (Rusanov) flux.
[shader("compute")]
[numthreads(64, 1, 1)]
void csMain(uint3 dispatchThreadIdentifier : SV_DispatchThreadID) {
    const uint edgeIndex = dispatchThreadIdentifier.x;
    if (edgeIndex >= uniforms.edgeCount) {
        return;
    }

    const PlanetEdgeGeometry edge = planetEdges[edgeIndex];
    const PlanetCellState firstState = planetCellStates[edge.firstCellIndex];
    const PlanetCellState secondState = planetCellStates[edge.secondCellIndex];

    const float gravity = uniforms.gravityMetersPerSecondSquared;
    const float halfGravity = 0.5 * gravity;

    // Slice 4.2: Conservative lateral mantle diffusion + buoyant deep-mantle return flow across Voronoi edges.
    const PlanetCellTopology firstTopology = planetTopology[edge.firstCellIndex];
    const PlanetCellTopology secondTopology = planetTopology[edge.secondCellIndex];
    const float firstMantleDelta = firstState.interiorThermalState.x + firstState.interiorThermalState.y;
    const float secondMantleDelta = secondState.interiorThermalState.x + secondState.interiorThermalState.y;
    const float minIncidentArea = min(firstTopology.areaAndCounts.x, secondTopology.areaAndCounts.x);
    const float mantleHeatFlux = computeLateralMantleEdgeHeatFluxGpu(
        uniforms.mantleLateralDiffusivitySquareMetersPerSecond,
        uniforms.mantleConvectiveReturnDiffusivitySquareMetersPerSecond,
        uniforms.initialMantlePotentialTemperatureKelvin,
        uniforms.crustSolidusTemperatureKelvin,
        firstMantleDelta,
        secondMantleDelta,
        firstTopology.areaAndCounts.w,
        secondTopology.areaAndCounts.w,
        edge.edgeLengthMeters,
        edge.centerDistanceMeters,
        minIncidentArea,
        uniforms.stepDeltaSeconds
    );

    const float firstDepth = max(firstState.depthAndMomentum.x, 1.0e-3);
    const float secondDepth = max(secondState.depthAndMomentum.x, 1.0e-3);
    const float firstMobileDepth = firstDepth * computeMobileLiquidFraction(firstState.substrateAndMaterial.y);
    const float secondMobileDepth = secondDepth * computeMobileLiquidFraction(secondState.substrateAndMaterial.y);

    if (firstMobileDepth <= 0.0 && secondMobileDepth <= 0.0) {
        PlanetEdgeFlux zeroFlux;
        zeroFlux.scalarAndNormalFluxes = float4(0.0, 0.0, 0.0, 0.0);
        zeroFlux.tangentialFlux = float4(0.0, 0.0, 0.0, mantleHeatFlux);
        planetEdgeFluxes[edgeIndex] = zeroFlux;
        return;
    }

    // Solidified crust thickness (h - h_mobile) joins bedrock so b_eff + h_mobile == b + h identically
    // while locking immobilized solid crust against Audusse et al. (2004) free-surface flux leakage.
    const float firstEffectiveBedrock = firstState.substrateAndMaterial.x + (firstDepth - firstMobileDepth);
    const float secondEffectiveBedrock = secondState.substrateAndMaterial.x + (secondDepth - secondMobileDepth);

    const float interfaceBedrock = max(firstEffectiveBedrock, secondEffectiveBedrock);
    const float firstReconstructedDepth = max(0.0, firstMobileDepth + firstEffectiveBedrock - interfaceBedrock);
    const float secondReconstructedDepth = max(0.0, secondMobileDepth + secondEffectiveBedrock - interfaceBedrock);

    const float3 firstVelocity = firstState.depthAndMomentum.yzw / firstDepth;
    const float3 secondVelocity = secondState.depthAndMomentum.yzw / secondDepth;

    const float3 firstTangent = edge.outwardFirst.xyz;
    const float3 secondTangent = edge.outwardSecond.xyz;

    const float firstNormalVelocity = dot(firstVelocity, firstTangent);
    const float secondNormalVelocity = -dot(secondVelocity, secondTangent);

    const float rusanovWaveSpeed = max(
        abs(firstNormalVelocity) + sqrt(gravity * firstReconstructedDepth),
        abs(secondNormalVelocity) + sqrt(gravity * secondReconstructedDepth)
    );

    const float firstNormalFlux = firstReconstructedDepth * firstNormalVelocity;
    const float secondNormalFlux = secondReconstructedDepth * secondNormalVelocity;
    const float volumeFlux =
        edge.edgeLengthMeters *
        (0.5 * (firstNormalFlux + secondNormalFlux) -
         0.5 * rusanovWaveSpeed * (secondReconstructedDepth - firstReconstructedDepth));

    const bool flowFirstToSecond = (volumeFlux >= 0.0);
    const float upwindSpecificEnthalpy = flowFirstToSecond
        ? ((firstState.thermalAndRates.x + firstState.doubleSingleLow.x) / firstDepth)
        : ((secondState.thermalAndRates.x + secondState.doubleSingleLow.x) / secondDepth);
    const float enthalpyFlux = volumeFlux * upwindSpecificEnthalpy;

    const float firstPressure = halfGravity * firstReconstructedDepth * firstReconstructedDepth;
    const float secondPressure = halfGravity * secondReconstructedDepth * secondReconstructedDepth;
    const float normalMomentumFlux =
        0.5 * (firstNormalFlux * firstNormalVelocity + firstPressure +
               secondNormalFlux * secondNormalVelocity + secondPressure) -
        0.5 * rusanovWaveSpeed * (secondNormalFlux - firstNormalFlux);

    const float netNormalFirst = (normalMomentumFlux - firstPressure) * edge.edgeLengthMeters;
    const float netNormalSecond = (normalMomentumFlux - secondPressure) * edge.edgeLengthMeters;

    const float3 upwindTangential = flowFirstToSecond
        ? (firstVelocity - firstTangent * firstNormalVelocity)
        : (secondVelocity + secondTangent * secondNormalVelocity);

    PlanetEdgeFlux outputFlux;
    outputFlux.scalarAndNormalFluxes = float4(volumeFlux, enthalpyFlux, netNormalFirst, netNormalSecond);
    outputFlux.tangentialFlux = float4(upwindTangential * volumeFlux, mantleHeatFlux);
    planetEdgeFluxes[edgeIndex] = outputFlux;
}
