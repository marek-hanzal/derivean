#include "simulation/HydrostaticReconstruction.slang"
#include "simulation/PhaseEquilibriumCommon.slang"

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
    float4 tangentialFlux;        // xyz = upwind tangential momentum flux, w = reserved
};

struct EdgeFluxUniforms {
    uint edgeCount;
    float gravityMetersPerSecondSquared;
    float paddingEdgeFlux0;
    float paddingEdgeFlux1;
};

#ifdef DERIVEAN_DXIL
ConstantBuffer<EdgeFluxUniforms> uniforms : register(b0, space2);
StructuredBuffer<PlanetEdgeGeometry> planetEdges : register(t0, space0);
StructuredBuffer<PlanetCellState> planetCellStates : register(t1, space0);
RWStructuredBuffer<PlanetEdgeFlux> planetEdgeFluxes : register(u0, space1);
#else
ConstantBuffer<EdgeFluxUniforms> uniforms;
StructuredBuffer<PlanetEdgeGeometry> planetEdges;
StructuredBuffer<PlanetCellState> planetCellStates;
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

    const float firstDepth = max(firstState.depthAndMomentum.x, 0.0);
    const float secondDepth = max(secondState.depthAndMomentum.x, 0.0);
    const float firstMobileDepth = firstDepth * computeMobileLiquidFraction(firstState.substrateAndMaterial.y);
    const float secondMobileDepth = secondDepth * computeMobileLiquidFraction(secondState.substrateAndMaterial.y);

    if (firstMobileDepth <= 0.0 && secondMobileDepth <= 0.0) {
        PlanetEdgeFlux zeroFlux;
        zeroFlux.scalarAndNormalFluxes = float4(0.0, 0.0, 0.0, 0.0);
        zeroFlux.tangentialFlux = float4(0.0, 0.0, 0.0, 0.0);
        planetEdgeFluxes[edgeIndex] = zeroFlux;
        return;
    }

    // Planetary absolute elevations can be much larger than the mobile film. Precompute the
    // relative bed step before reconstruction so fast math cannot first add the film to the elevation.
    precise float firstImmobileDepth = firstDepth - firstMobileDepth;
    precise float secondImmobileDepth = secondDepth - secondMobileDepth;
    precise float bedrockRiseToSecond = secondState.substrateAndMaterial.x - firstState.substrateAndMaterial.x;
    precise float effectiveBedrockRiseToSecond = bedrockRiseToSecond + (secondImmobileDepth - firstImmobileDepth);
    // A rise above the lower column already blocks its entire mobile layer. Bound the magnitude
    // before applying its sign, keeping the small depth separate from the absolute bed elevations.
    const bool firstBedIsLower = effectiveBedrockRiseToSecond > 0.0;
    const float lowerMobileDepth = firstBedIsLower ? firstMobileDepth : secondMobileDepth;
    const float boundedBedrockRise = min(lowerMobileDepth, abs(effectiveBedrockRiseToSecond));
    const float relativeBedrockRise = firstBedIsLower ? boundedBedrockRise : -boundedBedrockRise;
    float firstReconstructedDepth;
    float secondReconstructedDepth;
    reconstructHydrostaticInterfaceDepths(
        firstMobileDepth,
        secondMobileDepth,
        0.0,
        0.0,
        0.0,
        relativeBedrockRise,
        firstReconstructedDepth,
        secondReconstructedDepth
    );

    // Velocity denominators retain the established floor; reconstruction and flux use physical depth.
    const float3 firstVelocity = firstDepth > 0.0 ? firstState.depthAndMomentum.yzw / max(firstDepth, 1.0e-3) : 0.0;
    const float3 secondVelocity = secondDepth > 0.0 ? secondState.depthAndMomentum.yzw / max(secondDepth, 1.0e-3) : 0.0;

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
    const float donorDepth = flowFirstToSecond ? firstDepth : secondDepth;
    const float donorEnthalpy = flowFirstToSecond
        ? (firstState.thermalAndRates.x + firstState.doubleSingleLow.x)
        : (secondState.thermalAndRates.x + secondState.doubleSingleLow.x);
    const float upwindSpecificEnthalpy = donorDepth > 0.0 ? donorEnthalpy / donorDepth : 0.0;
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
    outputFlux.tangentialFlux = float4(upwindTangential * volumeFlux, 0.0);
    planetEdgeFluxes[edgeIndex] = outputFlux;
}
