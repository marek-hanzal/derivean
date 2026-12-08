#include "simulation/atmosphere/AtmosphereDoubleSingleMath.slang"
#include "simulation/atmosphere/AtmosphereGeopotentialAccounting.slang"
#include "simulation/atmosphere/AtmosphereWellBalancedFlux.slang"
#include "simulation/atmosphere/PlanetAtmosphereCellState.slang"
#include "simulation/atmosphere/PlanetAtmosphereDynamicsUniforms.slang"
#include "simulation/atmosphere/PlanetAtmosphereEdgeFlux.slang"
#include "simulation/atmosphere/PlanetAtmosphereUniforms.slang"
#include "simulation/planet/PlanetCellState.slang"
#include "simulation/planet/PlanetCellTopology.slang"
#include "simulation/planet/PlanetEdgeGeometry.slang"

#ifdef DERIVEAN_DXIL
ConstantBuffer<PlanetAtmosphereDynamicsUniforms> dynamicsUniforms : register(b0, space2);
ConstantBuffer<PlanetAtmosphereUniforms> atmosphereUniforms : register(b1, space2);
StructuredBuffer<PlanetEdgeGeometry> planetEdges : register(t0, space0);
StructuredBuffer<PlanetCellTopology> planetTopologies : register(t1, space0);
StructuredBuffer<PlanetCellState> planetCellStatesInput : register(t2, space0);
StructuredBuffer<PlanetAtmosphereCellState> planetAtmosphereCellStatesInput : register(t3, space0);
RWStructuredBuffer<PlanetAtmosphereEdgeFlux> planetAtmosphereEdgeFluxesOutput : register(u0, space1);
#else
ConstantBuffer<PlanetAtmosphereDynamicsUniforms> dynamicsUniforms;
ConstantBuffer<PlanetAtmosphereUniforms> atmosphereUniforms;
StructuredBuffer<PlanetEdgeGeometry> planetEdges;
StructuredBuffer<PlanetCellTopology> planetTopologies;
StructuredBuffer<PlanetCellState> planetCellStatesInput;
StructuredBuffer<PlanetAtmosphereCellState> planetAtmosphereCellStatesInput;
RWStructuredBuffer<PlanetAtmosphereEdgeFlux> planetAtmosphereEdgeFluxesOutput;
#endif

// Two-layer SCVT atmosphere finite-volume edge flux with 48-bit double-single Audusse et al. (2004) /
// Vallis (2017) well-balanced hydrostatic reconstruction over orography (preserving both constant-ratio
// and horizontal-interface resting states), full hydrostatic dry static + kinetic energy flux
// (Suarez & Takacs 1995; Berrisford et al. 2011), and Rusanov/HLL numerical flux (#384).
[shader("compute")]
[numthreads(64, 1, 1)]
void csMain(uint3 dispatchThreadIdentifier : SV_DispatchThreadID) {
    const uint edgeIndex = dispatchThreadIdentifier.x;
    if (edgeIndex >= dynamicsUniforms.edgeCount) {
        return;
    }

    PlanetAtmosphereEdgeFlux zeroFlux;
    zeroFlux.lowerScalarAndNormalFluxes = float4(0.0, 0.0, 0.0, 0.0);
    zeroFlux.lowerTangentialMomentumFlux = float4(0.0, 0.0, 0.0, 0.0);
    zeroFlux.upperScalarAndNormalFluxes = float4(0.0, 0.0, 0.0, 0.0);
    zeroFlux.upperTangentialMomentumFlux = float4(0.0, 0.0, 0.0, 0.0);

    if (dynamicsUniforms.numericalStabilityParameters.w <= 0.5 ||
        dynamicsUniforms.substepDeltaSeconds <= 0.0 ||
        atmosphereUniforms.atmosphereFlagsAndThermodynamics.x <= 0.5) {
        planetAtmosphereEdgeFluxesOutput[edgeIndex] = zeroFlux;
        return;
    }

    const PlanetEdgeGeometry edge = planetEdges[edgeIndex];
    const PlanetCellTopology firstTopology = planetTopologies[edge.firstCellIndex];
    const PlanetCellTopology secondTopology = planetTopologies[edge.secondCellIndex];
    const PlanetCellState firstCell = planetCellStatesInput[edge.firstCellIndex];
    const PlanetCellState secondCell = planetCellStatesInput[edge.secondCellIndex];
    const PlanetAtmosphereCellState firstAtmosphere = planetAtmosphereCellStatesInput[edge.firstCellIndex];
    const PlanetAtmosphereCellState secondAtmosphere = planetAtmosphereCellStatesInput[edge.secondCellIndex];

    const float2 firstLowerMassDoubleSingle = firstAtmosphere.layerColumnMassDoubleSingle.xy;
    const float2 firstUpperMassDoubleSingle = firstAtmosphere.layerColumnMassDoubleSingle.zw;
    const float2 secondLowerMassDoubleSingle = secondAtmosphere.layerColumnMassDoubleSingle.xy;
    const float2 secondUpperMassDoubleSingle = secondAtmosphere.layerColumnMassDoubleSingle.zw;

    const float firstLowerMass = max(0.0, firstLowerMassDoubleSingle.x + firstLowerMassDoubleSingle.y);
    const float firstUpperMass = max(0.0, firstUpperMassDoubleSingle.x + firstUpperMassDoubleSingle.y);
    const float secondLowerMass = max(0.0, secondLowerMassDoubleSingle.x + secondLowerMassDoubleSingle.y);
    const float secondUpperMass = max(0.0, secondUpperMassDoubleSingle.x + secondUpperMassDoubleSingle.y);
    if (firstLowerMass <= 0.0 && secondLowerMass <= 0.0 && firstUpperMass <= 0.0 && secondUpperMass <= 0.0) {
        planetAtmosphereEdgeFluxesOutput[edgeIndex] = zeroFlux;
        return;
    }

    const float specificHeatCapacity = max(atmosphereUniforms.atmosphereFlagsAndThermodynamics.y, 0.0);
    const float specificGasConstant = max(atmosphereUniforms.atmosphereFlagsAndThermodynamics.z, 0.0);
    const float minimumAtmosphereTemperature = max(atmosphereUniforms.atmosphereConvectionAndBounds.z, 1.0);
    const float surfaceGravity = max(atmosphereUniforms.atmosphereGravityAndReserved.x, 0.0);
    const float maximumOutflowFraction = max(dynamicsUniforms.numericalStabilityParameters.x, 0.0);
    const float minimumMassRegularization = max(dynamicsUniforms.numericalStabilityParameters.y, 1.0e-6);
    const float adiabaticIndexGamma = max(dynamicsUniforms.numericalStabilityParameters.z, 1.0);
    const float2 specificHeatDoubleSingle = float2(specificHeatCapacity, 0.0);

    const float2 firstLowerTemperatureDoubleSingle = deriveLayerTemperatureDoubleSingleGpu(firstLowerMass, firstLowerMassDoubleSingle, firstAtmosphere.layerEnthalpyDoubleSingle.xy, specificHeatDoubleSingle);
    const float2 secondLowerTemperatureDoubleSingle = deriveLayerTemperatureDoubleSingleGpu(secondLowerMass, secondLowerMassDoubleSingle, secondAtmosphere.layerEnthalpyDoubleSingle.xy, specificHeatDoubleSingle);
    const float2 firstUpperTemperatureDoubleSingle = deriveLayerTemperatureDoubleSingleGpu(firstUpperMass, firstUpperMassDoubleSingle, firstAtmosphere.layerEnthalpyDoubleSingle.zw, specificHeatDoubleSingle);
    const float2 secondUpperTemperatureDoubleSingle = deriveLayerTemperatureDoubleSingleGpu(secondUpperMass, secondUpperMassDoubleSingle, secondAtmosphere.layerEnthalpyDoubleSingle.zw, specificHeatDoubleSingle);

    const float2 edgeLowerTemperatureDoubleSingle = (firstLowerMass > 0.0 && secondLowerMass > 0.0)
        ? scaleDoubleSingleByPowerOfTwoGpu(addDoubleSinglePairGpu(firstLowerTemperatureDoubleSingle, secondLowerTemperatureDoubleSingle), -1)
        : ((firstLowerMass > 0.0) ? firstLowerTemperatureDoubleSingle : secondLowerTemperatureDoubleSingle);
    const float2 edgeUpperTemperatureDoubleSingle = (firstUpperMass > 0.0 && secondUpperMass > 0.0)
        ? scaleDoubleSingleByPowerOfTwoGpu(addDoubleSinglePairGpu(firstUpperTemperatureDoubleSingle, secondUpperTemperatureDoubleSingle), -1)
        : ((firstUpperMass > 0.0) ? firstUpperTemperatureDoubleSingle : secondUpperTemperatureDoubleSingle);

    // Pairwise 48-bit surface geopotential jump deltaPhi_s = g * ((b_R - b_L) + (h_R - h_L)).
    const float2 bedrockDifferenceDoubleSingle = subtractDoubleSinglePairGpu(float2(secondCell.substrateAndMaterial.x, 0.0), float2(firstCell.substrateAndMaterial.x, 0.0));
    const float2 fluidDepthDifferenceDoubleSingle = subtractDoubleSinglePairGpu(float2(max(secondCell.depthAndMomentum.x, 0.0), 0.0), float2(max(firstCell.depthAndMomentum.x, 0.0), 0.0));
    const float2 surfaceGeopotentialDifferenceDoubleSingle = multiplyDoubleSinglePairGpu(float2(surfaceGravity, 0.0), addDoubleSinglePairGpu(bedrockDifferenceDoubleSingle, fluidDepthDifferenceDoubleSingle));

    // Total column hydrostatic reconstruction at max(Phi_s_L, Phi_s_R).
    float2 firstLowerWeightDoubleSingle = float2(1.0, 0.0);
    float2 secondLowerWeightDoubleSingle = float2(1.0, 0.0);
    if (firstLowerMass > 0.0 || secondLowerMass > 0.0) {
        const float2 clampedLowerEdgeTemperature = ((edgeLowerTemperatureDoubleSingle.x + edgeLowerTemperatureDoubleSingle.y) >= minimumAtmosphereTemperature)
            ? edgeLowerTemperatureDoubleSingle
            : float2(minimumAtmosphereTemperature, 0.0);
        computeWellBalancedInterfaceWeightsGpu(
            surfaceGeopotentialDifferenceDoubleSingle, specificGasConstant, clampedLowerEdgeTemperature,
            firstLowerWeightDoubleSingle, secondLowerWeightDoubleSingle
        );
    }

    const float2 firstTotalMassDoubleSingle = addDoubleSinglePairGpu(firstLowerMassDoubleSingle, firstUpperMassDoubleSingle);
    const float2 secondTotalMassDoubleSingle = addDoubleSinglePairGpu(secondLowerMassDoubleSingle, secondUpperMassDoubleSingle);
    const float2 firstTotalReconstructedMassDoubleSingle = multiplyDoubleSinglePairGpu(firstTotalMassDoubleSingle, firstLowerWeightDoubleSingle);
    const float2 secondTotalReconstructedMassDoubleSingle = multiplyDoubleSinglePairGpu(secondTotalMassDoubleSingle, secondLowerWeightDoubleSingle);
    const float2 totalMassDifferenceDoubleSingle = subtractDoubleSinglePairGpu(secondTotalReconstructedMassDoubleSingle, firstTotalReconstructedMassDoubleSingle);
    const float2 lowerTemperatureDifferenceDoubleSingle = (firstLowerMass > 0.0 && secondLowerMass > 0.0)
        ? subtractDoubleSinglePairGpu(secondLowerTemperatureDoubleSingle, firstLowerTemperatureDoubleSingle)
        : float2(0.0, 0.0);

    // Upper-layer hydrostatic reconstruction at max(Phi_12_L, Phi_12_R), followed by Audusse-bounded lower-layer
    // slab reconstruction m_1* = min(m_1 * w_1, max(0, m_tot* - m_2*)) between max(Phi_s) and max(Phi_12).
    const float2 interfaceGeopotentialDifferenceDoubleSingle = computeInterfaceGeopotentialDifferenceDoubleSingleGpu(
        surfaceGeopotentialDifferenceDoubleSingle, firstLowerMassDoubleSingle, firstUpperMassDoubleSingle,
        secondLowerMassDoubleSingle, secondUpperMassDoubleSingle, edgeLowerTemperatureDoubleSingle,
        lowerTemperatureDifferenceDoubleSingle, specificGasConstant
    );
    float2 firstUpperWeightDoubleSingle = float2(1.0, 0.0);
    float2 secondUpperWeightDoubleSingle = float2(1.0, 0.0);
    if (firstUpperMass > 0.0 || secondUpperMass > 0.0) {
        const float2 clampedUpperEdgeTemperature = ((edgeUpperTemperatureDoubleSingle.x + edgeUpperTemperatureDoubleSingle.y) >= minimumAtmosphereTemperature)
            ? edgeUpperTemperatureDoubleSingle
            : float2(minimumAtmosphereTemperature, 0.0);
        computeWellBalancedInterfaceWeightsGpu(
            interfaceGeopotentialDifferenceDoubleSingle, specificGasConstant, clampedUpperEdgeTemperature,
            firstUpperWeightDoubleSingle, secondUpperWeightDoubleSingle
        );
    }
    const float2 firstUpperReconstructedMassDoubleSingle = multiplyDoubleSinglePairGpu(firstUpperMassDoubleSingle, firstUpperWeightDoubleSingle);
    const float2 secondUpperReconstructedMassDoubleSingle = multiplyDoubleSinglePairGpu(secondUpperMassDoubleSingle, secondUpperWeightDoubleSingle);
    const float2 upperMassDifferenceDoubleSingle = subtractDoubleSinglePairGpu(secondUpperReconstructedMassDoubleSingle, firstUpperReconstructedMassDoubleSingle);
    const float2 upperTemperatureDifferenceDoubleSingle = (firstUpperMass > 0.0 && secondUpperMass > 0.0)
        ? subtractDoubleSinglePairGpu(secondUpperTemperatureDoubleSingle, firstUpperTemperatureDoubleSingle)
        : float2(0.0, 0.0);

    const float2 firstLowerReconstructedMassDoubleSingle = reconstructHydrostaticLowerMassDoubleSingleGpu(
        firstLowerMassDoubleSingle, firstLowerWeightDoubleSingle, firstTotalReconstructedMassDoubleSingle, firstUpperReconstructedMassDoubleSingle
    );
    const float2 secondLowerReconstructedMassDoubleSingle = reconstructHydrostaticLowerMassDoubleSingleGpu(
        secondLowerMassDoubleSingle, secondLowerWeightDoubleSingle, secondTotalReconstructedMassDoubleSingle, secondUpperReconstructedMassDoubleSingle
    );
    const float2 lowerMassDifferenceDoubleSingle = subtractDoubleSinglePairGpu(secondLowerReconstructedMassDoubleSingle, firstLowerReconstructedMassDoubleSingle);

    const float firstLowerReconstructedMass = max(0.0, firstLowerReconstructedMassDoubleSingle.x + firstLowerReconstructedMassDoubleSingle.y);
    const float secondLowerReconstructedMass = max(0.0, secondLowerReconstructedMassDoubleSingle.x + secondLowerReconstructedMassDoubleSingle.y);
    const float meanLowerReconstructedMass = 0.5 * (firstLowerReconstructedMass + secondLowerReconstructedMass);
    const float meanTotalReconstructedMass = 0.5 * (
        max(0.0, firstTotalReconstructedMassDoubleSingle.x + firstTotalReconstructedMassDoubleSingle.y) +
        max(0.0, secondTotalReconstructedMassDoubleSingle.x + secondTotalReconstructedMassDoubleSingle.y)
    );
    const float firstLowerBaroclinicWeight = computeLowerLayerBaroclinicWeightGpu(firstLowerMass, firstUpperMass);
    const float secondLowerBaroclinicWeight = computeLowerLayerBaroclinicWeightGpu(secondLowerMass, secondUpperMass);
    const float meanBaroclinicWeight = 0.5 * (firstLowerBaroclinicWeight + secondLowerBaroclinicWeight);
    const float edgeLowerTemperatureScalar = max(edgeLowerTemperatureDoubleSingle.x + edgeLowerTemperatureDoubleSingle.y, 0.0);
    const float lowerEdgePressureJump = meanLowerReconstructedMass * (
        specificGasConstant * edgeLowerTemperatureScalar *
            ((totalMassDifferenceDoubleSingle.x + totalMassDifferenceDoubleSingle.y) / max(meanTotalReconstructedMass, minimumMassRegularization)) +
        specificGasConstant * meanBaroclinicWeight *
            (lowerTemperatureDifferenceDoubleSingle.x + lowerTemperatureDifferenceDoubleSingle.y)
    );

    const float firstUpperReconstructedMass = max(0.0, firstUpperReconstructedMassDoubleSingle.x + firstUpperReconstructedMassDoubleSingle.y);
    const float secondUpperReconstructedMass = max(0.0, secondUpperReconstructedMassDoubleSingle.x + secondUpperReconstructedMassDoubleSingle.y);
    const float meanUpperReconstructedMass = 0.5 * (firstUpperReconstructedMass + secondUpperReconstructedMass);
    const float edgeUpperTemperatureScalar = max(edgeUpperTemperatureDoubleSingle.x + edgeUpperTemperatureDoubleSingle.y, 0.0);
    const float upperEdgePressureJump =
        specificGasConstant * edgeUpperTemperatureScalar * (upperMassDifferenceDoubleSingle.x + upperMassDifferenceDoubleSingle.y) +
        specificGasConstant * meanUpperReconstructedMass * (upperTemperatureDifferenceDoubleSingle.x + upperTemperatureDifferenceDoubleSingle.y);

    const float3 firstLowerVelocity = (firstLowerMass > 0.0) ? (firstAtmosphere.lowerLayerMomentumAndTemperature.xyz / max(firstLowerMass, minimumMassRegularization)) : float3(0.0, 0.0, 0.0);
    const float3 secondLowerVelocity = (secondLowerMass > 0.0) ? (secondAtmosphere.lowerLayerMomentumAndTemperature.xyz / max(secondLowerMass, minimumMassRegularization)) : float3(0.0, 0.0, 0.0);
    const float3 firstUpperVelocity = (firstUpperMass > 0.0) ? (firstAtmosphere.upperLayerMomentumAndTemperature.xyz / max(firstUpperMass, minimumMassRegularization)) : float3(0.0, 0.0, 0.0);
    const float3 secondUpperVelocity = (secondUpperMass > 0.0) ? (secondAtmosphere.upperLayerMomentumAndTemperature.xyz / max(secondUpperMass, minimumMassRegularization)) : float3(0.0, 0.0, 0.0);

    const float firstLowerTemperature = max(firstLowerTemperatureDoubleSingle.x + firstLowerTemperatureDoubleSingle.y, 0.0);
    const float secondLowerTemperature = max(secondLowerTemperatureDoubleSingle.x + secondLowerTemperatureDoubleSingle.y, 0.0);
    const float firstUpperTemperature = max(firstUpperTemperatureDoubleSingle.x + firstUpperTemperatureDoubleSingle.y, 0.0);
    const float secondUpperTemperature = max(secondUpperTemperatureDoubleSingle.x + secondUpperTemperatureDoubleSingle.y, 0.0);
    const float4 firstGeopotentialOffsets = computeTwoLayerGeopotentialOffsetsGpu(
        surfaceGravity, firstCell.substrateAndMaterial.x, firstCell.depthAndMomentum.x,
        firstLowerMass, firstUpperMass, firstLowerBaroclinicWeight, specificGasConstant, firstLowerTemperature, firstUpperTemperature
    );
    const float4 secondGeopotentialOffsets = computeTwoLayerGeopotentialOffsetsGpu(
        surfaceGravity, secondCell.substrateAndMaterial.x, secondCell.depthAndMomentum.x,
        secondLowerMass, secondUpperMass, secondLowerBaroclinicWeight, specificGasConstant, secondLowerTemperature, secondUpperTemperature
    );

    AtmosphereLayerEdgeFluxInputGpu lowerInput;
    lowerInput.edgeLengthMeters = edge.edgeLengthMeters;
    lowerInput.substepDeltaSeconds = dynamicsUniforms.substepDeltaSeconds;
    lowerInput.maximumEdgeOutflowDonorFraction = maximumOutflowFraction;
    lowerInput.minimumRegularizationColumnMass = minimumMassRegularization;
    lowerInput.firstCellAreaSquareMeters = firstTopology.areaAndCounts.x;
    lowerInput.secondCellAreaSquareMeters = secondTopology.areaAndCounts.x;
    lowerInput.firstMass = firstLowerMass;
    lowerInput.secondMass = secondLowerMass;
    lowerInput.firstReconstructedMass = firstLowerReconstructedMass;
    lowerInput.secondReconstructedMass = secondLowerReconstructedMass;
    lowerInput.reconstructedMassDifference = lowerMassDifferenceDoubleSingle.x + lowerMassDifferenceDoubleSingle.y;
    lowerInput.firstTotalSpecificEnergy = computeLayerSpecificTotalEnergyGpu(firstLowerMass, firstAtmosphere.layerEnthalpyDoubleSingle.xy, firstAtmosphere.lowerLayerMomentumAndTemperature.xyz, firstGeopotentialOffsets.x);
    lowerInput.secondTotalSpecificEnergy = computeLayerSpecificTotalEnergyGpu(secondLowerMass, secondAtmosphere.layerEnthalpyDoubleSingle.xy, secondAtmosphere.lowerLayerMomentumAndTemperature.xyz, secondGeopotentialOffsets.x);
    lowerInput.firstPressureWorkSpecificEnergy = firstGeopotentialOffsets.z;
    lowerInput.secondPressureWorkSpecificEnergy = secondGeopotentialOffsets.z;
    lowerInput.firstVelocity = firstLowerVelocity;
    lowerInput.secondVelocity = secondLowerVelocity;
    lowerInput.outwardFirstTangent = edge.outwardFirst.xyz;
    lowerInput.outwardSecondTangent = edge.outwardSecond.xyz;
    lowerInput.firstAcousticSpeed = (firstLowerMass > 0.0) ? sqrt(max(adiabaticIndexGamma * specificGasConstant * firstLowerTemperature, 0.0)) : 0.0;
    lowerInput.secondAcousticSpeed = (secondLowerMass > 0.0) ? sqrt(max(adiabaticIndexGamma * specificGasConstant * secondLowerTemperature, 0.0)) : 0.0;
    lowerInput.edgePressureJumpNewtonsPerMeter = lowerEdgePressureJump;

    AtmosphereLayerEdgeFluxInputGpu upperInput = lowerInput;
    upperInput.firstMass = firstUpperMass;
    upperInput.secondMass = secondUpperMass;
    upperInput.firstReconstructedMass = firstUpperReconstructedMass;
    upperInput.secondReconstructedMass = secondUpperReconstructedMass;
    upperInput.reconstructedMassDifference = upperMassDifferenceDoubleSingle.x + upperMassDifferenceDoubleSingle.y;
    upperInput.firstTotalSpecificEnergy = computeLayerSpecificTotalEnergyGpu(firstUpperMass, firstAtmosphere.layerEnthalpyDoubleSingle.zw, firstAtmosphere.upperLayerMomentumAndTemperature.xyz, firstGeopotentialOffsets.y);
    upperInput.secondTotalSpecificEnergy = computeLayerSpecificTotalEnergyGpu(secondUpperMass, secondAtmosphere.layerEnthalpyDoubleSingle.zw, secondAtmosphere.upperLayerMomentumAndTemperature.xyz, secondGeopotentialOffsets.y);
    upperInput.firstPressureWorkSpecificEnergy = firstGeopotentialOffsets.w;
    upperInput.secondPressureWorkSpecificEnergy = secondGeopotentialOffsets.w;
    upperInput.firstVelocity = firstUpperVelocity;
    upperInput.secondVelocity = secondUpperVelocity;
    upperInput.firstAcousticSpeed = (firstUpperMass > 0.0) ? sqrt(max(adiabaticIndexGamma * specificGasConstant * firstUpperTemperature, 0.0)) : 0.0;
    upperInput.secondAcousticSpeed = (secondUpperMass > 0.0) ? sqrt(max(adiabaticIndexGamma * specificGasConstant * secondUpperTemperature, 0.0)) : 0.0;
    upperInput.edgePressureJumpNewtonsPerMeter = upperEdgePressureJump;

    PlanetAtmosphereEdgeFlux outputFlux;
    computeAtmosphereLayerRusanovEdgeFluxGpu(lowerInput, outputFlux.lowerScalarAndNormalFluxes, outputFlux.lowerTangentialMomentumFlux);
    computeAtmosphereLayerRusanovEdgeFluxGpu(upperInput, outputFlux.upperScalarAndNormalFluxes, outputFlux.upperTangentialMomentumFlux);
    planetAtmosphereEdgeFluxesOutput[edgeIndex] = outputFlux;
}
