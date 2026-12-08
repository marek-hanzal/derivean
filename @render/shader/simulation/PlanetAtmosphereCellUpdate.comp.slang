#include "simulation/DoubleSingleCommon.slang"
#include "simulation/atmosphere/AtmosphereColumnForcesAndVerticalExchange.slang"
#include "simulation/atmosphere/PlanetAtmosphereCellState.slang"
#include "simulation/atmosphere/PlanetAtmosphereDynamicsUniforms.slang"
#include "simulation/atmosphere/PlanetAtmosphereEdgeFlux.slang"
#include "simulation/atmosphere/PlanetAtmosphereUniforms.slang"
#include "simulation/math/CoriolisRotation.slang"
#include "simulation/planet/PlanetCellState.slang"
#include "simulation/planet/PlanetCellTopology.slang"
#include "simulation/planet/PlanetEdgeGeometry.slang"

#ifdef DERIVEAN_DXIL
ConstantBuffer<PlanetAtmosphereDynamicsUniforms> dynamicsUniforms : register(b0, space2);
ConstantBuffer<PlanetAtmosphereUniforms> atmosphereUniforms : register(b1, space2);
StructuredBuffer<PlanetCellTopology> planetTopologies : register(t0, space0);
StructuredBuffer<PlanetEdgeGeometry> planetEdges : register(t1, space0);
StructuredBuffer<PlanetCellState> planetCellStatesInput : register(t2, space0);
StructuredBuffer<PlanetAtmosphereCellState> planetAtmosphereCellStatesInput : register(t3, space0);
StructuredBuffer<PlanetAtmosphereEdgeFlux> planetAtmosphereEdgeFluxesInput : register(t4, space0);
RWStructuredBuffer<PlanetAtmosphereCellState> planetAtmosphereCellStatesOutput : register(u0, space1);
#else
ConstantBuffer<PlanetAtmosphereDynamicsUniforms> dynamicsUniforms;
ConstantBuffer<PlanetAtmosphereUniforms> atmosphereUniforms;
StructuredBuffer<PlanetCellTopology> planetTopologies;
StructuredBuffer<PlanetEdgeGeometry> planetEdges;
StructuredBuffer<PlanetCellState> planetCellStatesInput;
StructuredBuffer<PlanetAtmosphereCellState> planetAtmosphereCellStatesInput;
StructuredBuffer<PlanetAtmosphereEdgeFlux> planetAtmosphereEdgeFluxesInput;
RWStructuredBuffer<PlanetAtmosphereCellState> planetAtmosphereCellStatesOutput;
#endif

// Two-layer SCVT atmosphere dynamics cell update: conservative FVM flux divergence, tangent projection,
// signed Coriolis rotation, Garratt (1992) surface+orographic drag, vertical overturning & shear mixing,
// and exact 48-bit total-energy closure (#384).
[shader("compute")]
[numthreads(64, 1, 1)]
void csMain(uint3 dispatchThreadIdentifier : SV_DispatchThreadID) {
    const uint cellIndex = dispatchThreadIdentifier.x;
    if (cellIndex >= dynamicsUniforms.cellCount) {
        return;
    }

    PlanetAtmosphereCellState currentState = planetAtmosphereCellStatesInput[cellIndex];
    const float substepDeltaSeconds = dynamicsUniforms.substepDeltaSeconds;
    if (dynamicsUniforms.numericalStabilityParameters.w <= 0.5 ||
        substepDeltaSeconds <= 0.0 ||
        atmosphereUniforms.atmosphereFlagsAndThermodynamics.x <= 0.5) {
        planetAtmosphereCellStatesOutput[cellIndex] = currentState;
        return;
    }

    const PlanetCellTopology topology = planetTopologies[cellIndex];
    const PlanetCellState surfaceCell = planetCellStatesInput[cellIndex];
    const float3 unitNormal = topology.directionAndInverseArea.xyz;
    const float inverseArea = topology.directionAndInverseArea.w;
    const uint incidentCount = min(uint(topology.areaAndCounts.z + 0.5), 6u);
    const uint edgeIndices[6] = {
        topology.incidentEdgesLow.x, topology.incidentEdgesLow.y, topology.incidentEdgesLow.z,
        topology.incidentEdgesLow.w, topology.incidentEdgesHigh.x, topology.incidentEdgesHigh.y,
    };
    const float edgeSigns[6] = {
        topology.incidentSignsLow.x, topology.incidentSignsLow.y, topology.incidentSignsLow.z,
        topology.incidentSignsLow.w, topology.incidentSignsHigh.x, topology.incidentSignsHigh.y,
    };

    float accumulatedLowerMassFlux = 0.0;
    float accumulatedLowerEnergyFlux = 0.0;
    float3 accumulatedLowerMomentumFlux = float3(0.0, 0.0, 0.0);
    float accumulatedUpperMassFlux = 0.0;
    float accumulatedUpperEnergyFlux = 0.0;
    float3 accumulatedUpperMomentumFlux = float3(0.0, 0.0, 0.0);

    for (uint slotIndex = 0u; slotIndex < incidentCount; ++slotIndex) {
        const uint edgeIndex = edgeIndices[slotIndex];
        const float edgeSign = edgeSigns[slotIndex];
        const PlanetAtmosphereEdgeFlux flux = planetAtmosphereEdgeFluxesInput[edgeIndex];
        const PlanetEdgeGeometry edge = planetEdges[edgeIndex];

        accumulatedLowerMassFlux -= edgeSign * flux.lowerScalarAndNormalFluxes.x;
        accumulatedLowerEnergyFlux -= edgeSign * flux.lowerScalarAndNormalFluxes.y;
        accumulatedUpperMassFlux -= edgeSign * flux.upperScalarAndNormalFluxes.x;
        accumulatedUpperEnergyFlux -= edgeSign * flux.upperScalarAndNormalFluxes.y;

        if (edgeSign > 0.0) {
            accumulatedLowerMomentumFlux -= flux.lowerScalarAndNormalFluxes.z * edge.outwardFirst.xyz + flux.lowerTangentialMomentumFlux.xyz;
            accumulatedUpperMomentumFlux -= flux.upperScalarAndNormalFluxes.z * edge.outwardFirst.xyz + flux.upperTangentialMomentumFlux.xyz;
        } else {
            accumulatedLowerMomentumFlux -= flux.lowerScalarAndNormalFluxes.w * edge.outwardSecond.xyz - flux.lowerTangentialMomentumFlux.xyz;
            accumulatedUpperMomentumFlux -= flux.upperScalarAndNormalFluxes.w * edge.outwardSecond.xyz - flux.upperTangentialMomentumFlux.xyz;
        }
    }

    float2 lowerMassDoubleSingle = currentState.layerColumnMassDoubleSingle.xy;
    float2 upperMassDoubleSingle = currentState.layerColumnMassDoubleSingle.zw;
    float2 lowerTotalEnergyDoubleSingle = currentState.layerEnthalpyDoubleSingle.xy;
    float2 upperTotalEnergyDoubleSingle = currentState.layerEnthalpyDoubleSingle.zw;
    float3 lowerMomentum = currentState.lowerLayerMomentumAndTemperature.xyz;
    float3 upperMomentum = currentState.upperLayerMomentumAndTemperature.xyz;

    const float initialLowerMass = max(0.0, lowerMassDoubleSingle.x + lowerMassDoubleSingle.y);
    const float initialUpperMass = max(0.0, upperMassDoubleSingle.x + upperMassDoubleSingle.y);
    if (initialLowerMass > 0.0) {
        addDoubleSingleFastMathSafe(lowerTotalEnergyDoubleSingle.x, lowerTotalEnergyDoubleSingle.y, 0.5 * dot(lowerMomentum, lowerMomentum) / initialLowerMass);
    } else {
        lowerMomentum = float3(0.0, 0.0, 0.0);
    }
    if (initialUpperMass > 0.0) {
        addDoubleSingleFastMathSafe(upperTotalEnergyDoubleSingle.x, upperTotalEnergyDoubleSingle.y, 0.5 * dot(upperMomentum, upperMomentum) / initialUpperMass);
    } else {
        upperMomentum = float3(0.0, 0.0, 0.0);
    }

    const float timeOverArea = substepDeltaSeconds * inverseArea;
    if (accumulatedLowerMassFlux != 0.0) {
        addDoubleSingleFastMathSafe(lowerMassDoubleSingle.x, lowerMassDoubleSingle.y, timeOverArea * accumulatedLowerMassFlux);
    }
    if (accumulatedUpperMassFlux != 0.0) {
        addDoubleSingleFastMathSafe(upperMassDoubleSingle.x, upperMassDoubleSingle.y, timeOverArea * accumulatedUpperMassFlux);
    }
    if (accumulatedLowerEnergyFlux != 0.0) {
        addDoubleSingleFastMathSafe(lowerTotalEnergyDoubleSingle.x, lowerTotalEnergyDoubleSingle.y, timeOverArea * accumulatedLowerEnergyFlux);
    }
    if (accumulatedUpperEnergyFlux != 0.0) {
        addDoubleSingleFastMathSafe(upperTotalEnergyDoubleSingle.x, upperTotalEnergyDoubleSingle.y, timeOverArea * accumulatedUpperEnergyFlux);
    }

    const float lowerMass = max(0.0, lowerMassDoubleSingle.x + lowerMassDoubleSingle.y);
    const float upperMass = max(0.0, upperMassDoubleSingle.x + upperMassDoubleSingle.y);
    lowerMomentum = (lowerMass > 0.0) ? (lowerMomentum + timeOverArea * accumulatedLowerMomentumFlux) : float3(0.0, 0.0, 0.0);
    upperMomentum = (upperMass > 0.0) ? (upperMomentum + timeOverArea * accumulatedUpperMomentumFlux) : float3(0.0, 0.0, 0.0);
    lowerMomentum -= unitNormal * dot(lowerMomentum, unitNormal);
    upperMomentum -= unitNormal * dot(upperMomentum, unitNormal);

    // Exact kinetic-energy-conserving signed Coriolis rotation (+Omega, 0, -Omega symmetry controls).
    const float signedCoriolisAngularVelocity = dynamicsUniforms.signedCoriolisAngularVelocityRadiansPerSecond;
    if (abs(signedCoriolisAngularVelocity) > 0.0) {
        const float coriolisAngle = 2.0 * signedCoriolisAngularVelocity * unitNormal.y * substepDeltaSeconds;
        float cosineAngle, sineAngle;
        computeCoriolisRotationCoefficients(coriolisAngle, cosineAngle, sineAngle);
        lowerMomentum = cosineAngle * lowerMomentum - sineAngle * cross(unitNormal, lowerMomentum);
        upperMomentum = cosineAngle * upperMomentum - sineAngle * cross(unitNormal, upperMomentum);
    }

    applyAtmosphereDragDampingGpu(
        dynamicsUniforms, atmosphereUniforms, lowerMass, upperMass, lowerTotalEnergyDoubleSingle,
        surfaceCell.substrateAndMaterial.x + surfaceCell.depthAndMomentum.x, lowerMomentum, upperMomentum
    );
    applyAtmosphereVerticalExchangeGpu(
        dynamicsUniforms, lowerMassDoubleSingle, upperMassDoubleSingle,
        lowerTotalEnergyDoubleSingle, upperTotalEnergyDoubleSingle, lowerMomentum, upperMomentum
    );

    const float specificHeatCapacity = max(atmosphereUniforms.atmosphereFlagsAndThermodynamics.y, 0.0);
    const float minimumAtmosphereTemperature = max(atmosphereUniforms.atmosphereConvectionAndBounds.z, 0.0);
    float updatedLowerTemperature = 0.0;
    float updatedUpperTemperature = 0.0;
    finalizeAtmosphereLayerThermodynamicsGpu(
        lowerMassDoubleSingle, specificHeatCapacity, minimumAtmosphereTemperature,
        lowerMomentum, lowerTotalEnergyDoubleSingle, updatedLowerTemperature
    );
    finalizeAtmosphereLayerThermodynamicsGpu(
        upperMassDoubleSingle, specificHeatCapacity, minimumAtmosphereTemperature,
        upperMomentum, upperTotalEnergyDoubleSingle, updatedUpperTemperature
    );

    PlanetAtmosphereCellState outputState = currentState;
    outputState.layerColumnMassDoubleSingle = float4(lowerMassDoubleSingle, upperMassDoubleSingle);
    outputState.lowerLayerMomentumAndTemperature = float4(lowerMomentum, updatedLowerTemperature);
    outputState.upperLayerMomentumAndTemperature = float4(upperMomentum, updatedUpperTemperature);
    outputState.layerEnthalpyDoubleSingle = float4(lowerTotalEnergyDoubleSingle, upperTotalEnergyDoubleSingle);
    planetAtmosphereCellStatesOutput[cellIndex] = outputState;
}
