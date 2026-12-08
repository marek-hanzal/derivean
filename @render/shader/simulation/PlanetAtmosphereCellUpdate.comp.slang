#include "simulation/DoubleSingleCommon.slang"
#include "simulation/atmosphere/AtmosphereColumnForcesAndVerticalExchange.slang"
#include "simulation/atmosphere/AtmosphereDoubleSingleMath.slang"
#include "simulation/atmosphere/AtmosphereGeopotentialAccounting.slang"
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
StructuredBuffer<PlanetAtmosphereCellState> planetAtmosphereBaseCellStatesInput : register(t5, space0);
RWStructuredBuffer<PlanetAtmosphereCellState> planetAtmosphereCellStatesOutput : register(u0, space1);
RWStructuredBuffer<uint> planetAtmospherePeakWaveSpeedBits : register(u1, space1);
#else
ConstantBuffer<PlanetAtmosphereDynamicsUniforms> dynamicsUniforms;
ConstantBuffer<PlanetAtmosphereUniforms> atmosphereUniforms;
StructuredBuffer<PlanetCellTopology> planetTopologies;
StructuredBuffer<PlanetEdgeGeometry> planetEdges;
StructuredBuffer<PlanetCellState> planetCellStatesInput;
StructuredBuffer<PlanetAtmosphereCellState> planetAtmosphereCellStatesInput;
StructuredBuffer<PlanetAtmosphereEdgeFlux> planetAtmosphereEdgeFluxesInput;
StructuredBuffer<PlanetAtmosphereCellState> planetAtmosphereBaseCellStatesInput;
RWStructuredBuffer<PlanetAtmosphereCellState> planetAtmosphereCellStatesOutput;
RWStructuredBuffer<uint> planetAtmospherePeakWaveSpeedBits;
#endif

groupshared uint sharedMaximumWaveSpeedBits[64];

// Two-layer SCVT atmosphere dynamics cell update: conservative 48-bit FVM flux divergence including
// hydrostatic orographic geopotential work (Suarez & Takacs 1995 §3.2 eq. 23; Berrisford et al. 2011
// §4.4 eq. 9), tangent projection, Lawson (1967) integrating-factor SSP-RK2 exact Coriolis rotation,
// Garratt (1992) surface+orographic drag, vertical exchange, and peak wave-speed telemetry (#384).
[shader("compute")]
[numthreads(64, 1, 1)]
void csMain(
    uint3 dispatchThreadIdentifier : SV_DispatchThreadID,
    uint3 groupThreadIdentifier : SV_GroupThreadID
) {
    const uint cellIndex = dispatchThreadIdentifier.x;
    float localPeakWaveSpeedMetersPerSecond = 0.0;

    if (cellIndex < dynamicsUniforms.cellCount) {
        PlanetAtmosphereCellState currentState = planetAtmosphereCellStatesInput[cellIndex];
        const float substepDeltaSeconds = dynamicsUniforms.substepDeltaSeconds;
        if (dynamicsUniforms.numericalStabilityParameters.w <= 0.5 ||
            substepDeltaSeconds <= 0.0 ||
            atmosphereUniforms.atmosphereFlagsAndThermodynamics.x <= 0.5) {
            planetAtmosphereCellStatesOutput[cellIndex] = currentState;
        } else {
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

            float2 accumulatedLowerMassFluxDoubleSingle = float2(0.0, 0.0);
            float2 accumulatedLowerEnergyFluxDoubleSingle = float2(0.0, 0.0);
            float3 accumulatedLowerMomentumFlux = float3(0.0, 0.0, 0.0);
            float2 accumulatedUpperMassFluxDoubleSingle = float2(0.0, 0.0);
            float2 accumulatedUpperEnergyFluxDoubleSingle = float2(0.0, 0.0);
            float3 accumulatedUpperMomentumFlux = float3(0.0, 0.0, 0.0);

            for (uint slotIndex = 0u; slotIndex < incidentCount; ++slotIndex) {
                const uint edgeIndex = edgeIndices[slotIndex];
                const float edgeSign = edgeSigns[slotIndex];
                const PlanetAtmosphereEdgeFlux flux = planetAtmosphereEdgeFluxesInput[edgeIndex];
                const PlanetEdgeGeometry edge = planetEdges[edgeIndex];

                addDoubleSingleFastMathSafe(accumulatedLowerMassFluxDoubleSingle.x, accumulatedLowerMassFluxDoubleSingle.y, -edgeSign * flux.lowerScalarAndNormalFluxes.x);
                addDoubleSingleFastMathSafe(accumulatedLowerEnergyFluxDoubleSingle.x, accumulatedLowerEnergyFluxDoubleSingle.y, -edgeSign * flux.lowerScalarAndNormalFluxes.y);
                addDoubleSingleFastMathSafe(accumulatedUpperMassFluxDoubleSingle.x, accumulatedUpperMassFluxDoubleSingle.y, -edgeSign * flux.upperScalarAndNormalFluxes.x);
                addDoubleSingleFastMathSafe(accumulatedUpperEnergyFluxDoubleSingle.x, accumulatedUpperEnergyFluxDoubleSingle.y, -edgeSign * flux.upperScalarAndNormalFluxes.y);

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
            float2 lowerEnthalpyPlusKineticDoubleSingle = currentState.layerEnthalpyDoubleSingle.xy;
            float2 upperEnthalpyPlusKineticDoubleSingle = currentState.layerEnthalpyDoubleSingle.zw;
            float3 lowerMomentum = currentState.lowerLayerMomentumAndTemperature.xyz;
            float3 upperMomentum = currentState.upperLayerMomentumAndTemperature.xyz;

            const float initialLowerMass = max(0.0, lowerMassDoubleSingle.x + lowerMassDoubleSingle.y);
            const float initialUpperMass = max(0.0, upperMassDoubleSingle.x + upperMassDoubleSingle.y);
            if (initialLowerMass > 1.0e-12) {
                addDoubleSingleFastMathSafe(lowerEnthalpyPlusKineticDoubleSingle.x, lowerEnthalpyPlusKineticDoubleSingle.y, 0.5 * dot(lowerMomentum, lowerMomentum) / initialLowerMass);
            } else {
                lowerMomentum = float3(0.0, 0.0, 0.0);
            }
            if (initialUpperMass > 1.0e-12) {
                addDoubleSingleFastMathSafe(upperEnthalpyPlusKineticDoubleSingle.x, upperEnthalpyPlusKineticDoubleSingle.y, 0.5 * dot(upperMomentum, upperMomentum) / initialUpperMass);
            } else {
                upperMomentum = float3(0.0, 0.0, 0.0);
            }

            const float specificHeatCapacity = max(atmosphereUniforms.atmosphereFlagsAndThermodynamics.y, 0.0);
            const float specificGasConstant = max(atmosphereUniforms.atmosphereFlagsAndThermodynamics.z, 0.0);
            const float minimumAtmosphereTemperature = max(atmosphereUniforms.atmosphereConvectionAndBounds.z, 0.0);
            const float maximumAtmosphereTemperature = max(atmosphereUniforms.atmosphereConvectionAndBounds.w, minimumAtmosphereTemperature);
            const float minimumMassRegularization = max(dynamicsUniforms.numericalStabilityParameters.y, 1.0e-6);
            const float adiabaticIndexGamma = max(dynamicsUniforms.numericalStabilityParameters.z, 1.0);
            const float surfaceGravity = max(atmosphereUniforms.atmosphereGravityAndReserved.x, 0.0);
            const float initialLowerTemperature = (initialLowerMass > 0.0 && specificHeatCapacity > 0.0)
                ? max((currentState.layerEnthalpyDoubleSingle.x + currentState.layerEnthalpyDoubleSingle.y) /
                          (initialLowerMass * specificHeatCapacity), 0.0)
                : 0.0;
            const float2 surfaceGeopotentialDoubleSingle = computeSurfaceGeopotentialDoubleSingleGpu(
                surfaceGravity, surfaceCell.substrateAndMaterial.x, surfaceCell.depthAndMomentum.x
            );
            const float timeOverArea = substepDeltaSeconds * inverseArea;
            const float2 timeOverAreaDoubleSingle = float2(timeOverArea, 0.0);

            if (accumulatedLowerMassFluxDoubleSingle.x != 0.0 || accumulatedLowerMassFluxDoubleSingle.y != 0.0 ||
                accumulatedLowerEnergyFluxDoubleSingle.x != 0.0 || accumulatedLowerEnergyFluxDoubleSingle.y != 0.0) {
                const float2 deltaLowerMassDoubleSingle = multiplyDoubleSinglePairGpu(timeOverAreaDoubleSingle, accumulatedLowerMassFluxDoubleSingle);
                const float2 deltaLowerTotalEnergyDoubleSingle = multiplyDoubleSinglePairGpu(timeOverAreaDoubleSingle, accumulatedLowerEnergyFluxDoubleSingle);
                const float2 lowerGeopotentialWorkDoubleSingle = multiplyDoubleSinglePairGpu(deltaLowerMassDoubleSingle, surfaceGeopotentialDoubleSingle);
                lowerMassDoubleSingle = addDoubleSinglePairGpu(lowerMassDoubleSingle, deltaLowerMassDoubleSingle);
                lowerEnthalpyPlusKineticDoubleSingle = addDoubleSinglePairGpu(
                    lowerEnthalpyPlusKineticDoubleSingle,
                    subtractDoubleSinglePairGpu(deltaLowerTotalEnergyDoubleSingle, lowerGeopotentialWorkDoubleSingle)
                );
            }
            float2 deltaUpperMassDoubleSingle = float2(0.0, 0.0);
            if (accumulatedUpperMassFluxDoubleSingle.x != 0.0 || accumulatedUpperMassFluxDoubleSingle.y != 0.0 ||
                accumulatedUpperEnergyFluxDoubleSingle.x != 0.0 || accumulatedUpperEnergyFluxDoubleSingle.y != 0.0) {
                deltaUpperMassDoubleSingle = multiplyDoubleSinglePairGpu(timeOverAreaDoubleSingle, accumulatedUpperMassFluxDoubleSingle);
                const float2 deltaUpperTotalEnergyDoubleSingle = multiplyDoubleSinglePairGpu(timeOverAreaDoubleSingle, accumulatedUpperEnergyFluxDoubleSingle);
                const float2 upperGeopotentialWorkDoubleSingle = multiplyDoubleSinglePairGpu(deltaUpperMassDoubleSingle, surfaceGeopotentialDoubleSingle);
                upperMassDoubleSingle = addDoubleSinglePairGpu(upperMassDoubleSingle, deltaUpperMassDoubleSingle);
                upperEnthalpyPlusKineticDoubleSingle = addDoubleSinglePairGpu(
                    upperEnthalpyPlusKineticDoubleSingle,
                    subtractDoubleSinglePairGpu(deltaUpperTotalEnergyDoubleSingle, upperGeopotentialWorkDoubleSingle)
                );
            }

            const float lowerMass = max(0.0, lowerMassDoubleSingle.x + lowerMassDoubleSingle.y);
            const float upperMass = max(0.0, upperMassDoubleSingle.x + upperMassDoubleSingle.y);
            lowerMomentum = (lowerMass > 0.0) ? (lowerMomentum + timeOverArea * accumulatedLowerMomentumFlux) : float3(0.0, 0.0, 0.0);
            upperMomentum = (upperMass > 0.0) ? (upperMomentum + timeOverArea * accumulatedUpperMomentumFlux) : float3(0.0, 0.0, 0.0);
            lowerMomentum -= unitNormal * dot(lowerMomentum, unitNormal);
            upperMomentum -= unitNormal * dot(upperMomentum, unitNormal);

            const bool isFinalStrongStabilityStage = (dynamicsUniforms.numericalStabilityParameters.w > 1.5);
            const float coriolisAngle =
                2.0 * dynamicsUniforms.signedCoriolisAngularVelocityRadiansPerSecond * unitNormal.y * substepDeltaSeconds;
            if (!isFinalStrongStabilityStage && abs(coriolisAngle) > 0.0) {
                float cosineAngle, sineAngle;
                computeCoriolisRotationCoefficients(coriolisAngle, cosineAngle, sineAngle);
                lowerMomentum = cosineAngle * lowerMomentum - sineAngle * cross(unitNormal, lowerMomentum);
                upperMomentum = cosineAngle * upperMomentum - sineAngle * cross(unitNormal, upperMomentum);
            }

            applyConservativeInterlayerPressureWorkGpu(
                initialLowerMass, initialUpperMass, lowerMass, upperMass, deltaUpperMassDoubleSingle,
                initialLowerTemperature, specificGasConstant, specificHeatCapacity,
                minimumAtmosphereTemperature, maximumAtmosphereTemperature, lowerMomentum, upperMomentum,
                lowerEnthalpyPlusKineticDoubleSingle, upperEnthalpyPlusKineticDoubleSingle
            );
            if (isFinalStrongStabilityStage) {
                blendLawsonStrongStabilityStageTwoGpu(
                    planetAtmosphereBaseCellStatesInput[cellIndex], unitNormal, coriolisAngle,
                    lowerMassDoubleSingle, upperMassDoubleSingle,
                    lowerEnthalpyPlusKineticDoubleSingle, upperEnthalpyPlusKineticDoubleSingle,
                    lowerMomentum, upperMomentum
                );
                const float blendedLowerMass = max(0.0, lowerMassDoubleSingle.x + lowerMassDoubleSingle.y);
                const float blendedUpperMass = max(0.0, upperMassDoubleSingle.x + upperMassDoubleSingle.y);
                applyAtmosphereDragDampingGpu(
                    dynamicsUniforms, atmosphereUniforms, blendedLowerMass, blendedUpperMass,
                    lowerEnthalpyPlusKineticDoubleSingle,
                    surfaceCell.substrateAndMaterial.x + max(surfaceCell.depthAndMomentum.x, 0.0),
                    lowerMomentum, upperMomentum
                );
                applyAtmosphereVerticalExchangeGpu(
                    dynamicsUniforms, atmosphereUniforms, lowerMassDoubleSingle, upperMassDoubleSingle,
                    lowerEnthalpyPlusKineticDoubleSingle, upperEnthalpyPlusKineticDoubleSingle,
                    lowerMomentum, upperMomentum
                );
            }

            float updatedLowerTemperature = 0.0;
            float updatedUpperTemperature = 0.0;
            finalizeAtmosphereLayerThermodynamicsGpu(lowerMassDoubleSingle, specificHeatCapacity, minimumAtmosphereTemperature, lowerMomentum, lowerEnthalpyPlusKineticDoubleSingle, updatedLowerTemperature);
            finalizeAtmosphereLayerThermodynamicsGpu(upperMassDoubleSingle, specificHeatCapacity, minimumAtmosphereTemperature, upperMomentum, upperEnthalpyPlusKineticDoubleSingle, updatedUpperTemperature);

            if (isFinalStrongStabilityStage) {
                const float finalLowerMass = max(0.0, lowerMassDoubleSingle.x + lowerMassDoubleSingle.y);
                const float finalUpperMass = max(0.0, upperMassDoubleSingle.x + upperMassDoubleSingle.y);
                const float lowerWaveSpeed = (finalLowerMass > 0.0)
                    ? (length(lowerMomentum) / max(finalLowerMass, minimumMassRegularization) +
                       sqrt(max(adiabaticIndexGamma * specificGasConstant * updatedLowerTemperature, 0.0)))
                    : 0.0;
                const float upperWaveSpeed = (finalUpperMass > 0.0)
                    ? (length(upperMomentum) / max(finalUpperMass, minimumMassRegularization) +
                       sqrt(max(adiabaticIndexGamma * specificGasConstant * updatedUpperTemperature, 0.0)))
                    : 0.0;
                localPeakWaveSpeedMetersPerSecond = max(lowerWaveSpeed, upperWaveSpeed);
            }

            PlanetAtmosphereCellState outputState = currentState;
            outputState.layerColumnMassDoubleSingle = float4(lowerMassDoubleSingle, upperMassDoubleSingle);
            outputState.lowerLayerMomentumAndTemperature = float4(lowerMomentum, updatedLowerTemperature);
            outputState.upperLayerMomentumAndTemperature = float4(upperMomentum, updatedUpperTemperature);
            outputState.layerEnthalpyDoubleSingle = float4(lowerEnthalpyPlusKineticDoubleSingle, upperEnthalpyPlusKineticDoubleSingle);
            if (isFinalStrongStabilityStage) { canonicalizePlanetAtmosphereCellStateGpu(outputState); }
            planetAtmosphereCellStatesOutput[cellIndex] = outputState;
        }
    }

    const uint localThreadIndex = groupThreadIdentifier.x;
    sharedMaximumWaveSpeedBits[localThreadIndex] = asuint(max(localPeakWaveSpeedMetersPerSecond, 0.0));
    GroupMemoryBarrierWithGroupSync();
    for (uint stride = 32u; stride > 0u; stride >>= 1u) {
        if (localThreadIndex < stride) {
            sharedMaximumWaveSpeedBits[localThreadIndex] = max(sharedMaximumWaveSpeedBits[localThreadIndex], sharedMaximumWaveSpeedBits[localThreadIndex + stride]);
        }
        GroupMemoryBarrierWithGroupSync();
    }
    if (localThreadIndex == 0u && sharedMaximumWaveSpeedBits[0] > 0u) {
        InterlockedMax(planetAtmospherePeakWaveSpeedBits[0], sharedMaximumWaveSpeedBits[0]);
    }
}
