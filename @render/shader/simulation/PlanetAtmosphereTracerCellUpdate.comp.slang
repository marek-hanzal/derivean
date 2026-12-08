#include "simulation/DoubleSingleCommon.slang"
#include "simulation/atmosphere/AtmosphereColumnForcesAndVerticalExchange.slang"
#include "simulation/atmosphere/PlanetAtmosphereCellState.slang"
#include "simulation/atmosphere/PlanetAtmosphereDynamicsUniforms.slang"
#include "simulation/atmosphere/PlanetAtmosphereEdgeFlux.slang"
#include "simulation/atmosphere/PlanetAtmosphereTracerCellState.slang"
#include "simulation/atmosphere/PlanetAtmosphereTracerEdgeFlux.slang"
#include "simulation/atmosphere/PlanetAtmosphereTracerLimiter.slang"
#include "simulation/atmosphere/PlanetAtmosphereTracerTransportCommon.slang"
#include "simulation/atmosphere/PlanetAtmosphereTracerUniforms.slang"
#include "simulation/atmosphere/PlanetAtmosphereUniforms.slang"
#include "simulation/planet/PlanetCellTopology.slang"
#include "simulation/planet/PlanetEdgeGeometry.slang"

#ifdef DERIVEAN_DXIL
ConstantBuffer<PlanetAtmosphereDynamicsUniforms> dynamicsUniforms : register(b0, space2);
ConstantBuffer<PlanetAtmosphereUniforms> atmosphereUniforms : register(b1, space2);
ConstantBuffer<PlanetAtmosphereTracerUniforms> tracerUniforms : register(b2, space2);
StructuredBuffer<PlanetCellTopology> planetTopologies : register(t0, space0);
StructuredBuffer<PlanetEdgeGeometry> planetEdges : register(t1, space0);
StructuredBuffer<PlanetAtmosphereCellState> planetAtmosphereCellStatesInput : register(t2, space0);
StructuredBuffer<PlanetAtmosphereEdgeFlux> planetAtmosphereEdgeFluxesInput : register(t3, space0);
StructuredBuffer<PlanetAtmosphereTracerCellState> planetAtmosphereTracerCellStatesInput : register(t4, space0);
StructuredBuffer<PlanetAtmosphereTracerEdgeFlux> planetAtmosphereTracerEdgeFluxesInput : register(t5, space0);
StructuredBuffer<PlanetAtmosphereTracerLimiter> planetAtmosphereTracerLimitersInput : register(t6, space0);
StructuredBuffer<PlanetAtmosphereCellState> planetAtmosphereBaseCellStatesInput : register(t7, space0);
RWStructuredBuffer<PlanetAtmosphereTracerCellState> planetAtmosphereTracerCellStatesOutput : register(u0, space1);
// Bound via u1 strictly read-only on SSP-RK2 Stage 2 (zero writes) to stay within SDL_GPU's 8-RO cap (#385).
RWStructuredBuffer<PlanetAtmosphereTracerCellState> planetAtmosphereTracerBaseCellStatesReadOnly : register(u1, space1);
#else
ConstantBuffer<PlanetAtmosphereDynamicsUniforms> dynamicsUniforms;
ConstantBuffer<PlanetAtmosphereUniforms> atmosphereUniforms;
ConstantBuffer<PlanetAtmosphereTracerUniforms> tracerUniforms;
StructuredBuffer<PlanetCellTopology> planetTopologies;
StructuredBuffer<PlanetEdgeGeometry> planetEdges;
StructuredBuffer<PlanetAtmosphereCellState> planetAtmosphereCellStatesInput;
StructuredBuffer<PlanetAtmosphereEdgeFlux> planetAtmosphereEdgeFluxesInput;
StructuredBuffer<PlanetAtmosphereTracerCellState> planetAtmosphereTracerCellStatesInput;
StructuredBuffer<PlanetAtmosphereTracerEdgeFlux> planetAtmosphereTracerEdgeFluxesInput;
StructuredBuffer<PlanetAtmosphereTracerLimiter> planetAtmosphereTracerLimitersInput;
StructuredBuffer<PlanetAtmosphereCellState> planetAtmosphereBaseCellStatesInput;
RWStructuredBuffer<PlanetAtmosphereTracerCellState> planetAtmosphereTracerCellStatesOutput;
RWStructuredBuffer<PlanetAtmosphereTracerCellState> planetAtmosphereTracerBaseCellStatesReadOnly;
#endif

void addScaledDoubleSingleFluxGpu(inout float2 valueDoubleSingle, float2 scaleDoubleSingle, float2 fluxDoubleSingle) {
    if (fluxDoubleSingle.x != 0.0 || fluxDoubleSingle.y != 0.0) {
        valueDoubleSingle = addDoubleSinglePairGpu(valueDoubleSingle, multiplyDoubleSinglePairGpu(scaleDoubleSingle, fluxDoubleSingle));
    }
}

float2 averageDoubleSinglePairGpu(float2 firstValue, float2 secondValue) {
    return scaleDoubleSingleByPowerOfTwoGpu(addDoubleSinglePairGpu(firstValue, secondValue), -1);
}

// Accumulates one layer's 48-bit Zalesak-limited edge mass & donor-specific-enthalpy flux onto a cell.
void accumulateLimitedTracerLayerEdgeFluxGpu(
    float edgeSign, float layerAirEdgeFlux, float rawAntidiffusiveFlux,
    float firstPositiveFactor, float firstNegativeFactor, float secondPositiveFactor, float secondNegativeFactor,
    float2 donorAirMassDoubleSingle, float2 donorStoredMass, float2 donorStoredEnthalpy,
    float donorPendingMass, float donorPendingEnthalpy,
    inout float2 accumulatedMassFluxDoubleSingle, inout float2 accumulatedEnthalpyFluxDoubleSingle
) {
    const float donorAirMass = max(0.0, donorAirMassDoubleSingle.x + donorAirMassDoubleSingle.y);
    float2 donorMass, donorEnthalpy;
    loadEffectiveSuspendedTracerLayerStateGpu(
        donorAirMass, donorStoredMass, donorStoredEnthalpy, donorPendingMass, donorPendingEnthalpy,
        donorMass, donorEnthalpy
    );
    if ((donorMass.x + donorMass.y) <= kMinimumAdvectableTracerMassKilogramsPerSquareMeter) {
        return;
    }
    const float edgeFactor = resolveSymmetricZalesakEdgeFactorGpu(
        rawAntidiffusiveFlux, firstPositiveFactor, firstNegativeFactor, secondPositiveFactor, secondNegativeFactor
    );
    const float2 donorRatio = computeTracerMixingRatioDoubleSingleGpu(donorMass, donorAirMassDoubleSingle);
    const float2 limitedMassFlux = addDoubleSinglePairGpu(
        multiplyDoubleSinglePairGpu(donorRatio, float2(layerAirEdgeFlux, 0.0)), float2(edgeFactor * rawAntidiffusiveFlux, 0.0)
    );
    const float2 donorSpecificEnthalpy = divideDoubleSinglePairGpu(donorEnthalpy, donorMass);
    const float2 limitedEnthalpyFlux = multiplyDoubleSinglePairGpu(limitedMassFlux, donorSpecificEnthalpy);
    accumulatedMassFluxDoubleSingle = addDoubleSinglePairGpu(
        accumulatedMassFluxDoubleSingle, float2(-edgeSign * limitedMassFlux.x, -edgeSign * limitedMassFlux.y)
    );
    accumulatedEnthalpyFluxDoubleSingle = addDoubleSinglePairGpu(
        accumulatedEnthalpyFluxDoubleSingle, float2(-edgeSign * limitedEnthalpyFlux.x, -edgeSign * limitedEnthalpyFlux.y)
    );
}

// Two-layer SCVT conservative tracer cell update paired with 2-stage SSP-RK2 atmosphere dynamics (#385):
// Stage 1 (mode==1) advances base -> stage; Stage 2 (mode==2) blends 0.5*(base_eff + stage2), applies
// optional vertical overturning & conservative sedimentation/removal, and canonicalizes for lossless reload.
[shader("compute")]
[numthreads(64, 1, 1)]
void csMain(uint3 dispatchThreadIdentifier : SV_DispatchThreadID) {
    const uint cellIndex = dispatchThreadIdentifier.x;
    if (cellIndex >= dynamicsUniforms.cellCount) {
        return;
    }

    PlanetAtmosphereTracerCellState tracerState = planetAtmosphereTracerCellStatesInput[cellIndex];
    const float substepDeltaSeconds = dynamicsUniforms.substepDeltaSeconds;
    if (atmosphereUniforms.atmosphereFlagsAndThermodynamics.x <= 0.5 ||
        substepDeltaSeconds <= 0.0 ||
        tracerUniforms.tracerFlagsAndTimescales.x <= 0.5) {
        planetAtmosphereTracerCellStatesOutput[cellIndex] = tracerState;
        return;
    }

    const float dynamicsStageMode = dynamicsUniforms.numericalStabilityParameters.w;
    const bool horizontalAdvectionActive = (dynamicsStageMode > 0.5);
    const bool isStrongStabilityStageOne = (dynamicsStageMode > 0.5 && dynamicsStageMode <= 1.5);
    const bool isStrongStabilityStageTwo = (dynamicsStageMode > 1.5);

    const PlanetAtmosphereCellState selfAtmosphere = planetAtmosphereCellStatesInput[cellIndex];
    float2 lowerAirMassDoubleSingle = selfAtmosphere.layerColumnMassDoubleSingle.xy;
    float2 upperAirMassDoubleSingle = selfAtmosphere.layerColumnMassDoubleSingle.zw;
    if (!isStrongStabilityStageTwo) {
        consumePendingTracerSourcesGpu(
            max(0.0, lowerAirMassDoubleSingle.x + lowerAirMassDoubleSingle.y),
            max(0.0, upperAirMassDoubleSingle.x + upperAirMassDoubleSingle.y), tracerState
        );
    }

    float2 lowerSuspendedMass = tracerState.lowerSuspendedMassAndEnthalpyDoubleSingle.xy;
    float2 lowerSuspendedEnthalpy = tracerState.lowerSuspendedMassAndEnthalpyDoubleSingle.zw;
    float2 upperSuspendedMass = tracerState.upperSuspendedMassAndEnthalpyDoubleSingle.xy;
    float2 upperSuspendedEnthalpy = tracerState.upperSuspendedMassAndEnthalpyDoubleSingle.zw;
    float2 lowerDepositedMass = tracerState.lowerDepositedMassAndEnthalpyDoubleSingle.xy;
    float2 lowerDepositedEnthalpy = tracerState.lowerDepositedMassAndEnthalpyDoubleSingle.zw;
    float2 upperRemovedMass = tracerState.upperRemovedMassAndEnthalpyDoubleSingle.xy;
    float2 upperRemovedEnthalpy = tracerState.upperRemovedMassAndEnthalpyDoubleSingle.zw;

    if (horizontalAdvectionActive) {
        const PlanetCellTopology topology = planetTopologies[cellIndex];
        const float timeOverArea = substepDeltaSeconds * topology.directionAndInverseArea.w;
        const uint incidentCount = min(uint(topology.areaAndCounts.z + 0.5), 6u);
        const uint edgeIndices[6] = {
            topology.incidentEdgesLow.x, topology.incidentEdgesLow.y, topology.incidentEdgesLow.z,
            topology.incidentEdgesLow.w, topology.incidentEdgesHigh.x, topology.incidentEdgesHigh.y };
        const float edgeSigns[6] = {
            topology.incidentSignsLow.x, topology.incidentSignsLow.y, topology.incidentSignsLow.z,
            topology.incidentSignsLow.w, topology.incidentSignsHigh.x, topology.incidentSignsHigh.y };

        float2 accumulatedLowerAirFluxDoubleSingle = float2(0.0, 0.0);
        float2 accumulatedUpperAirFluxDoubleSingle = float2(0.0, 0.0);
        float2 accumulatedLowerMassFluxDoubleSingle = float2(0.0, 0.0);
        float2 accumulatedLowerEnthalpyFluxDoubleSingle = float2(0.0, 0.0);
        float2 accumulatedUpperMassFluxDoubleSingle = float2(0.0, 0.0);
        float2 accumulatedUpperEnthalpyFluxDoubleSingle = float2(0.0, 0.0);

        for (uint slotIndex = 0u; slotIndex < incidentCount; ++slotIndex) {
            const uint edgeIndex = edgeIndices[slotIndex];
            const float edgeSign = edgeSigns[slotIndex];
            const PlanetEdgeGeometry edge = planetEdges[edgeIndex];
            const PlanetAtmosphereEdgeFlux airFlux = planetAtmosphereEdgeFluxesInput[edgeIndex];
            const float lowerAirEdgeFlux = airFlux.lowerScalarAndNormalFluxes.x;
            const float upperAirEdgeFlux = airFlux.upperScalarAndNormalFluxes.x;
            const float4 rawTracerFlux = planetAtmosphereTracerEdgeFluxesInput[edgeIndex].layerLowOrderAndAntidiffusiveMassFluxes;
            const float4 firstLimiter = planetAtmosphereTracerLimitersInput[edge.firstCellIndex].layerAntidiffusiveAdmissibilityFactors;
            const float4 secondLimiter = planetAtmosphereTracerLimitersInput[edge.secondCellIndex].layerAntidiffusiveAdmissibilityFactors;

            addDoubleSingleFastMathSafe(accumulatedLowerAirFluxDoubleSingle.x, accumulatedLowerAirFluxDoubleSingle.y, -edgeSign * lowerAirEdgeFlux);
            addDoubleSingleFastMathSafe(accumulatedUpperAirFluxDoubleSingle.x, accumulatedUpperAirFluxDoubleSingle.y, -edgeSign * upperAirEdgeFlux);

            if (lowerAirEdgeFlux != 0.0) {
                const uint donorCellIndex = (lowerAirEdgeFlux > 0.0) ? edge.firstCellIndex : edge.secondCellIndex;
                const PlanetAtmosphereCellState donorAtmosphere = planetAtmosphereCellStatesInput[donorCellIndex];
                const PlanetAtmosphereTracerCellState donorTracer = planetAtmosphereTracerCellStatesInput[donorCellIndex];
                accumulateLimitedTracerLayerEdgeFluxGpu(
                    edgeSign, lowerAirEdgeFlux, rawTracerFlux.y, firstLimiter.x, firstLimiter.y, secondLimiter.x, secondLimiter.y,
                    donorAtmosphere.layerColumnMassDoubleSingle.xy, donorTracer.lowerSuspendedMassAndEnthalpyDoubleSingle.xy,
                    donorTracer.lowerSuspendedMassAndEnthalpyDoubleSingle.zw, donorTracer.pendingLayerTracerSources.x,
                    donorTracer.pendingLayerTracerSources.y, accumulatedLowerMassFluxDoubleSingle, accumulatedLowerEnthalpyFluxDoubleSingle
                );
            }
            if (upperAirEdgeFlux != 0.0) {
                const uint donorCellIndex = (upperAirEdgeFlux > 0.0) ? edge.firstCellIndex : edge.secondCellIndex;
                const PlanetAtmosphereCellState donorAtmosphere = planetAtmosphereCellStatesInput[donorCellIndex];
                const PlanetAtmosphereTracerCellState donorTracer = planetAtmosphereTracerCellStatesInput[donorCellIndex];
                accumulateLimitedTracerLayerEdgeFluxGpu(
                    edgeSign, upperAirEdgeFlux, rawTracerFlux.w, firstLimiter.z, firstLimiter.w, secondLimiter.z, secondLimiter.w,
                    donorAtmosphere.layerColumnMassDoubleSingle.zw, donorTracer.upperSuspendedMassAndEnthalpyDoubleSingle.xy,
                    donorTracer.upperSuspendedMassAndEnthalpyDoubleSingle.zw, donorTracer.pendingLayerTracerSources.z,
                    donorTracer.pendingLayerTracerSources.w, accumulatedUpperMassFluxDoubleSingle, accumulatedUpperEnthalpyFluxDoubleSingle
                );
            }
        }

        const float2 timeOverAreaDoubleSingle = float2(timeOverArea, 0.0);
        addScaledDoubleSingleFluxGpu(lowerSuspendedMass, timeOverAreaDoubleSingle, accumulatedLowerMassFluxDoubleSingle);
        addScaledDoubleSingleFluxGpu(lowerSuspendedEnthalpy, timeOverAreaDoubleSingle, accumulatedLowerEnthalpyFluxDoubleSingle);
        addScaledDoubleSingleFluxGpu(upperSuspendedMass, timeOverAreaDoubleSingle, accumulatedUpperMassFluxDoubleSingle);
        addScaledDoubleSingleFluxGpu(upperSuspendedEnthalpy, timeOverAreaDoubleSingle, accumulatedUpperEnthalpyFluxDoubleSingle);

        if (isStrongStabilityStageTwo) {
            const PlanetAtmosphereCellState baseAtmosphere = planetAtmosphereBaseCellStatesInput[cellIndex];
            PlanetAtmosphereTracerCellState baseTracer = planetAtmosphereTracerBaseCellStatesReadOnly[cellIndex];
            consumePendingTracerSourcesGpu(
                max(0.0, baseAtmosphere.layerColumnMassDoubleSingle.x + baseAtmosphere.layerColumnMassDoubleSingle.y),
                max(0.0, baseAtmosphere.layerColumnMassDoubleSingle.z + baseAtmosphere.layerColumnMassDoubleSingle.w), baseTracer
            );
            lowerSuspendedMass = averageDoubleSinglePairGpu(baseTracer.lowerSuspendedMassAndEnthalpyDoubleSingle.xy, lowerSuspendedMass);
            lowerSuspendedEnthalpy = averageDoubleSinglePairGpu(baseTracer.lowerSuspendedMassAndEnthalpyDoubleSingle.zw, lowerSuspendedEnthalpy);
            upperSuspendedMass = averageDoubleSinglePairGpu(baseTracer.upperSuspendedMassAndEnthalpyDoubleSingle.xy, upperSuspendedMass);
            upperSuspendedEnthalpy = averageDoubleSinglePairGpu(baseTracer.upperSuspendedMassAndEnthalpyDoubleSingle.zw, upperSuspendedEnthalpy);

            if (tracerUniforms.tracerFlagsAndTimescales.w > 0.5) {
                addScaledDoubleSingleFluxGpu(lowerAirMassDoubleSingle, timeOverAreaDoubleSingle, accumulatedLowerAirFluxDoubleSingle);
                addScaledDoubleSingleFluxGpu(upperAirMassDoubleSingle, timeOverAreaDoubleSingle, accumulatedUpperAirFluxDoubleSingle);
                lowerAirMassDoubleSingle = averageDoubleSinglePairGpu(baseAtmosphere.layerColumnMassDoubleSingle.xy, lowerAirMassDoubleSingle);
                upperAirMassDoubleSingle = averageDoubleSinglePairGpu(baseAtmosphere.layerColumnMassDoubleSingle.zw, upperAirMassDoubleSingle);
                const float deltaAirLowerToUpper = computeAtmosphereVerticalOverturningMassTransferGpu(
                    dynamicsUniforms, lowerAirMassDoubleSingle, upperAirMassDoubleSingle
                );
                if (deltaAirLowerToUpper != 0.0) {
                    const bool updraftLowerToUpper = (deltaAirLowerToUpper > 0.0);
                    const float2 donorAirMass = updraftLowerToUpper ? lowerAirMassDoubleSingle : upperAirMassDoubleSingle;
                    if ((donorAirMass.x + donorAirMass.y) > 0.0) {
                        const float2 donorFraction = divideDoubleSinglePairGpu(float2(abs(deltaAirLowerToUpper), 0.0), donorAirMass);
                        const float2 movedMass = multiplyDoubleSinglePairGpu(donorFraction, updraftLowerToUpper ? lowerSuspendedMass : upperSuspendedMass);
                        const float2 movedEnthalpy = multiplyDoubleSinglePairGpu(donorFraction, updraftLowerToUpper ? lowerSuspendedEnthalpy : upperSuspendedEnthalpy);
                        const float2 signedMovedMass = updraftLowerToUpper ? movedMass : float2(-movedMass.x, -movedMass.y);
                        const float2 signedMovedEnthalpy = updraftLowerToUpper ? movedEnthalpy : float2(-movedEnthalpy.x, -movedEnthalpy.y);
                        lowerSuspendedMass = subtractDoubleSinglePairGpu(lowerSuspendedMass, signedMovedMass);
                        upperSuspendedMass = addDoubleSinglePairGpu(upperSuspendedMass, signedMovedMass);
                        lowerSuspendedEnthalpy = subtractDoubleSinglePairGpu(lowerSuspendedEnthalpy, signedMovedEnthalpy);
                        upperSuspendedEnthalpy = addDoubleSinglePairGpu(upperSuspendedEnthalpy, signedMovedEnthalpy);
                    }
                }
            }
        }
    }

    if (!isStrongStabilityStageOne) {
        applyConservativeTracerRemovalGpu(substepDeltaSeconds, tracerUniforms.tracerFlagsAndTimescales.y, lowerSuspendedMass, lowerSuspendedEnthalpy, lowerDepositedMass, lowerDepositedEnthalpy);
        applyConservativeTracerRemovalGpu(substepDeltaSeconds, tracerUniforms.tracerFlagsAndTimescales.z, upperSuspendedMass, upperSuspendedEnthalpy, upperRemovedMass, upperRemovedEnthalpy);
    }

    tracerState.lowerSuspendedMassAndEnthalpyDoubleSingle = float4(lowerSuspendedMass, lowerSuspendedEnthalpy);
    tracerState.upperSuspendedMassAndEnthalpyDoubleSingle = float4(upperSuspendedMass, upperSuspendedEnthalpy);
    tracerState.lowerDepositedMassAndEnthalpyDoubleSingle = float4(lowerDepositedMass, lowerDepositedEnthalpy);
    tracerState.upperRemovedMassAndEnthalpyDoubleSingle = float4(upperRemovedMass, upperRemovedEnthalpy);
    if (!isStrongStabilityStageOne) { canonicalizePlanetAtmosphereTracerCellStateGpu(tracerState); }
    planetAtmosphereTracerCellStatesOutput[cellIndex] = tracerState;
}
