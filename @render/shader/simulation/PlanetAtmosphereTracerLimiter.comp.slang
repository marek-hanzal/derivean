#include "simulation/DoubleSingleCommon.slang"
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
RWStructuredBuffer<PlanetAtmosphereTracerLimiter> planetAtmosphereTracerLimitersOutput : register(u0, space1);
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
RWStructuredBuffer<PlanetAtmosphereTracerLimiter> planetAtmosphereTracerLimitersOutput;
#endif

// Accumulates one incident edge's 48-bit air flux, 48-bit low-order tracer flux, antidiffusive sums,
// and 48-bit local mixing-ratio bounds for one atmosphere layer (#385).
void accumulateLimiterLayerEdgeGpu(
    float edgeSign, float timeOverArea, float layerAirEdgeFlux, float lowOrderEdgeFlux, float rawAntidiffusiveFlux,
    float selfTracerMass, float2 selfRatioDoubleSingle, float2 neighborAirMassDoubleSingle,
    float2 neighborStoredMass, float2 neighborStoredEnthalpy, float neighborPendingMass, float neighborPendingEnthalpy,
    inout float2 accumulatedAirFluxDoubleSingle, inout float2 accumulatedLowOrderFluxDoubleSingle,
    inout float totalLowOrderOutflow, inout float sumAntidiffusiveInflow, inout float sumAntidiffusiveOutflow,
    inout bool hasBoundSample, inout float2 minimumRatioDoubleSingle, inout float2 maximumRatioDoubleSingle
) {
    addDoubleSingleFastMathSafe(accumulatedAirFluxDoubleSingle.x, accumulatedAirFluxDoubleSingle.y, -edgeSign * layerAirEdgeFlux);
    totalLowOrderOutflow += max(0.0, edgeSign * lowOrderEdgeFlux) * timeOverArea;
    sumAntidiffusiveInflow += max(0.0, -edgeSign * rawAntidiffusiveFlux) * timeOverArea;
    sumAntidiffusiveOutflow += max(0.0, edgeSign * rawAntidiffusiveFlux) * timeOverArea;

    const float neighborAirMass = max(0.0, neighborAirMassDoubleSingle.x + neighborAirMassDoubleSingle.y);
    float2 neighborRatioDoubleSingle = float2(0.0, 0.0);
    float neighborTracerMass = 0.0;
    if (neighborAirMass > 0.0) {
        float2 neighborMass, neighborEnthalpy;
        loadEffectiveSuspendedTracerLayerStateGpu(
            neighborAirMass, neighborStoredMass, neighborStoredEnthalpy, neighborPendingMass, neighborPendingEnthalpy,
            neighborMass, neighborEnthalpy
        );
        neighborTracerMass = max(0.0, neighborMass.x + neighborMass.y);
        neighborRatioDoubleSingle = computeTracerMixingRatioDoubleSingleGpu(neighborMass, neighborAirMassDoubleSingle);
        minimumRatioDoubleSingle = hasBoundSample
            ? minimumDoubleSinglePairGpu(minimumRatioDoubleSingle, neighborRatioDoubleSingle)
            : neighborRatioDoubleSingle;
        maximumRatioDoubleSingle = hasBoundSample
            ? maximumDoubleSinglePairGpu(maximumRatioDoubleSingle, neighborRatioDoubleSingle)
            : neighborRatioDoubleSingle;
        hasBoundSample = true;
    }

    if (layerAirEdgeFlux != 0.0) {
        const bool selfIsDonor = (edgeSign * layerAirEdgeFlux > 0.0);
        const float donorTracerMass = selfIsDonor ? selfTracerMass : neighborTracerMass;
        if (donorTracerMass > kMinimumAdvectableTracerMassKilogramsPerSquareMeter) {
            const float2 donorRatio = selfIsDonor ? selfRatioDoubleSingle : neighborRatioDoubleSingle;
            const float2 lowOrderFluxPair = multiplyDoubleSinglePairGpu(donorRatio, float2(layerAirEdgeFlux, 0.0));
            accumulatedLowOrderFluxDoubleSingle = addDoubleSinglePairGpu(
                accumulatedLowOrderFluxDoubleSingle,
                float2(-edgeSign * lowOrderFluxPair.x, -edgeSign * lowOrderFluxPair.y)
            );
        }
    }
}

// Zalesak (1979) Flux-Corrected Transport cell admissibility pass computing R+, R- in [0, 1] per layer (#385).
[shader("compute")]
[numthreads(64, 1, 1)]
void csMain(uint3 dispatchThreadIdentifier : SV_DispatchThreadID) {
    const uint cellIndex = dispatchThreadIdentifier.x;
    if (cellIndex >= dynamicsUniforms.cellCount) {
        return;
    }

    PlanetAtmosphereTracerLimiter outputLimiter;
    outputLimiter.layerAntidiffusiveAdmissibilityFactors = float4(0.0, 0.0, 0.0, 0.0);

    const float substepDeltaSeconds = dynamicsUniforms.substepDeltaSeconds;
    if (atmosphereUniforms.atmosphereFlagsAndThermodynamics.x <= 0.5 ||
        dynamicsUniforms.numericalStabilityParameters.w <= 0.5 ||
        substepDeltaSeconds <= 0.0 ||
        tracerUniforms.tracerFlagsAndTimescales.x <= 0.5) {
        planetAtmosphereTracerLimitersOutput[cellIndex] = outputLimiter;
        return;
    }

    const PlanetCellTopology topology = planetTopologies[cellIndex];
    const float timeOverArea = substepDeltaSeconds * topology.directionAndInverseArea.w;
    const uint incidentCount = min(uint(topology.areaAndCounts.z + 0.5), 6u);
    const uint edgeIndices[6] = {
        topology.incidentEdgesLow.x, topology.incidentEdgesLow.y, topology.incidentEdgesLow.z,
        topology.incidentEdgesLow.w, topology.incidentEdgesHigh.x, topology.incidentEdgesHigh.y,
    };
    const float edgeSigns[6] = {
        topology.incidentSignsLow.x, topology.incidentSignsLow.y, topology.incidentSignsLow.z,
        topology.incidentSignsLow.w, topology.incidentSignsHigh.x, topology.incidentSignsHigh.y,
    };

    const PlanetAtmosphereCellState selfAtmosphere = planetAtmosphereCellStatesInput[cellIndex];
    const PlanetAtmosphereTracerCellState selfTracer = planetAtmosphereTracerCellStatesInput[cellIndex];
    float2 lowerAirMassDoubleSingle = selfAtmosphere.layerColumnMassDoubleSingle.xy;
    float2 upperAirMassDoubleSingle = selfAtmosphere.layerColumnMassDoubleSingle.zw;
    const float selfLowerAirMass = max(0.0, lowerAirMassDoubleSingle.x + lowerAirMassDoubleSingle.y);
    const float selfUpperAirMass = max(0.0, upperAirMassDoubleSingle.x + upperAirMassDoubleSingle.y);

    float2 selfLowerMassDoubleSingle, selfLowerEnthalpyDoubleSingle;
    float2 selfUpperMassDoubleSingle, selfUpperEnthalpyDoubleSingle;
    loadEffectiveSuspendedTracerLayerStateGpu(
        selfLowerAirMass, selfTracer.lowerSuspendedMassAndEnthalpyDoubleSingle.xy,
        selfTracer.lowerSuspendedMassAndEnthalpyDoubleSingle.zw,
        selfTracer.pendingLayerTracerSources.x, selfTracer.pendingLayerTracerSources.y,
        selfLowerMassDoubleSingle, selfLowerEnthalpyDoubleSingle
    );
    loadEffectiveSuspendedTracerLayerStateGpu(
        selfUpperAirMass, selfTracer.upperSuspendedMassAndEnthalpyDoubleSingle.xy,
        selfTracer.upperSuspendedMassAndEnthalpyDoubleSingle.zw,
        selfTracer.pendingLayerTracerSources.z, selfTracer.pendingLayerTracerSources.w,
        selfUpperMassDoubleSingle, selfUpperEnthalpyDoubleSingle
    );

    const float initialLowerTracerMass = max(0.0, selfLowerMassDoubleSingle.x + selfLowerMassDoubleSingle.y);
    const float initialUpperTracerMass = max(0.0, selfUpperMassDoubleSingle.x + selfUpperMassDoubleSingle.y);
    const float2 selfLowerRatio = computeTracerMixingRatioDoubleSingleGpu(selfLowerMassDoubleSingle, lowerAirMassDoubleSingle);
    const float2 selfUpperRatio = computeTracerMixingRatioDoubleSingleGpu(selfUpperMassDoubleSingle, upperAirMassDoubleSingle);

    bool hasLowerBoundSample = (selfLowerAirMass > 0.0);
    bool hasUpperBoundSample = (selfUpperAirMass > 0.0);
    float2 minimumLowerRatio = selfLowerRatio;
    float2 maximumLowerRatio = selfLowerRatio;
    float2 minimumUpperRatio = selfUpperRatio;
    float2 maximumUpperRatio = selfUpperRatio;

    float2 accumulatedLowerAirFlux = float2(0.0, 0.0);
    float2 accumulatedUpperAirFlux = float2(0.0, 0.0);
    float2 accumulatedLowerLowOrderFlux = float2(0.0, 0.0);
    float2 accumulatedUpperLowOrderFlux = float2(0.0, 0.0);
    float totalLowerLowOrderOutflow = 0.0;
    float totalUpperLowOrderOutflow = 0.0;
    float sumLowerAntidiffusiveInflow = 0.0;
    float sumLowerAntidiffusiveOutflow = 0.0;
    float sumUpperAntidiffusiveInflow = 0.0;
    float sumUpperAntidiffusiveOutflow = 0.0;

    for (uint slotIndex = 0u; slotIndex < incidentCount; ++slotIndex) {
        const uint edgeIndex = edgeIndices[slotIndex];
        const float edgeSign = edgeSigns[slotIndex];
        const PlanetEdgeGeometry edge = planetEdges[edgeIndex];
        const PlanetAtmosphereEdgeFlux airFlux = planetAtmosphereEdgeFluxesInput[edgeIndex];
        const float4 tracerFlux = planetAtmosphereTracerEdgeFluxesInput[edgeIndex].layerLowOrderAndAntidiffusiveMassFluxes;
        const uint neighborCellIndex = (edge.firstCellIndex == cellIndex) ? edge.secondCellIndex : edge.firstCellIndex;
        const PlanetAtmosphereCellState neighborAtmosphere = planetAtmosphereCellStatesInput[neighborCellIndex];
        const PlanetAtmosphereTracerCellState neighborTracer = planetAtmosphereTracerCellStatesInput[neighborCellIndex];

        accumulateLimiterLayerEdgeGpu(
            edgeSign, timeOverArea, airFlux.lowerScalarAndNormalFluxes.x, tracerFlux.x, tracerFlux.y,
            initialLowerTracerMass, selfLowerRatio, neighborAtmosphere.layerColumnMassDoubleSingle.xy,
            neighborTracer.lowerSuspendedMassAndEnthalpyDoubleSingle.xy,
            neighborTracer.lowerSuspendedMassAndEnthalpyDoubleSingle.zw,
            neighborTracer.pendingLayerTracerSources.x, neighborTracer.pendingLayerTracerSources.y,
            accumulatedLowerAirFlux, accumulatedLowerLowOrderFlux, totalLowerLowOrderOutflow,
            sumLowerAntidiffusiveInflow, sumLowerAntidiffusiveOutflow,
            hasLowerBoundSample, minimumLowerRatio, maximumLowerRatio
        );
        accumulateLimiterLayerEdgeGpu(
            edgeSign, timeOverArea, airFlux.upperScalarAndNormalFluxes.x, tracerFlux.z, tracerFlux.w,
            initialUpperTracerMass, selfUpperRatio, neighborAtmosphere.layerColumnMassDoubleSingle.zw,
            neighborTracer.upperSuspendedMassAndEnthalpyDoubleSingle.xy,
            neighborTracer.upperSuspendedMassAndEnthalpyDoubleSingle.zw,
            neighborTracer.pendingLayerTracerSources.z, neighborTracer.pendingLayerTracerSources.w,
            accumulatedUpperAirFlux, accumulatedUpperLowOrderFlux, totalUpperLowOrderOutflow,
            sumUpperAntidiffusiveInflow, sumUpperAntidiffusiveOutflow,
            hasUpperBoundSample, minimumUpperRatio, maximumUpperRatio
        );
    }

    const float2 timeOverAreaDoubleSingle = float2(timeOverArea, 0.0);
    if (accumulatedLowerAirFlux.x != 0.0 || accumulatedLowerAirFlux.y != 0.0) {
        lowerAirMassDoubleSingle = addDoubleSinglePairGpu(
            lowerAirMassDoubleSingle, multiplyDoubleSinglePairGpu(timeOverAreaDoubleSingle, accumulatedLowerAirFlux)
        );
    }
    if (accumulatedUpperAirFlux.x != 0.0 || accumulatedUpperAirFlux.y != 0.0) {
        upperAirMassDoubleSingle = addDoubleSinglePairGpu(
            upperAirMassDoubleSingle, multiplyDoubleSinglePairGpu(timeOverAreaDoubleSingle, accumulatedUpperAirFlux)
        );
    }
    if (accumulatedLowerLowOrderFlux.x != 0.0 || accumulatedLowerLowOrderFlux.y != 0.0) {
        selfLowerMassDoubleSingle = addDoubleSinglePairGpu(
            selfLowerMassDoubleSingle, multiplyDoubleSinglePairGpu(timeOverAreaDoubleSingle, accumulatedLowerLowOrderFlux)
        );
    }
    if (accumulatedUpperLowOrderFlux.x != 0.0 || accumulatedUpperLowOrderFlux.y != 0.0) {
        selfUpperMassDoubleSingle = addDoubleSinglePairGpu(
            selfUpperMassDoubleSingle, multiplyDoubleSinglePairGpu(timeOverAreaDoubleSingle, accumulatedUpperLowOrderFlux)
        );
    }

    float lowerPositiveFactor = 0.0;
    float lowerNegativeFactor = 0.0;
    computeZalesakCellAdmissibilityFactorsGpu(
        initialLowerTracerMass, selfLowerMassDoubleSingle, lowerAirMassDoubleSingle, totalLowerLowOrderOutflow,
        minimumLowerRatio, maximumLowerRatio, sumLowerAntidiffusiveInflow, sumLowerAntidiffusiveOutflow,
        lowerPositiveFactor, lowerNegativeFactor
    );

    float upperPositiveFactor = 0.0;
    float upperNegativeFactor = 0.0;
    computeZalesakCellAdmissibilityFactorsGpu(
        initialUpperTracerMass, selfUpperMassDoubleSingle, upperAirMassDoubleSingle, totalUpperLowOrderOutflow,
        minimumUpperRatio, maximumUpperRatio, sumUpperAntidiffusiveInflow, sumUpperAntidiffusiveOutflow,
        upperPositiveFactor, upperNegativeFactor
    );

    outputLimiter.layerAntidiffusiveAdmissibilityFactors = float4(
        lowerPositiveFactor, lowerNegativeFactor, upperPositiveFactor, upperNegativeFactor
    );
    planetAtmosphereTracerLimitersOutput[cellIndex] = outputLimiter;
}
