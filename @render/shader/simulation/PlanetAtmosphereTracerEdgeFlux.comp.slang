#include "simulation/atmosphere/PlanetAtmosphereCellState.slang"
#include "simulation/atmosphere/PlanetAtmosphereDynamicsUniforms.slang"
#include "simulation/atmosphere/PlanetAtmosphereEdgeFlux.slang"
#include "simulation/atmosphere/PlanetAtmosphereTracerCellState.slang"
#include "simulation/atmosphere/PlanetAtmosphereTracerEdgeFlux.slang"
#include "simulation/atmosphere/PlanetAtmosphereTracerTransportCommon.slang"
#include "simulation/atmosphere/PlanetAtmosphereTracerUniforms.slang"
#include "simulation/atmosphere/PlanetAtmosphereUniforms.slang"
#include "simulation/planet/PlanetEdgeGeometry.slang"

#ifdef DERIVEAN_DXIL
ConstantBuffer<PlanetAtmosphereDynamicsUniforms> dynamicsUniforms : register(b0, space2);
ConstantBuffer<PlanetAtmosphereUniforms> atmosphereUniforms : register(b1, space2);
ConstantBuffer<PlanetAtmosphereTracerUniforms> tracerUniforms : register(b2, space2);
StructuredBuffer<PlanetEdgeGeometry> planetEdges : register(t0, space0);
StructuredBuffer<PlanetAtmosphereCellState> planetAtmosphereCellStatesInput : register(t1, space0);
StructuredBuffer<PlanetAtmosphereEdgeFlux> planetAtmosphereEdgeFluxesInput : register(t2, space0);
StructuredBuffer<PlanetAtmosphereTracerCellState> planetAtmosphereTracerCellStatesInput : register(t3, space0);
RWStructuredBuffer<PlanetAtmosphereTracerEdgeFlux> planetAtmosphereTracerEdgeFluxesOutput : register(u0, space1);
#else
ConstantBuffer<PlanetAtmosphereDynamicsUniforms> dynamicsUniforms;
ConstantBuffer<PlanetAtmosphereUniforms> atmosphereUniforms;
ConstantBuffer<PlanetAtmosphereTracerUniforms> tracerUniforms;
StructuredBuffer<PlanetEdgeGeometry> planetEdges;
StructuredBuffer<PlanetAtmosphereCellState> planetAtmosphereCellStatesInput;
StructuredBuffer<PlanetAtmosphereEdgeFlux> planetAtmosphereEdgeFluxesInput;
StructuredBuffer<PlanetAtmosphereTracerCellState> planetAtmosphereTracerCellStatesInput;
RWStructuredBuffer<PlanetAtmosphereTracerEdgeFlux> planetAtmosphereTracerEdgeFluxesOutput;
#endif

// Two-layer SCVT conservative tracer edge fluxes sharing exact air mass fluxes from PlanetAtmosphereEdgeFlux
// with 48-bit mixing ratios and pure-upwind gas-vacuum front guard (#385; Zalesak 1979; LeVeque 2002).
[shader("compute")]
[numthreads(64, 1, 1)]
void csMain(uint3 dispatchThreadIdentifier : SV_DispatchThreadID) {
    const uint edgeIndex = dispatchThreadIdentifier.x;
    if (edgeIndex >= dynamicsUniforms.edgeCount) {
        return;
    }

    PlanetAtmosphereTracerEdgeFlux outputFlux;
    outputFlux.layerLowOrderAndAntidiffusiveMassFluxes = float4(0.0, 0.0, 0.0, 0.0);

    if (atmosphereUniforms.atmosphereFlagsAndThermodynamics.x <= 0.5 ||
        dynamicsUniforms.numericalStabilityParameters.w <= 0.5 ||
        dynamicsUniforms.substepDeltaSeconds <= 0.0 ||
        tracerUniforms.tracerFlagsAndTimescales.x <= 0.5) {
        planetAtmosphereTracerEdgeFluxesOutput[edgeIndex] = outputFlux;
        return;
    }

    const PlanetEdgeGeometry edge = planetEdges[edgeIndex];
    const PlanetAtmosphereEdgeFlux airEdgeFlux = planetAtmosphereEdgeFluxesInput[edgeIndex];
    const float lowerAirMassFlux = airEdgeFlux.lowerScalarAndNormalFluxes.x;
    const float upperAirMassFlux = airEdgeFlux.upperScalarAndNormalFluxes.x;
    if (lowerAirMassFlux == 0.0 && upperAirMassFlux == 0.0) {
        planetAtmosphereTracerEdgeFluxesOutput[edgeIndex] = outputFlux;
        return;
    }

    const PlanetAtmosphereCellState firstAtmosphere = planetAtmosphereCellStatesInput[edge.firstCellIndex];
    const PlanetAtmosphereCellState secondAtmosphere = planetAtmosphereCellStatesInput[edge.secondCellIndex];
    const PlanetAtmosphereTracerCellState firstTracer = planetAtmosphereTracerCellStatesInput[edge.firstCellIndex];
    const PlanetAtmosphereTracerCellState secondTracer = planetAtmosphereTracerCellStatesInput[edge.secondCellIndex];

    const float firstLowerAirMass = max(0.0, firstAtmosphere.layerColumnMassDoubleSingle.x + firstAtmosphere.layerColumnMassDoubleSingle.y);
    const float secondLowerAirMass = max(0.0, secondAtmosphere.layerColumnMassDoubleSingle.x + secondAtmosphere.layerColumnMassDoubleSingle.y);
    const float firstUpperAirMass = max(0.0, firstAtmosphere.layerColumnMassDoubleSingle.z + firstAtmosphere.layerColumnMassDoubleSingle.w);
    const float secondUpperAirMass = max(0.0, secondAtmosphere.layerColumnMassDoubleSingle.z + secondAtmosphere.layerColumnMassDoubleSingle.w);

    float2 firstLowerMassDoubleSingle, firstLowerEnthalpyDoubleSingle;
    float2 secondLowerMassDoubleSingle, secondLowerEnthalpyDoubleSingle;
    loadEffectiveSuspendedTracerLayerStateGpu(
        firstLowerAirMass, firstTracer.lowerSuspendedMassAndEnthalpyDoubleSingle.xy,
        firstTracer.lowerSuspendedMassAndEnthalpyDoubleSingle.zw,
        firstTracer.pendingLayerTracerSources.x, firstTracer.pendingLayerTracerSources.y,
        firstLowerMassDoubleSingle, firstLowerEnthalpyDoubleSingle
    );
    loadEffectiveSuspendedTracerLayerStateGpu(
        secondLowerAirMass, secondTracer.lowerSuspendedMassAndEnthalpyDoubleSingle.xy,
        secondTracer.lowerSuspendedMassAndEnthalpyDoubleSingle.zw,
        secondTracer.pendingLayerTracerSources.x, secondTracer.pendingLayerTracerSources.y,
        secondLowerMassDoubleSingle, secondLowerEnthalpyDoubleSingle
    );

    float2 firstUpperMassDoubleSingle, firstUpperEnthalpyDoubleSingle;
    float2 secondUpperMassDoubleSingle, secondUpperEnthalpyDoubleSingle;
    loadEffectiveSuspendedTracerLayerStateGpu(
        firstUpperAirMass, firstTracer.upperSuspendedMassAndEnthalpyDoubleSingle.xy,
        firstTracer.upperSuspendedMassAndEnthalpyDoubleSingle.zw,
        firstTracer.pendingLayerTracerSources.z, firstTracer.pendingLayerTracerSources.w,
        firstUpperMassDoubleSingle, firstUpperEnthalpyDoubleSingle
    );
    loadEffectiveSuspendedTracerLayerStateGpu(
        secondUpperAirMass, secondTracer.upperSuspendedMassAndEnthalpyDoubleSingle.xy,
        secondTracer.upperSuspendedMassAndEnthalpyDoubleSingle.zw,
        secondTracer.pendingLayerTracerSources.z, secondTracer.pendingLayerTracerSources.w,
        secondUpperMassDoubleSingle, secondUpperEnthalpyDoubleSingle
    );

    const float2 firstLowerRatio = computeTracerMixingRatioDoubleSingleGpu(
        firstLowerMassDoubleSingle, firstAtmosphere.layerColumnMassDoubleSingle.xy
    );
    const float2 secondLowerRatio = computeTracerMixingRatioDoubleSingleGpu(
        secondLowerMassDoubleSingle, secondAtmosphere.layerColumnMassDoubleSingle.xy
    );
    const float2 firstUpperRatio = computeTracerMixingRatioDoubleSingleGpu(
        firstUpperMassDoubleSingle, firstAtmosphere.layerColumnMassDoubleSingle.zw
    );
    const float2 secondUpperRatio = computeTracerMixingRatioDoubleSingleGpu(
        secondUpperMassDoubleSingle, secondAtmosphere.layerColumnMassDoubleSingle.zw
    );

    const float firstLowerTracerMass = max(0.0, firstLowerMassDoubleSingle.x + firstLowerMassDoubleSingle.y);
    const float secondLowerTracerMass = max(0.0, secondLowerMassDoubleSingle.x + secondLowerMassDoubleSingle.y);
    const float firstUpperTracerMass = max(0.0, firstUpperMassDoubleSingle.x + firstUpperMassDoubleSingle.y);
    const float secondUpperTracerMass = max(0.0, secondUpperMassDoubleSingle.x + secondUpperMassDoubleSingle.y);

    float lowerLowOrderFlux = 0.0;
    float lowerAntidiffusiveFlux = 0.0;
    computeTracerLayerEdgeFluxPairGpu(
        lowerAirMassFlux, firstLowerAirMass, secondLowerAirMass,
        firstLowerTracerMass, secondLowerTracerMass,
        firstLowerRatio, secondLowerRatio,
        lowerLowOrderFlux, lowerAntidiffusiveFlux
    );

    float upperLowOrderFlux = 0.0;
    float upperAntidiffusiveFlux = 0.0;
    computeTracerLayerEdgeFluxPairGpu(
        upperAirMassFlux, firstUpperAirMass, secondUpperAirMass,
        firstUpperTracerMass, secondUpperTracerMass,
        firstUpperRatio, secondUpperRatio,
        upperLowOrderFlux, upperAntidiffusiveFlux
    );

    outputFlux.layerLowOrderAndAntidiffusiveMassFluxes = float4(
        lowerLowOrderFlux, lowerAntidiffusiveFlux, upperLowOrderFlux, upperAntidiffusiveFlux
    );
    planetAtmosphereTracerEdgeFluxesOutput[edgeIndex] = outputFlux;
}
