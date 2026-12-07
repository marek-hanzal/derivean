// GPU Stage 0/1 initialization for exact-conservation Q23.40 fixed-point Chebyshev mantle diffusion.
// Evolves area-scaled heat increments q_k = (A_i / A_ref) * Delta_k in 64-bit integer fixed-point so
// edge fluxes cancel to literal integer zero across every stage (Droniou 2014; Tal-Ezer & Kosloff 1984;
// Bergamaschi & Vianello 2000; Dekker 1971).
#include "simulation/PlanetMantleDiffusionCommon.slang"

struct PlanetCellState {
    float4 depthAndMomentum;
    float4 thermalAndRates;
    float4 substrateAndMaterial;
    float4 radiativeBudget;
    float4 doubleSingleLow;
    float4 interiorThermalState;
    float4 interiorEnergyLedger;
};

struct PlanetMantleLayerState {
    float4 lowerAndBroadState;
    float4 crustAndLithosphereState;
    float4 densityViscosityAndTopography;
    float4 massConservationState;
    float4 meltDepletionAndReplenishmentState;
    float4 replenishedMeltDepletionState;
};

struct PlanetMantleDiffusionInitializeUniforms {
    uint cellCount;
    uint activeChannelMask;
    uint isFinalStage;
    float broadRelaxationFactor;
    float upperFirstStageCoefficient;
    float lowerFirstStageCoefficient;
    float broadFirstStageCoefficient;
    float broadFromUpperFirstStageCoefficient;
};

#ifdef DERIVEAN_DXIL
ConstantBuffer<PlanetMantleDiffusionInitializeUniforms> uniforms : register(b0, space2);
StructuredBuffer<PlanetMantleDiffusionStencil> diffusionStencils : register(t0, space0);
StructuredBuffer<PlanetCellState> planetCellStatesInput : register(t1, space0);
StructuredBuffer<PlanetMantleLayerState> planetMantleLayerStatesInput : register(t2, space0);
RWStructuredBuffer<PlanetMantleDiffusionState> firstTermOutput : register(u0, space1);
RWStructuredBuffer<PlanetMantleDiffusionState> stageOneTermOutput : register(u1, space1);
RWStructuredBuffer<PlanetMantleDiffusionState> accumulationOutput : register(u2, space1);
#else
ConstantBuffer<PlanetMantleDiffusionInitializeUniforms> uniforms;
StructuredBuffer<PlanetMantleDiffusionStencil> diffusionStencils;
StructuredBuffer<PlanetCellState> planetCellStatesInput;
StructuredBuffer<PlanetMantleLayerState> planetMantleLayerStatesInput;
RWStructuredBuffer<PlanetMantleDiffusionState> firstTermOutput;
RWStructuredBuffer<PlanetMantleDiffusionState> stageOneTermOutput;
RWStructuredBuffer<PlanetMantleDiffusionState> accumulationOutput;
#endif

[shader("compute")]
[numthreads(64, 1, 1)]
void csMain(uint3 dispatchThreadIdentifier : SV_DispatchThreadID) {
    const uint cellIndex = dispatchThreadIdentifier.x;
    if (cellIndex >= uniforms.cellCount) {
        return;
    }

    const PlanetMantleDiffusionStencil stencil = diffusionStencils[cellIndex];
    const uint incidentEdgeCount = min(stencil.neighborCellIndicesHighAndMetadata.z, 6u);
    const uint firstCellSignMask = stencil.neighborCellIndicesHighAndMetadata.w;
    const uint neighborIndices[6] = {
        stencil.neighborCellIndicesLow.x,
        stencil.neighborCellIndicesLow.y,
        stencil.neighborCellIndicesLow.z,
        stencil.neighborCellIndicesLow.w,
        stencil.neighborCellIndicesHighAndMetadata.x,
        stencil.neighborCellIndicesHighAndMetadata.y,
    };
    const float normalizedEdgeWeights[6] = {
        stencil.normalizedEdgeWeightsLow.x,
        stencil.normalizedEdgeWeightsLow.y,
        stencil.normalizedEdgeWeightsLow.z,
        stencil.normalizedEdgeWeightsLow.w,
        stencil.normalizedEdgeWeightsHighAndRelativeInverseArea.x,
        stencil.normalizedEdgeWeightsHighAndRelativeInverseArea.y,
    };
    const float relativeInverseAreaHigh = stencil.normalizedEdgeWeightsHighAndRelativeInverseArea.z;
    const float relativeInverseAreaLow = stencil.normalizedEdgeWeightsHighAndRelativeInverseArea.w;

    const bool upperActive = ((uniforms.activeChannelMask & 1u) != 0u);
    const bool lowerActive = ((uniforms.activeChannelMask & 2u) != 0u);
    const bool broadActive = ((uniforms.activeChannelMask & 4u) != 0u);

    const float2 selfUpperState = planetCellStatesInput[cellIndex].interiorThermalState.xy;
    const float4 selfLowerAndBroad = planetMantleLayerStatesInput[cellIndex].lowerAndBroadState;
    const float2 selfLowerState = selfLowerAndBroad.xy;
    const float2 selfBroadState = selfLowerAndBroad.zw;

    int2 firstTermUpper = int2(0, 0);
    int2 firstTermLower = int2(0, 0);
    int2 firstTermBroad = int2(0, 0);

    for (uint slotIndex = 0u; slotIndex < incidentEdgeCount; ++slotIndex) {
        const uint neighborCellIndex = neighborIndices[slotIndex];
        const float edgeWeight = normalizedEdgeWeights[slotIndex];
        const bool isCurrentCellFirst = ((firstCellSignMask & (1u << slotIndex)) != 0u);

        if (upperActive) {
            const float2 neighborUpperState = planetCellStatesInput[neighborCellIndex].interiorThermalState.xy;
            const float2 firstUpper = isCurrentCellFirst ? selfUpperState : neighborUpperState;
            const float2 secondUpper = isCurrentCellFirst ? neighborUpperState : selfUpperState;
            firstTermUpper = addFixed64Gpu(
                firstTermUpper, convertFloatFluxToFixed64Gpu(edgeWeight * (firstUpper.x - secondUpper.x), isCurrentCellFirst)
            );
            const float lowDifference = firstUpper.y - secondUpper.y;
            if (lowDifference != 0.0) {
                firstTermUpper = addFixed64Gpu(
                    firstTermUpper, convertFloatFluxToFixed64Gpu(edgeWeight * lowDifference, isCurrentCellFirst)
                );
            }
        }
        if (lowerActive || broadActive) {
            const float4 neighborLowerAndBroad = planetMantleLayerStatesInput[neighborCellIndex].lowerAndBroadState;
            if (lowerActive) {
                const float2 firstLower = isCurrentCellFirst ? selfLowerState : neighborLowerAndBroad.xy;
                const float2 secondLower = isCurrentCellFirst ? neighborLowerAndBroad.xy : selfLowerState;
                firstTermLower = addFixed64Gpu(
                    firstTermLower, convertFloatFluxToFixed64Gpu(edgeWeight * (firstLower.x - secondLower.x), isCurrentCellFirst)
                );
                const float lowDifference = firstLower.y - secondLower.y;
                if (lowDifference != 0.0) {
                    firstTermLower = addFixed64Gpu(
                        firstTermLower, convertFloatFluxToFixed64Gpu(edgeWeight * lowDifference, isCurrentCellFirst)
                    );
                }
            }
            if (broadActive) {
                const float2 firstBroad = isCurrentCellFirst ? selfBroadState : neighborLowerAndBroad.zw;
                const float2 secondBroad = isCurrentCellFirst ? neighborLowerAndBroad.zw : selfBroadState;
                firstTermBroad = addFixed64Gpu(
                    firstTermBroad, convertFloatFluxToFixed64Gpu(edgeWeight * (firstBroad.x - secondBroad.x), isCurrentCellFirst)
                );
                const float lowDifference = firstBroad.y - secondBroad.y;
                if (lowDifference != 0.0) {
                    firstTermBroad = addFixed64Gpu(
                        firstTermBroad, convertFloatFluxToFixed64Gpu(edgeWeight * lowDifference, isCurrentCellFirst)
                    );
                }
            }
        }
    }

    PlanetMantleDiffusionState firstTermState;
    firstTermState.upperAndLowerDoubleSingle = float4(packFixed64Gpu(firstTermUpper), packFixed64Gpu(firstTermLower));
    firstTermState.broadDoubleSingleAndReserved = float4(packFixed64Gpu(firstTermBroad), relativeInverseAreaHigh, 0.0);
    firstTermOutput[cellIndex] = firstTermState;
    stageOneTermOutput[cellIndex] = firstTermState;

    const int2 accumulatedUpper =
        multiplyFixed64ByCoefficientRoundedGpu(firstTermUpper, uniforms.upperFirstStageCoefficient);
    const int2 accumulatedLower =
        multiplyFixed64ByCoefficientRoundedGpu(firstTermLower, uniforms.lowerFirstStageCoefficient);
    int2 accumulatedBroad =
        multiplyFixed64ByCoefficientRoundedGpu(firstTermBroad, uniforms.broadFirstStageCoefficient);
    if (uniforms.broadFromUpperFirstStageCoefficient != 0.0) {
        accumulatedBroad = addFixed64Gpu(
            accumulatedBroad,
            multiplyFixed64ByCoefficientRoundedGpu(firstTermUpper, uniforms.broadFromUpperFirstStageCoefficient)
        );
    }
    if (uniforms.broadRelaxationFactor != 0.0) {
        const float relativeAreaScale = 1.0 / max(relativeInverseAreaHigh, 1.0e-12);
        const float relaxationHigh =
            uniforms.broadRelaxationFactor * relativeAreaScale * (selfUpperState.x - selfBroadState.x);
        const float relaxationLow =
            uniforms.broadRelaxationFactor * relativeAreaScale * (selfUpperState.y - selfBroadState.y);
        accumulatedBroad = addFixed64Gpu(accumulatedBroad, convertFloatFluxToFixed64Gpu(relaxationHigh, false));
        if (relaxationLow != 0.0) {
            accumulatedBroad = addFixed64Gpu(accumulatedBroad, convertFloatFluxToFixed64Gpu(relaxationLow, false));
        }
    }

    PlanetMantleDiffusionState initialAccumulation;
    if (uniforms.isFinalStage != 0u) {
        const float2 finalUpper =
            convertFixed64ToFinalTemperatureIncrementGpu(accumulatedUpper, relativeInverseAreaHigh, relativeInverseAreaLow);
        const float2 finalLower =
            convertFixed64ToFinalTemperatureIncrementGpu(accumulatedLower, relativeInverseAreaHigh, relativeInverseAreaLow);
        const float2 finalBroad =
            convertFixed64ToFinalTemperatureIncrementGpu(accumulatedBroad, relativeInverseAreaHigh, relativeInverseAreaLow);
        initialAccumulation.upperAndLowerDoubleSingle = float4(finalUpper, finalLower);
        initialAccumulation.broadDoubleSingleAndReserved = float4(finalBroad, 0.0, 0.0);
    } else {
        initialAccumulation.upperAndLowerDoubleSingle =
            float4(packFixed64Gpu(accumulatedUpper), packFixed64Gpu(accumulatedLower));
        initialAccumulation.broadDoubleSingleAndReserved = float4(packFixed64Gpu(accumulatedBroad), 0.0, 0.0);
    }
    accumulationOutput[cellIndex] = initialAccumulation;
}
