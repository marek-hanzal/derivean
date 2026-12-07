// GPU Stage k >= 2 exact-conservation Q23.40 fixed-point Chebyshev matrix-exponential recurrence pass.
// Advances zero-mean q_k = 2*q_1 + 2*q_{k-1} - q_{k-2} + sum(-s_e * 2*w_e * (T_{k-1,first} - T_{k-1,second}))
// in 64-bit integer fixed-point so edge fluxes cancel to literal integer zero across every stage,
// converting once on the final stage via 48-bit Dekker multiplication (Tal-Ezer & Kosloff 1984;
// Bergamaschi & Vianello 2000; Droniou 2014; Dekker 1971).
#include "simulation/PlanetMantleDiffusionCommon.slang"

struct PlanetMantleDiffusionStepUniforms {
    uint cellCount;
    uint stageIndex;
    uint activeChannelMask;
    uint isFinalStage;
    float upperStageCoefficient;
    float lowerStageCoefficient;
    float broadStageCoefficient;
    float broadFromUpperStageCoefficient;
};

#ifdef DERIVEAN_DXIL
ConstantBuffer<PlanetMantleDiffusionStepUniforms> uniforms : register(b0, space2);
StructuredBuffer<PlanetMantleDiffusionStencil> diffusionStencils : register(t0, space0);
StructuredBuffer<PlanetMantleDiffusionState> firstTermInput : register(t1, space0);
StructuredBuffer<PlanetMantleDiffusionState> previousTermInput : register(t2, space0);
StructuredBuffer<PlanetMantleDiffusionState> currentTermInput : register(t3, space0);
RWStructuredBuffer<PlanetMantleDiffusionState> nextTermOutput : register(u0, space1);
RWStructuredBuffer<PlanetMantleDiffusionState> accumulationOutput : register(u1, space1);
#else
ConstantBuffer<PlanetMantleDiffusionStepUniforms> uniforms;
StructuredBuffer<PlanetMantleDiffusionStencil> diffusionStencils;
StructuredBuffer<PlanetMantleDiffusionState> firstTermInput;
StructuredBuffer<PlanetMantleDiffusionState> previousTermInput;
StructuredBuffer<PlanetMantleDiffusionState> currentTermInput;
RWStructuredBuffer<PlanetMantleDiffusionState> nextTermOutput;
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
    const float selfRelativeInverseAreaHigh = stencil.normalizedEdgeWeightsHighAndRelativeInverseArea.z;
    const float selfRelativeInverseAreaLow = stencil.normalizedEdgeWeightsHighAndRelativeInverseArea.w;

    const bool upperActive = ((uniforms.activeChannelMask & 1u) != 0u);
    const bool lowerActive = ((uniforms.activeChannelMask & 2u) != 0u);
    const bool broadActive = ((uniforms.activeChannelMask & 4u) != 0u);
    const bool hasNonZeroPreviousTerm = (uniforms.stageIndex > 2u);

    const PlanetMantleDiffusionState firstTerm = firstTermInput[cellIndex];
    const PlanetMantleDiffusionState currentTerm = currentTermInput[cellIndex];
    const int2 currentUpperFixed = unpackFixed64Gpu(currentTerm.upperAndLowerDoubleSingle.xy);
    const int2 currentLowerFixed = unpackFixed64Gpu(currentTerm.upperAndLowerDoubleSingle.zw);
    const int2 currentBroadFixed = unpackFixed64Gpu(currentTerm.broadDoubleSingleAndReserved.xy);

    const float2 selfUpperTemperature = upperActive
        ? convertFixed64ToScaledTemperaturePairGpu(currentUpperFixed, selfRelativeInverseAreaHigh)
        : float2(0.0, 0.0);
    const float2 selfLowerTemperature = lowerActive
        ? convertFixed64ToScaledTemperaturePairGpu(currentLowerFixed, selfRelativeInverseAreaHigh)
        : float2(0.0, 0.0);
    const float2 selfBroadTemperature = broadActive
        ? convertFixed64ToScaledTemperaturePairGpu(currentBroadFixed, selfRelativeInverseAreaHigh)
        : float2(0.0, 0.0);

    int2 upperFluxFixed = int2(0, 0);
    int2 lowerFluxFixed = int2(0, 0);
    int2 broadFluxFixed = int2(0, 0);

    for (uint slotIndex = 0u; slotIndex < incidentEdgeCount; ++slotIndex) {
        const uint neighborCellIndex = neighborIndices[slotIndex];
        const float doubledEdgeWeight = 2.0 * normalizedEdgeWeights[slotIndex];
        const bool isCurrentCellFirst = ((firstCellSignMask & (1u << slotIndex)) != 0u);
        const PlanetMantleDiffusionState neighborTerm = currentTermInput[neighborCellIndex];
        const float neighborRelativeInverseArea = neighborTerm.broadDoubleSingleAndReserved.z;

        if (upperActive) {
            const float2 neighborUpperTemperature = convertFixed64ToScaledTemperaturePairGpu(
                unpackFixed64Gpu(neighborTerm.upperAndLowerDoubleSingle.xy), neighborRelativeInverseArea
            );
            const float2 firstUpper = isCurrentCellFirst ? selfUpperTemperature : neighborUpperTemperature;
            const float2 secondUpper = isCurrentCellFirst ? neighborUpperTemperature : selfUpperTemperature;
            upperFluxFixed = addFixed64Gpu(
                upperFluxFixed,
                convertFloatFluxToFixed64Gpu(doubledEdgeWeight * (firstUpper.x - secondUpper.x), isCurrentCellFirst)
            );
            const float lowDifference = firstUpper.y - secondUpper.y;
            if (lowDifference != 0.0) {
                upperFluxFixed = addFixed64Gpu(
                    upperFluxFixed, convertFloatFluxToFixed64Gpu(doubledEdgeWeight * lowDifference, isCurrentCellFirst)
                );
            }
        }
        if (lowerActive) {
            const float2 neighborLowerTemperature = convertFixed64ToScaledTemperaturePairGpu(
                unpackFixed64Gpu(neighborTerm.upperAndLowerDoubleSingle.zw), neighborRelativeInverseArea
            );
            const float2 firstLower = isCurrentCellFirst ? selfLowerTemperature : neighborLowerTemperature;
            const float2 secondLower = isCurrentCellFirst ? neighborLowerTemperature : selfLowerTemperature;
            lowerFluxFixed = addFixed64Gpu(
                lowerFluxFixed,
                convertFloatFluxToFixed64Gpu(doubledEdgeWeight * (firstLower.x - secondLower.x), isCurrentCellFirst)
            );
            const float lowDifference = firstLower.y - secondLower.y;
            if (lowDifference != 0.0) {
                lowerFluxFixed = addFixed64Gpu(
                    lowerFluxFixed, convertFloatFluxToFixed64Gpu(doubledEdgeWeight * lowDifference, isCurrentCellFirst)
                );
            }
        }
        if (broadActive) {
            const float2 neighborBroadTemperature = convertFixed64ToScaledTemperaturePairGpu(
                unpackFixed64Gpu(neighborTerm.broadDoubleSingleAndReserved.xy), neighborRelativeInverseArea
            );
            const float2 firstBroad = isCurrentCellFirst ? selfBroadTemperature : neighborBroadTemperature;
            const float2 secondBroad = isCurrentCellFirst ? neighborBroadTemperature : selfBroadTemperature;
            broadFluxFixed = addFixed64Gpu(
                broadFluxFixed,
                convertFloatFluxToFixed64Gpu(doubledEdgeWeight * (firstBroad.x - secondBroad.x), isCurrentCellFirst)
            );
            const float lowDifference = firstBroad.y - secondBroad.y;
            if (lowDifference != 0.0) {
                broadFluxFixed = addFixed64Gpu(
                    broadFluxFixed, convertFloatFluxToFixed64Gpu(doubledEdgeWeight * lowDifference, isCurrentCellFirst)
                );
            }
        }
    }

    PlanetMantleDiffusionState previousTerm;
    if (hasNonZeroPreviousTerm) {
        previousTerm = previousTermInput[cellIndex];
    } else {
        previousTerm.upperAndLowerDoubleSingle = float4(0.0, 0.0, 0.0, 0.0);
        previousTerm.broadDoubleSingleAndReserved = float4(0.0, 0.0, 0.0, 0.0);
    }

    int2 nextUpperFixed = int2(0, 0);
    if (upperActive) {
        nextUpperFixed = addFixed64Gpu(
            doubleFixed64Gpu(unpackFixed64Gpu(firstTerm.upperAndLowerDoubleSingle.xy)),
            doubleFixed64Gpu(currentUpperFixed)
        );
        if (hasNonZeroPreviousTerm) {
            nextUpperFixed =
                subtractFixed64Gpu(nextUpperFixed, unpackFixed64Gpu(previousTerm.upperAndLowerDoubleSingle.xy));
        }
        nextUpperFixed = addFixed64Gpu(nextUpperFixed, upperFluxFixed);
    }

    int2 nextLowerFixed = int2(0, 0);
    if (lowerActive) {
        nextLowerFixed = addFixed64Gpu(
            doubleFixed64Gpu(unpackFixed64Gpu(firstTerm.upperAndLowerDoubleSingle.zw)),
            doubleFixed64Gpu(currentLowerFixed)
        );
        if (hasNonZeroPreviousTerm) {
            nextLowerFixed =
                subtractFixed64Gpu(nextLowerFixed, unpackFixed64Gpu(previousTerm.upperAndLowerDoubleSingle.zw));
        }
        nextLowerFixed = addFixed64Gpu(nextLowerFixed, lowerFluxFixed);
    }

    int2 nextBroadFixed = int2(0, 0);
    if (broadActive) {
        nextBroadFixed = addFixed64Gpu(
            doubleFixed64Gpu(unpackFixed64Gpu(firstTerm.broadDoubleSingleAndReserved.xy)),
            doubleFixed64Gpu(currentBroadFixed)
        );
        if (hasNonZeroPreviousTerm) {
            nextBroadFixed =
                subtractFixed64Gpu(nextBroadFixed, unpackFixed64Gpu(previousTerm.broadDoubleSingleAndReserved.xy));
        }
        nextBroadFixed = addFixed64Gpu(nextBroadFixed, broadFluxFixed);
    }

    PlanetMantleDiffusionState nextState;
    nextState.upperAndLowerDoubleSingle = float4(packFixed64Gpu(nextUpperFixed), packFixed64Gpu(nextLowerFixed));
    nextState.broadDoubleSingleAndReserved = float4(packFixed64Gpu(nextBroadFixed), selfRelativeInverseAreaHigh, 0.0);
    nextTermOutput[cellIndex] = nextState;

    const PlanetMantleDiffusionState previousAccumulation = accumulationOutput[cellIndex];
    int2 accumulatedUpper = unpackFixed64Gpu(previousAccumulation.upperAndLowerDoubleSingle.xy);
    int2 accumulatedLower = unpackFixed64Gpu(previousAccumulation.upperAndLowerDoubleSingle.zw);
    int2 accumulatedBroad = unpackFixed64Gpu(previousAccumulation.broadDoubleSingleAndReserved.xy);

    if (uniforms.upperStageCoefficient != 0.0) {
        accumulatedUpper = addFixed64Gpu(
            accumulatedUpper, multiplyFixed64ByCoefficientRoundedGpu(nextUpperFixed, uniforms.upperStageCoefficient)
        );
    }
    if (uniforms.lowerStageCoefficient != 0.0) {
        accumulatedLower = addFixed64Gpu(
            accumulatedLower, multiplyFixed64ByCoefficientRoundedGpu(nextLowerFixed, uniforms.lowerStageCoefficient)
        );
    }
    if (uniforms.broadStageCoefficient != 0.0) {
        accumulatedBroad = addFixed64Gpu(
            accumulatedBroad, multiplyFixed64ByCoefficientRoundedGpu(nextBroadFixed, uniforms.broadStageCoefficient)
        );
    }
    if (uniforms.broadFromUpperStageCoefficient != 0.0) {
        accumulatedBroad = addFixed64Gpu(
            accumulatedBroad,
            multiplyFixed64ByCoefficientRoundedGpu(nextUpperFixed, uniforms.broadFromUpperStageCoefficient)
        );
    }

    PlanetMantleDiffusionState updatedAccumulation;
    if (uniforms.isFinalStage != 0u) {
        const float2 finalUpper =
            convertFixed64ToFinalTemperatureIncrementGpu(accumulatedUpper, selfRelativeInverseAreaHigh, selfRelativeInverseAreaLow);
        const float2 finalLower =
            convertFixed64ToFinalTemperatureIncrementGpu(accumulatedLower, selfRelativeInverseAreaHigh, selfRelativeInverseAreaLow);
        const float2 finalBroad =
            convertFixed64ToFinalTemperatureIncrementGpu(accumulatedBroad, selfRelativeInverseAreaHigh, selfRelativeInverseAreaLow);
        updatedAccumulation.upperAndLowerDoubleSingle = float4(finalUpper, finalLower);
        updatedAccumulation.broadDoubleSingleAndReserved = float4(finalBroad, 0.0, 0.0);
    } else {
        updatedAccumulation.upperAndLowerDoubleSingle =
            float4(packFixed64Gpu(accumulatedUpper), packFixed64Gpu(accumulatedLower));
        updatedAccumulation.broadDoubleSingleAndReserved = float4(packFixed64Gpu(accumulatedBroad), 0.0, 0.0);
    }
    accumulationOutput[cellIndex] = updatedAccumulation;
}
