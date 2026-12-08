#pragma once

#include "simulation/DoubleSingleCommon.slang"
#include "simulation/interior/MantleEdgeDiffusion.slang"
#include "simulation/planet/PlanetEdgeGeometry.slang"

struct MantleEdgeFluxAccumulator {
    float2 upper;
    float2 lower;
    float2 broad;
};

void accumulateMantleEdgeDiffusion(
    PlanetEdgeGeometry edge, float edgeSign, float3 thermalDiffusivity,
    float firstUpperTemperature, float secondUpperTemperature,
    float firstLowerTemperature, float secondLowerTemperature, float broadTemperatureDifference,
    inout MantleEdgeFluxAccumulator accumulatedFlux
) {
    const float upperFlux = computePassiveMantleEdgeDiffusiveFluxGpu(
        thermalDiffusivity.x, firstUpperTemperature, secondUpperTemperature,
        edge.edgeLengthMeters, edge.centerDistanceMeters
    );
    const float lowerFlux = computePassiveMantleEdgeDiffusiveFluxGpu(
        thermalDiffusivity.y, firstLowerTemperature, secondLowerTemperature,
        edge.edgeLengthMeters, edge.centerDistanceMeters
    );
    const float broadFlux = computePassiveMantleEdgeDiffusiveFluxGpu(
        thermalDiffusivity.z, broadTemperatureDifference, 0.0, edge.edgeLengthMeters, edge.centerDistanceMeters
    );
    addDoubleSingleFastMathSafe(accumulatedFlux.upper.x, accumulatedFlux.upper.y, -edgeSign * upperFlux);
    addDoubleSingleFastMathSafe(accumulatedFlux.lower.x, accumulatedFlux.lower.y, -edgeSign * lowerFlux);
    addDoubleSingleFastMathSafe(accumulatedFlux.broad.x, accumulatedFlux.broad.y, -edgeSign * broadFlux);
}

void applyMantleDiffusionIncrements(
    float2 upperIncrement, float2 lowerIncrement, float2 broadIncrement,
    inout float upperHigh, inout float upperLow,
    inout float lowerHigh, inout float lowerLow,
    inout float broadHigh, inout float broadLow
) {
    if (upperIncrement.x != 0.0) {
        addDoubleSingleFastMathSafe(upperHigh, upperLow, upperIncrement.x);
    }
    if (upperIncrement.y != 0.0) {
        addDoubleSingleFastMathSafe(upperHigh, upperLow, upperIncrement.y);
    }
    if (lowerIncrement.x != 0.0) {
        addDoubleSingleFastMathSafe(lowerHigh, lowerLow, lowerIncrement.x);
    }
    if (lowerIncrement.y != 0.0) {
        addDoubleSingleFastMathSafe(lowerHigh, lowerLow, lowerIncrement.y);
    }
    if (broadIncrement.x != 0.0) {
        addDoubleSingleFastMathSafe(broadHigh, broadLow, broadIncrement.x);
    }
    if (broadIncrement.y != 0.0) {
        addDoubleSingleFastMathSafe(broadHigh, broadLow, broadIncrement.y);
    }
}
