#pragma once
// Shared GPU local spherical Delaunay patch sampling, sphere-anchored volcanic crust relief,
// differentiated lithology resolution, and Dekker (1971) 48-bit product helpers shared by
// SurfaceInitializeDomains.comp and SurfaceContinuumShift.comp (#107, #108, #112).

#include "simulation/PhaseEquilibriumCommon.slang"

struct PlanetDelaunayTriangle {
    float4 dualBasis0AndBedrock0;
    float4 dualBasis1AndBedrock1;
    float4 dualBasis2AndBedrock2;
    float4 fluidDepth012;
    float4 depthEnthalpyHigh012;
    float4 depthEnthalpyLow012;
    float4 chemicalCrust012AndBasaltSlot;
    float4 felsicFraction012AndGraniteSlot;
};

struct SurfaceDelaunaySample {
    float bedrockElevationMeters;
    float thermalColumnDepthMeters;
    float baseTheta;
    float residualTheta;
    float chemicalCrustMeters;
    float felsicFraction;
    float basaltSlot;
    float graniteSlot;
    bool differentiationActive;
};

// Fast-math-safe 48-bit product (hi, lo) = a * b + residual using exact 12-bit mantissa splitting
// (Dekker 1971, including the Veltkamp split, #86).
void computeDoubleSingleProductPlusResidual(
    float factorA,
    float factorB,
    float residualTerm,
    out float highOut,
    out float lowOut
) {
    const float aHigh = asfloat(asuint(factorA) & 0xFFFFF000u);
    const float aLow = factorA - aHigh;
    const float bHigh = asfloat(asuint(factorB) & 0xFFFFF000u);
    const float bLow = factorB - bHigh;
    highOut = aHigh * bHigh;
    lowOut = 0.0;
    addDoubleSingleFastMathSafe(highOut, lowOut, aHigh * bLow + aLow * bHigh);
    addDoubleSingleFastMathSafe(highOut, lowOut, aLow * bLow);
    addDoubleSingleFastMathSafe(highOut, lowOut, residualTerm);
}

// Evaluates the exact sphere-anchored volcanic crust relief [m] matching BuildSurfaceCrustReliefParams.cpp (#108).
float evaluateGlobalCrustReliefCommon(
    float localEastMeters,
    float localNorthMeters,
    float planetRadiusMeters,
    float4 waveVectorAndPhase[8],
    float4 amplitudes03,
    float4 amplitudes47
) {
    const float radius = max(planetRadiusMeters, 1.0);
    const float distanceMeters = sqrt(localEastMeters * localEastMeters + localNorthMeters * localNorthMeters);
    const float theta = distanceMeters / radius;
    const float sinc = computeAccurateSincGpu(theta);
    const float halfTheta = 0.5 * theta;
    const float halfSin = halfTheta * computeAccurateSincGpu(halfTheta);
    const float dE = localEastMeters * sinc;
    const float dN = localNorthMeters * sinc;
    const float dU = -2.0 * radius * halfSin * halfSin;

    float reliefMeters = 0.0;
    [unroll]
    for (uint m = 0u; m < 4u; ++m) {
        const float amp = amplitudes03[m];
        if (amp > 0.0) {
            const float4 kv = waveVectorAndPhase[m];
            reliefMeters += amp * sin(kv.w + kv.x * dE + kv.y * dN + kv.z * dU);
        }
    }
    [unroll]
    for (uint m = 0u; m < 4u; ++m) {
        const float amp = amplitudes47[m];
        if (amp > 0.0) {
            const float4 kv = waveVectorAndPhase[m + 4u];
            reliefMeters += amp * sin(kv.w + kv.x * dE + kv.y * dN + kv.z * dU);
        }
    }
    return reliefMeters;
}

// Evaluates the exact local spherical Delaunay triangulation at local ENU meters around SurfaceAnchor (#107).
SurfaceDelaunaySample samplePlanetDelaunayPatchCommon(
    StructuredBuffer<PlanetDelaunayTriangle> planetPatchTriangles,
    uint patchTriangleCount,
    float localEastMeters,
    float localNorthMeters,
    float planetRadiusMeters
) {
    const float radius = max(planetRadiusMeters, 1.0);
    const float distanceMeters = sqrt(localEastMeters * localEastMeters + localNorthMeters * localNorthMeters);
    const float theta = distanceMeters / radius;
    const float sinc = computeAccurateSincGpu(theta);
    const float halfTheta = 0.5 * theta;
    const float halfSin = halfTheta * computeAccurateSincGpu(halfTheta);
    const float3 pEnu = float3(
        (localEastMeters / radius) * sinc,
        (localNorthMeters / radius) * sinc,
        1.0 - 2.0 * halfSin * halfSin
    );

    uint bestTriangle = 0u;
    float bestMinWeight = -1.0e30;
    float bestW0 = 1.0;
    float bestW1 = 0.0;
    float bestW2 = 0.0;
    for (uint triIdx = 0u; triIdx < patchTriangleCount; ++triIdx) {
        const PlanetDelaunayTriangle tri = planetPatchTriangles[triIdx];
        const float w0 = dot(pEnu, tri.dualBasis0AndBedrock0.xyz);
        const float w1 = dot(pEnu, tri.dualBasis1AndBedrock1.xyz);
        const float w2 = dot(pEnu, tri.dualBasis2AndBedrock2.xyz);
        const float minW = min(w0, min(w1, w2));
        if (minW > bestMinWeight) {
            bestMinWeight = minW;
            bestTriangle = triIdx;
            bestW0 = w0;
            bestW1 = w1;
            bestW2 = w2;
            if (minW >= -1.0e-5) {
                break;
            }
        }
    }

    const PlanetDelaunayTriangle matched = planetPatchTriangles[bestTriangle];
    const float cw0 = max(bestW0, 0.0);
    const float cw1 = max(bestW1, 0.0);
    const float cw2 = max(bestW2, 0.0);
    const float weightSum = cw0 + cw1 + cw2;
    const float invWeightSum = (weightSum > 1.0e-12) ? (1.0 / weightSum) : 1.0;
    const float nw0 = cw0 * invWeightSum;
    const float nw1 = cw1 * invWeightSum;
    const float nw2 = cw2 * invWeightSum;

    const float h0 = max(matched.fluidDepth012.x, 1.0e-3);
    const float h1 = max(matched.fluidDepth012.y, 1.0e-3);
    const float h2 = max(matched.fluidDepth012.z, 1.0e-3);
    const float localThermalColumnDepth = max(nw0 * h0 + nw1 * h1 + nw2 * h2, 1.0e-3);

    const float baseTheta = matched.depthEnthalpyHigh012.x / h0;
    const float r0 = computeDoubleSingleProductResidual(
        matched.depthEnthalpyHigh012.x, matched.depthEnthalpyLow012.x, h0, baseTheta
    );
    const float r1 = computeDoubleSingleProductResidual(
        matched.depthEnthalpyHigh012.y, matched.depthEnthalpyLow012.y, h1, baseTheta
    );
    const float r2 = computeDoubleSingleProductResidual(
        matched.depthEnthalpyHigh012.z, matched.depthEnthalpyLow012.z, h2, baseTheta
    );

    SurfaceDelaunaySample result;
    result.bedrockElevationMeters =
        nw0 * matched.dualBasis0AndBedrock0.w +
        nw1 * matched.dualBasis1AndBedrock1.w +
        nw2 * matched.dualBasis2AndBedrock2.w;
    result.thermalColumnDepthMeters = localThermalColumnDepth;
    result.baseTheta = baseTheta;
    result.residualTheta = (nw0 * r0 + nw1 * r1 + nw2 * r2) / localThermalColumnDepth;
    result.chemicalCrustMeters =
        nw0 * matched.chemicalCrust012AndBasaltSlot.x +
        nw1 * matched.chemicalCrust012AndBasaltSlot.y +
        nw2 * matched.chemicalCrust012AndBasaltSlot.z;
    result.felsicFraction =
        nw0 * matched.felsicFraction012AndGraniteSlot.x +
        nw1 * matched.felsicFraction012AndGraniteSlot.y +
        nw2 * matched.felsicFraction012AndGraniteSlot.z;
    result.basaltSlot = matched.chemicalCrust012AndBasaltSlot.w;
    result.graniteSlot = matched.felsicFraction012AndGraniteSlot.w;
    result.differentiationActive = (result.basaltSlot >= 0.0);
    return result;
}

uint resolveDifferentiatedSolidSlotCommon(
    uint equilibratedMaterialIndex,
    bool isRheologicallyLocked,
    SurfaceDelaunaySample sample
) {
    if (isRheologicallyLocked && sample.differentiationActive) {
        if (sample.chemicalCrustMeters >= 2000.0 && sample.felsicFraction >= 0.70 && sample.graniteSlot >= 0.0) {
            return uint(sample.graniteSlot + 0.5);
        }
        if (sample.chemicalCrustMeters >= 400.0 && sample.felsicFraction >= 0.30) {
            return uint(sample.basaltSlot + 0.5);
        }
    }
    return equilibratedMaterialIndex;
}
