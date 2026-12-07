// Cohesive coordinate-preserving GPU surface domain shift with 48-bit parent enthalpy inheritance, exact GPU Delaunay patch, sphere-anchored crust relief, and shift ledger (531 lines).
#include "simulation/PhaseEquilibriumCommon.slang"

struct SurfaceCellState {
    float4 depthMomentumTemperature;
    float4 enthalpyAndRates;
    float4 substrateAndMaterial;
    float4 precisionAndThermodynamics;
};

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

struct ShiftUniforms {
    int4 shiftColumnsEastPerDomain;
    int4 shiftColumnsNorthPerDomain;
    float4 domainSpacingsMeters;
    float4 domainReferenceDepthsMeters;
    float4 preShiftRemainderEastMeters;
    float4 preShiftRemainderNorthMeters;
    float4 planetFallbackState;          // x = depthAnomalyMeters, y = temperatureKelvin, z = gpuMaterialIndex, w = bedrockMeters
    float4 planetFallbackThermodynamics; // x = specificEnthalpyHigh, y = solidFraction, z = thermoMaterialIndex, w = thermalColumnDepthMeters
    float4 planetFallbackPrecision;      // x = specificEnthalpyLow (#86), yzw = reserved
    float4 postShiftRemainderEastMeters;
    float4 postShiftRemainderNorthMeters;
    float4 planetPatchParameters;        // x = triangleCount, y = planetRadiusMeters, z = referenceFluidDepthMeters, w = reserved
    float4 crustReliefWaveVectorAndPhase[8];
    float4 crustReliefAmplitudes03;
    float4 crustReliefAmplitudes47;
};

#ifdef DERIVEAN_DXIL
ConstantBuffer<ShiftUniforms> uniforms : register(b0, space2);
StructuredBuffer<SurfaceCellState> surfaceStatesInput : register(t0, space0);
StructuredBuffer<GpuMaterialParameters> materialTable : register(t1, space0);
StructuredBuffer<PlanetDelaunayTriangle> planetPatchTriangles : register(t2, space0);
RWStructuredBuffer<SurfaceCellState> surfaceStatesOutput : register(u0, space1);
RWStructuredBuffer<float4> groupFluxScratch : register(u1, space1);
#else
ConstantBuffer<ShiftUniforms> uniforms;
StructuredBuffer<SurfaceCellState> surfaceStatesInput;
StructuredBuffer<GpuMaterialParameters> materialTable;
StructuredBuffer<PlanetDelaunayTriangle> planetPatchTriangles;
RWStructuredBuffer<SurfaceCellState> surfaceStatesOutput;
RWStructuredBuffer<float4> groupFluxScratch;
#endif

static const uint kDomainDimension = 512u;
static const uint kCellsPerDomain = 512u * 512u;
static const uint kGroupsPerDomain = 64u * 64u;

groupshared float sharedDeltaVolume[64];
groupshared float sharedDeltaEnthalpy[64];
groupshared float sharedDeltaRadiatedEnthalpy[64];

uint computeFlatIndexClamped(uint domainIndex, int eastIndex, int northIndex) {
    const uint clampedEast = uint(clamp(eastIndex, 0, 511));
    const uint clampedNorth = uint(clamp(northIndex, 0, 511));
    return domainIndex * kCellsPerDomain + clampedNorth * kDomainDimension + clampedEast;
}

// Evaluates the exact sphere-anchored volcanic crust relief [m] matching BuildSurfaceCrustReliefParams.cpp (#108).
float evaluateGlobalCrustRelief(float localEastMeters, float localNorthMeters, float planetRadiusMeters) {
    const float radius = max(planetRadiusMeters, 1.0);
    const float distanceMeters = sqrt(localEastMeters * localEastMeters + localNorthMeters * localNorthMeters);
    const float theta = distanceMeters / radius;
    const float sinc = (theta > 1.0e-4) ? (sin(theta) / theta) : (1.0 - (theta * theta) * (1.0 / 6.0));
    const float halfSin = sin(0.5 * theta);
    const float dE = localEastMeters * sinc;
    const float dN = localNorthMeters * sinc;
    const float dU = -2.0 * radius * halfSin * halfSin;

    float reliefMeters = 0.0;
    [unroll]
    for (uint m = 0u; m < 4u; ++m) {
        const float amp = uniforms.crustReliefAmplitudes03[m];
        if (amp > 0.0) {
            const float4 kv = uniforms.crustReliefWaveVectorAndPhase[m];
            reliefMeters += amp * sin(kv.w + kv.x * dE + kv.y * dN + kv.z * dU);
        }
    }
    [unroll]
    for (uint m = 0u; m < 4u; ++m) {
        const float amp = uniforms.crustReliefAmplitudes47[m];
        if (amp > 0.0) {
            const float4 kv = uniforms.crustReliefWaveVectorAndPhase[m + 4u];
            reliefMeters += amp * sin(kv.w + kv.x * dE + kv.y * dN + kv.z * dU);
        }
    }
    return reliefMeters;
}

// Samples local planetary chemical crust maturity [0..1] from the Delaunay spatial patch so sub-grid crust
// relief is strictly driven by authoritative differentiated crust thickness (zero when disabled or unextracted, #95).
float samplePatchCrustMaturityScale(float localEastMeters, float localNorthMeters, float planetRadiusMeters, uint triCount) {
    if (triCount == 0u) {
        return 0.0;
    }
    const float radius = max(planetRadiusMeters, 1.0);
    const float distanceMeters = sqrt(localEastMeters * localEastMeters + localNorthMeters * localNorthMeters);
    const float theta = distanceMeters / radius;
    const float sinc = (theta > 1.0e-5) ? (sin(theta) / theta) : (1.0 - (theta * theta) * (1.0 / 6.0));
    const float3 pEnu = float3((localEastMeters / radius) * sinc, (localNorthMeters / radius) * sinc, cos(theta));

    uint bestTriangle = 0u;
    float bestMinWeight = -1.0e30;
    float bestW0 = 1.0;
    float bestW1 = 0.0;
    float bestW2 = 0.0;
    for (uint triIdx = 0u; triIdx < triCount; ++triIdx) {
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
    if (matched.chemicalCrust012AndBasaltSlot.w < 0.0) {
        return 0.0;
    }
    const float cw0 = max(bestW0, 0.0);
    const float cw1 = max(bestW1, 0.0);
    const float cw2 = max(bestW2, 0.0);
    const float invSum = 1.0 / max(cw0 + cw1 + cw2, 1.0e-12);
    const float localChemCrust =
        (cw0 * matched.chemicalCrust012AndBasaltSlot.x +
         cw1 * matched.chemicalCrust012AndBasaltSlot.y +
         cw2 * matched.chemicalCrust012AndBasaltSlot.z) * invSum;
    return clamp(localChemCrust / 200.0, 0.0, 1.0);
}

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

// Physical coordinate-preserving domain shift:
// - Preserves exact bit-identical overlap where source coordinates lie inside [0..511]^2.
// - Never wraps departing cells onto disjoint coordinates; newly exposed cells sample the finest
//   covering parent domain at their true physical coordinates (or the exact local Delaunay planet
//   triangulation at Domain 3's edge, #107).
// - Records exact workgroup-reduced kinematic boundary volume & enthalpy transfer into groupFluxScratch.
[shader("compute")]
[numthreads(8, 8, 1)]
void csMain(
    uint3 dispatchThreadIdentifier : SV_DispatchThreadID,
    uint3 groupIdentifier : SV_GroupID,
    uint groupIndex : SV_GroupIndex
) {
    const uint eastIndex = dispatchThreadIdentifier.x;
    const uint northIndex = dispatchThreadIdentifier.y;
    const uint domainIndex = dispatchThreadIdentifier.z;
    if (eastIndex >= kDomainDimension || northIndex >= kDomainDimension || domainIndex >= 4u) {
        return;
    }

    const int shiftEast = uniforms.shiftColumnsEastPerDomain[domainIndex];
    const int shiftNorth = uniforms.shiftColumnsNorthPerDomain[domainIndex];
    const int sourceEast = int(eastIndex) + shiftEast;
    const int sourceNorth = int(northIndex) + shiftNorth;

    const uint destinationIndex = domainIndex * kCellsPerDomain + northIndex * kDomainDimension + eastIndex;
    const SurfaceCellState previousDestinationState = surfaceStatesInput[destinationIndex];
    SurfaceCellState resolvedState;

    if (sourceEast >= 0 && sourceEast < 512 && sourceNorth >= 0 && sourceNorth < 512) {
        const uint sourceIndex = domainIndex * kCellsPerDomain + uint(sourceNorth) * kDomainDimension + uint(sourceEast);
        resolvedState = surfaceStatesInput[sourceIndex];
    } else {
        const float cellSpacing = uniforms.domainSpacingsMeters[domainIndex];
        const float targetReferenceDepth = uniforms.domainReferenceDepthsMeters[domainIndex];
        const float physicalEastFromOldAnchor =
            (float(sourceEast) + 0.5 - 256.0) * cellSpacing - uniforms.preShiftRemainderEastMeters[domainIndex];
        const float physicalNorthFromOldAnchor =
            (float(sourceNorth) + 0.5 - 256.0) * cellSpacing - uniforms.preShiftRemainderNorthMeters[domainIndex];
        const float newEastMeters =
            (float(eastIndex) + 0.5 - 256.0) * cellSpacing - uniforms.postShiftRemainderEastMeters[domainIndex];
        const float newNorthMeters =
            (float(northIndex) + 0.5 - 256.0) * cellSpacing - uniforms.postShiftRemainderNorthMeters[domainIndex];
        const float planetRadius = max(uniforms.planetPatchParameters.y, 1.0);

        bool sampledFromParentDomain = false;
        for (uint parentDomain = domainIndex + 1u; parentDomain < 4u; ++parentDomain) {
            const float parentSpacing = uniforms.domainSpacingsMeters[parentDomain];
            const float parentContinuousEast =
                (physicalEastFromOldAnchor + uniforms.preShiftRemainderEastMeters[parentDomain]) / parentSpacing + 256.0 - 0.5;
            const float parentContinuousNorth =
                (physicalNorthFromOldAnchor + uniforms.preShiftRemainderNorthMeters[parentDomain]) / parentSpacing + 256.0 - 0.5;

            if (parentContinuousEast >= 0.0 && parentContinuousEast <= 511.0 &&
                parentContinuousNorth >= 0.0 && parentContinuousNorth <= 511.0) {
                const int baseEast = int(floor(parentContinuousEast));
                const int baseNorth = int(floor(parentContinuousNorth));
                const float weightEast = parentContinuousEast - float(baseEast);
                const float weightNorth = parentContinuousNorth - float(baseNorth);

                const SurfaceCellState sampleSouthWest = surfaceStatesInput[computeFlatIndexClamped(parentDomain, baseEast, baseNorth)];
                const SurfaceCellState sampleSouthEast = surfaceStatesInput[computeFlatIndexClamped(parentDomain, baseEast + 1, baseNorth)];
                const SurfaceCellState sampleNorthWest = surfaceStatesInput[computeFlatIndexClamped(parentDomain, baseEast, baseNorth + 1)];
                const SurfaceCellState sampleNorthEast = surfaceStatesInput[computeFlatIndexClamped(parentDomain, baseEast + 1, baseNorth + 1)];

                const float weightSouthWest = (1.0 - weightEast) * (1.0 - weightNorth);
                const float weightSouthEast = weightEast * (1.0 - weightNorth);
                const float weightNorthWest = (1.0 - weightEast) * weightNorth;
                const float weightNorthEast = weightEast * weightNorth;

                const float parentDepth =
                    weightSouthWest * sampleSouthWest.depthMomentumTemperature.x +
                    weightSouthEast * sampleSouthEast.depthMomentumTemperature.x +
                    weightNorthWest * sampleNorthWest.depthMomentumTemperature.x +
                    weightNorthEast * sampleNorthEast.depthMomentumTemperature.x;
                const float safeParentDepth = max(parentDepth, 1.0e-3);
                // Interpolate conserved 48-bit column enthalpy (hi, lo) relative to baseTheta without FP32 collapse
                // so newly exposed finer cells retain the parent's exact sub-ULP thermal residual (#78, #86).
                const float baseTheta =
                    sampleSouthWest.enthalpyAndRates.x / max(sampleSouthWest.depthMomentumTemperature.x, 1.0e-3);
                const float residualEnthalpySW =
                    (sampleSouthWest.enthalpyAndRates.x - sampleSouthWest.depthMomentumTemperature.x * baseTheta) +
                    sampleSouthWest.precisionAndThermodynamics.x;
                const float residualEnthalpySE =
                    (sampleSouthEast.enthalpyAndRates.x - sampleSouthEast.depthMomentumTemperature.x * baseTheta) +
                    sampleSouthEast.precisionAndThermodynamics.x;
                const float residualEnthalpyNW =
                    (sampleNorthWest.enthalpyAndRates.x - sampleNorthWest.depthMomentumTemperature.x * baseTheta) +
                    sampleNorthWest.precisionAndThermodynamics.x;
                const float residualEnthalpyNE =
                    (sampleNorthEast.enthalpyAndRates.x - sampleNorthEast.depthMomentumTemperature.x * baseTheta) +
                    sampleNorthEast.precisionAndThermodynamics.x;
                const float parentResidualEnthalpy =
                    weightSouthWest * residualEnthalpySW +
                    weightSouthEast * residualEnthalpySE +
                    weightNorthWest * residualEnthalpyNW +
                    weightNorthEast * residualEnthalpyNE;
                const float parentResidualTheta = parentResidualEnthalpy / safeParentDepth;
                const float parentSpecificEnthalpy = baseTheta + parentResidualTheta;
                const float parentVelocityEast =
                    (weightSouthWest * sampleSouthWest.depthMomentumTemperature.y +
                     weightSouthEast * sampleSouthEast.depthMomentumTemperature.y +
                     weightNorthWest * sampleNorthWest.depthMomentumTemperature.y +
                     weightNorthEast * sampleNorthEast.depthMomentumTemperature.y) / safeParentDepth;
                const float parentVelocityNorth =
                    (weightSouthWest * sampleSouthWest.depthMomentumTemperature.z +
                     weightSouthEast * sampleSouthEast.depthMomentumTemperature.z +
                     weightNorthWest * sampleNorthWest.depthMomentumTemperature.z +
                     weightNorthEast * sampleNorthEast.depthMomentumTemperature.z) / safeParentDepth;
                // Differential sphere-anchored crust relief inheritance (#108): strip the parent stencil's
                // analytic relief before bilinearly interpolating the smooth planetary/custom bedrock residual,
                // then evaluate exact sphere-anchored relief at the child cell's true physical coordinates.
                const int parentEast0 = clamp(baseEast, 0, 511);
                const int parentEast1 = clamp(baseEast + 1, 0, 511);
                const int parentNorth0 = clamp(baseNorth, 0, 511);
                const int parentNorth1 = clamp(baseNorth + 1, 0, 511);
                const float parentNewEast0 = newEastMeters +
                    (((float(parentEast0) + 0.5 - 256.0) * parentSpacing - uniforms.preShiftRemainderEastMeters[parentDomain]) -
                     physicalEastFromOldAnchor);
                const float parentNewEast1 = newEastMeters +
                    (((float(parentEast1) + 0.5 - 256.0) * parentSpacing - uniforms.preShiftRemainderEastMeters[parentDomain]) -
                     physicalEastFromOldAnchor);
                const float parentNewNorth0 = newNorthMeters +
                    (((float(parentNorth0) + 0.5 - 256.0) * parentSpacing - uniforms.preShiftRemainderNorthMeters[parentDomain]) -
                     physicalNorthFromOldAnchor);
                const float parentNewNorth1 = newNorthMeters +
                    (((float(parentNorth1) + 0.5 - 256.0) * parentSpacing - uniforms.preShiftRemainderNorthMeters[parentDomain]) -
                     physicalNorthFromOldAnchor);
                const uint patchTriCountForParent = uint(uniforms.planetPatchParameters.x + 0.5);
                const float parentCrustMaturity =
                    samplePatchCrustMaturityScale(newEastMeters, newNorthMeters, planetRadius, patchTriCountForParent);
                const float reliefSW =
                    (1.0 - computeMobileLiquidFraction(sampleSouthWest.enthalpyAndRates.w)) * parentCrustMaturity *
                    evaluateGlobalCrustRelief(parentNewEast0, parentNewNorth0, planetRadius);
                const float reliefSE =
                    (1.0 - computeMobileLiquidFraction(sampleSouthEast.enthalpyAndRates.w)) * parentCrustMaturity *
                    evaluateGlobalCrustRelief(parentNewEast1, parentNewNorth0, planetRadius);
                const float reliefNW =
                    (1.0 - computeMobileLiquidFraction(sampleNorthWest.enthalpyAndRates.w)) * parentCrustMaturity *
                    evaluateGlobalCrustRelief(parentNewEast0, parentNewNorth1, planetRadius);
                const float reliefNE =
                    (1.0 - computeMobileLiquidFraction(sampleNorthEast.enthalpyAndRates.w)) * parentCrustMaturity *
                    evaluateGlobalCrustRelief(parentNewEast1, parentNewNorth1, planetRadius);
                const float parentResidualBedrock =
                    weightSouthWest * (sampleSouthWest.substrateAndMaterial.x - reliefSW) +
                    weightSouthEast * (sampleSouthEast.substrateAndMaterial.x - reliefSE) +
                    weightNorthWest * (sampleNorthWest.substrateAndMaterial.x - reliefNW) +
                    weightNorthEast * (sampleNorthEast.substrateAndMaterial.x - reliefNE);
                const float parentThermalColumnDepth = max(
                    weightSouthWest * sampleSouthWest.precisionAndThermodynamics.w +
                        weightSouthEast * sampleSouthEast.precisionAndThermodynamics.w +
                        weightNorthWest * sampleNorthWest.precisionAndThermodynamics.w +
                        weightNorthEast * sampleNorthEast.precisionAndThermodynamics.w,
                    0.0
                );

                const uint parentMaterialIndex = clamp(uint(sampleSouthWest.substrateAndMaterial.y + 0.5), 0u, 127u);
                const uint thermoMaterialIndex = resolveStoredThermodynamicMaterialIndex(
                    sampleSouthWest.precisionAndThermodynamics.z, parentMaterialIndex, materialTable
                );
                const GpuMaterialParameters thermoMaterial = materialTable[thermoMaterialIndex];
                const float minimumEnthalpy = computeMinimumSpecificEnthalpyEquivalentKelvin(thermoMaterial);
                const float maximumEnthalpy = computeMaximumSpecificEnthalpyEquivalentKelvin(thermoMaterial);
                const float clampedSpecificEnthalpy = clamp(parentSpecificEnthalpy, minimumEnthalpy, maximumEnthalpy);
                const bool wasClamped =
                    (parentSpecificEnthalpy < minimumEnthalpy) || (parentSpecificEnthalpy > maximumEnthalpy);

                float equilibratedTemperature = 0.0;
                float equilibratedSolidFraction = 0.0;
                uint equilibratedMaterialIndex = parentMaterialIndex;
                bool isRheologicallyLocked = false;
                equilibratePhaseFromEnthalpy(
                    clampedSpecificEnthalpy,
                    thermoMaterial,
                    thermoMaterialIndex,
                    equilibratedTemperature,
                    equilibratedSolidFraction,
                    equilibratedMaterialIndex,
                    isRheologicallyLocked
                );
                equilibratedMaterialIndex = preserveDifferentiatedSolidMaterialIndex(
                    parentMaterialIndex,
                    sampleSouthWest.enthalpyAndRates.w,
                    equilibratedMaterialIndex,
                    isRheologicallyLocked
                );

                const float parentReferenceDepth = uniforms.domainReferenceDepthsMeters[parentDomain];
                const float resolvedDepth = max(targetReferenceDepth * 0.2, targetReferenceDepth + (parentDepth - parentReferenceDepth));
                const float resolvedVelocityEast = isRheologicallyLocked ? 0.0 : parentVelocityEast;
                const float resolvedVelocityNorth = isRheologicallyLocked ? 0.0 : parentVelocityNorth;

                float resolvedEnthalpyHigh = 0.0;
                float resolvedEnthalpyLow = 0.0;
                if (wasClamped) {
                    computeDoubleSingleProductPlusResidual(
                        resolvedDepth, clampedSpecificEnthalpy, 0.0, resolvedEnthalpyHigh, resolvedEnthalpyLow
                    );
                } else {
                    computeDoubleSingleProductPlusResidual(
                        resolvedDepth, baseTheta, resolvedDepth * parentResidualTheta, resolvedEnthalpyHigh, resolvedEnthalpyLow
                    );
                }

                resolvedState.depthMomentumTemperature = float4(
                    resolvedDepth,
                    resolvedDepth * resolvedVelocityEast,
                    resolvedDepth * resolvedVelocityNorth,
                    equilibratedTemperature
                );
                resolvedState.enthalpyAndRates = float4(
                    resolvedEnthalpyHigh,
                    0.0,
                    0.0,
                    equilibratedSolidFraction
                );
                const float childCrustRelief =
                    (1.0 - computeMobileLiquidFraction(equilibratedSolidFraction)) * parentCrustMaturity *
                    evaluateGlobalCrustRelief(newEastMeters, newNorthMeters, planetRadius);
                resolvedState.substrateAndMaterial = float4(
                    parentResidualBedrock + childCrustRelief,
                    float(equilibratedMaterialIndex),
                    sampleSouthWest.substrateAndMaterial.z,
                    0.0
                );
                resolvedState.precisionAndThermodynamics = float4(
                    resolvedEnthalpyLow,
                    0.0,
                    float(thermoMaterialIndex),
                    parentThermalColumnDepth
                );
                sampledFromParentDomain = true;
                break;
            }
        }

        if (!sampledFromParentDomain) {
            const float fallbackDepth = max(targetReferenceDepth * 0.2, targetReferenceDepth + uniforms.planetFallbackState.x);
            const uint patchTriangleCount = uint(uniforms.planetPatchParameters.x + 0.5);
            if (patchTriangleCount > 0u) {
                // Evaluate the exact local spherical Delaunay triangulation at the cell's physical post-shift
                // coordinates relative to the new anchor so traveling across Delaunay edges never smears
                // temperatures, phases, bedrock, or thermal column depth (#107).
                const float distanceMeters = sqrt(newEastMeters * newEastMeters + newNorthMeters * newNorthMeters);
                const float theta = distanceMeters / planetRadius;
                const float sinc = (theta > 1.0e-4) ? (sin(theta) / theta) : (1.0 - (theta * theta) * (1.0 / 6.0));
                const float halfSin = sin(0.5 * theta);
                const float3 pEnu = float3(
                    (newEastMeters / planetRadius) * sinc,
                    (newNorthMeters / planetRadius) * sinc,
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

                const float localBedrockElevation =
                    nw0 * matched.dualBasis0AndBedrock0.w +
                    nw1 * matched.dualBasis1AndBedrock1.w +
                    nw2 * matched.dualBasis2AndBedrock2.w;
                const float h0 = max(matched.fluidDepth012.x, 1.0e-3);
                const float h1 = max(matched.fluidDepth012.y, 1.0e-3);
                const float h2 = max(matched.fluidDepth012.z, 1.0e-3);
                const float localThermalColumnDepth = max(nw0 * h0 + nw1 * h1 + nw2 * h2, 1.0e-3);

                const float baseTheta = matched.depthEnthalpyHigh012.x / h0;
                const float r0 = (matched.depthEnthalpyHigh012.x - h0 * baseTheta) + matched.depthEnthalpyLow012.x;
                const float r1 = (matched.depthEnthalpyHigh012.y - h1 * baseTheta) + matched.depthEnthalpyLow012.y;
                const float r2 = (matched.depthEnthalpyHigh012.z - h2 * baseTheta) + matched.depthEnthalpyLow012.z;
                const float residualTheta = (nw0 * r0 + nw1 * r1 + nw2 * r2) / localThermalColumnDepth;
                const float localSpecificEnthalpy = baseTheta + residualTheta;

                const uint thermoMaterialIndex = clamp(uint(uniforms.planetFallbackThermodynamics.z + 0.5), 0u, 127u);
                const GpuMaterialParameters thermoMaterial = materialTable[thermoMaterialIndex];
                const float minimumEnthalpy = computeMinimumSpecificEnthalpyEquivalentKelvin(thermoMaterial);
                const float maximumEnthalpy = computeMaximumSpecificEnthalpyEquivalentKelvin(thermoMaterial);
                const float clampedSpecificEnthalpy = clamp(localSpecificEnthalpy, minimumEnthalpy, maximumEnthalpy);
                const bool wasClamped =
                    (localSpecificEnthalpy < minimumEnthalpy) || (localSpecificEnthalpy > maximumEnthalpy);

                float equilibratedTemperature = 0.0;
                float equilibratedSolidFraction = 0.0;
                uint equilibratedMaterialIndex = thermoMaterialIndex;
                bool isRheologicallyLocked = false;
                equilibratePhaseFromEnthalpy(
                    clampedSpecificEnthalpy,
                    thermoMaterial,
                    thermoMaterialIndex,
                    equilibratedTemperature,
                    equilibratedSolidFraction,
                    equilibratedMaterialIndex,
                    isRheologicallyLocked
                );
                const float localChemCrust =
                    nw0 * matched.chemicalCrust012AndBasaltSlot.x +
                    nw1 * matched.chemicalCrust012AndBasaltSlot.y +
                    nw2 * matched.chemicalCrust012AndBasaltSlot.z;
                const float localFelsicFrac =
                    nw0 * matched.felsicFraction012AndGraniteSlot.x +
                    nw1 * matched.felsicFraction012AndGraniteSlot.y +
                    nw2 * matched.felsicFraction012AndGraniteSlot.z;
                const bool diffActive = (matched.chemicalCrust012AndBasaltSlot.w >= 0.0);
                if (isRheologicallyLocked && diffActive) {
                    if (localChemCrust >= 2000.0 && localFelsicFrac >= 0.70 && matched.felsicFraction012AndGraniteSlot.w >= 0.0) {
                        equilibratedMaterialIndex = uint(matched.felsicFraction012AndGraniteSlot.w + 0.5);
                    } else if (localChemCrust >= 400.0 && localFelsicFrac >= 0.30) {
                        equilibratedMaterialIndex = uint(matched.chemicalCrust012AndBasaltSlot.w + 0.5);
                    }
                }

                float localEnthalpyHigh = 0.0;
                float localEnthalpyLow = 0.0;
                if (wasClamped) {
                    computeDoubleSingleProductPlusResidual(
                        fallbackDepth, clampedSpecificEnthalpy, 0.0, localEnthalpyHigh, localEnthalpyLow
                    );
                } else {
                    computeDoubleSingleProductPlusResidual(
                        fallbackDepth, baseTheta, fallbackDepth * residualTheta, localEnthalpyHigh, localEnthalpyLow
                    );
                }

                const float localCrustMaturity = diffActive ? clamp(localChemCrust / 200.0, 0.0, 1.0) : 0.0;
                const float localCrustRelief =
                    (1.0 - computeMobileLiquidFraction(equilibratedSolidFraction)) * localCrustMaturity *
                    evaluateGlobalCrustRelief(newEastMeters, newNorthMeters, planetRadius);
                resolvedState.depthMomentumTemperature = float4(fallbackDepth, 0.0, 0.0, equilibratedTemperature);
                resolvedState.enthalpyAndRates = float4(localEnthalpyHigh, 0.0, 0.0, equilibratedSolidFraction);
                resolvedState.substrateAndMaterial = float4(
                    localBedrockElevation + localCrustRelief,
                    float(equilibratedMaterialIndex),
                    0.0,
                    0.0
                );
                resolvedState.precisionAndThermodynamics = float4(
                    localEnthalpyLow,
                    0.0,
                    float(thermoMaterialIndex),
                    localThermalColumnDepth
                );
            } else {
                const float fallbackTemperature = uniforms.planetFallbackState.y;
                const float fallbackSpecificEnthalpyHigh = uniforms.planetFallbackThermodynamics.x;
                const float fallbackSpecificEnthalpyLow = uniforms.planetFallbackPrecision.x;
                const float fallbackSolidFraction = uniforms.planetFallbackThermodynamics.y;
                const float fallbackThermoMaterialIndex = uniforms.planetFallbackThermodynamics.z;
                const float fallbackThermalColumnDepth = uniforms.planetFallbackThermodynamics.w;
                float fallbackEnthalpyHigh = 0.0;
                float fallbackEnthalpyLow = 0.0;
                computeDoubleSingleProductPlusResidual(
                    fallbackDepth,
                    fallbackSpecificEnthalpyHigh,
                    fallbackDepth * fallbackSpecificEnthalpyLow,
                    fallbackEnthalpyHigh,
                    fallbackEnthalpyLow
                );
                const float fallbackCrustRelief =
                    (1.0 - computeMobileLiquidFraction(fallbackSolidFraction)) *
                    evaluateGlobalCrustRelief(newEastMeters, newNorthMeters, planetRadius);
                resolvedState.depthMomentumTemperature = float4(fallbackDepth, 0.0, 0.0, fallbackTemperature);
                resolvedState.enthalpyAndRates = float4(fallbackEnthalpyHigh, 0.0, 0.0, fallbackSolidFraction);
                resolvedState.substrateAndMaterial = float4(
                    uniforms.planetFallbackState.w + fallbackCrustRelief,
                    uniforms.planetFallbackState.z,
                    0.0,
                    0.0
                );
                resolvedState.precisionAndThermodynamics = float4(
                    fallbackEnthalpyLow,
                    0.0,
                    fallbackThermoMaterialIndex,
                    fallbackThermalColumnDepth
                );
            }
        }
    }

    surfaceStatesOutput[destinationIndex] = resolvedState;

    const float cellSpacing = uniforms.domainSpacingsMeters[domainIndex];
    const float cellArea = cellSpacing * cellSpacing;
    sharedDeltaVolume[groupIndex] = (resolvedState.depthMomentumTemperature.x - previousDestinationState.depthMomentumTemperature.x) * cellArea;
    sharedDeltaEnthalpy[groupIndex] =
        ((resolvedState.enthalpyAndRates.x - previousDestinationState.enthalpyAndRates.x) +
         (resolvedState.precisionAndThermodynamics.x - previousDestinationState.precisionAndThermodynamics.x)) * cellArea;
    sharedDeltaRadiatedEnthalpy[groupIndex] =
        ((resolvedState.substrateAndMaterial.w - previousDestinationState.substrateAndMaterial.w) +
         (resolvedState.precisionAndThermodynamics.y - previousDestinationState.precisionAndThermodynamics.y)) * cellArea;
    GroupMemoryBarrierWithGroupSync();

    for (uint stride = 32u; stride > 0u; stride >>= 1u) {
        if (groupIndex < stride) {
            sharedDeltaVolume[groupIndex] += sharedDeltaVolume[groupIndex + stride];
            sharedDeltaEnthalpy[groupIndex] += sharedDeltaEnthalpy[groupIndex + stride];
            sharedDeltaRadiatedEnthalpy[groupIndex] += sharedDeltaRadiatedEnthalpy[groupIndex + stride];
        }
        GroupMemoryBarrierWithGroupSync();
    }

    if (groupIndex == 0u) {
        const uint scratchSlot = domainIndex * kGroupsPerDomain + groupIdentifier.y * 64u + groupIdentifier.x;
        groupFluxScratch[scratchSlot] = float4(
            sharedDeltaVolume[0],
            sharedDeltaEnthalpy[0],
            sharedDeltaRadiatedEnthalpy[0],
            0.0
        );
    }
}
