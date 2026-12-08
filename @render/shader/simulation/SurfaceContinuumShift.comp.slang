// A domain shift chooses authoritative retained, parent or base terrain state and records its transfer in one destination pass (#113). (658 lines)
#include "simulation/material/GpuMaterialParameters.slang"
#include "simulation/material/PhaseEquilibrium.slang"
#include "simulation/material/PhaseMaterialIdentity.slang"
#include "simulation/material/SpecificEnthalpy.slang"
#include "simulation/radiation/RadiativeBudgetArithmetic.slang"
#include "simulation/math/DoubleSingleProductPlusResidual.slang"
#include "simulation/surface/planetPatch/AuthoritativeBaseSurfaceSample.slang"
#include "simulation/surface/planetPatch/EvaluateAuthoritativeBaseSurface.slang"
#include "simulation/surface/planetPatch/PlanetDelaunayTriangle.slang"
#include "simulation/surface/planetPatch/SamplePlanetDelaunayPatch.slang"
#include "simulation/surface/planetPatch/SphereAnchoredCrustRelief.slang"
#include "simulation/surface/planetPatch/SurfaceDelaunaySample.slang"
#include "simulation/SurfaceThermalDepth.slang"
#include "simulation/SurfaceCellState.slang"
#include "simulation/SurfaceDomainLedgerCommon.slang"

struct ShiftUniforms {
    int4 shiftColumnsEastPerDomain;
    int4 shiftColumnsNorthPerDomain;
    float4 domainSpacingsMeters;
    float4 domainReferenceDepthsMeters;
    float4 preShiftRemainderEastMeters;
    float4 preShiftRemainderNorthMeters;
    float4 planetFallbackState;          // x = depthAnomalyMeters, y = temperatureKelvin, z = gpuMaterialIndex, w = bedrockMeters
    float4 planetFallbackThermodynamics; // x = specificEnthalpyHigh, y = solidFraction, z = thermodynamicMaterialIndex, w = thermalColumnDepthMeters
    float4 planetFallbackPrecision;      // x = specificEnthalpyLow (#86), y = fallbackFloorSpecificEnthalpy (#113), zw = reserved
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
groupshared float2 sharedDeltaEnthalpy[64];
groupshared float2 sharedDeltaRadiatedEnthalpy[64];
groupshared float2 sharedDeltaGeothermalEnthalpy[64];

uint computeFlatIndexClamped(uint domainIndex, int eastIndex, int northIndex) {
    const uint clampedEast = uint(clamp(eastIndex, 0, 511));
    const uint clampedNorth = uint(clamp(northIndex, 0, 511));
    return domainIndex * kCellsPerDomain + clampedNorth * kDomainDimension + clampedEast;
}

// Evaluates the exact sphere-anchored volcanic crust relief [m] via SphereAnchoredCrustRelief.slang (#108, #112).
float evaluateGlobalCrustRelief(float localEastMeters, float localNorthMeters, float planetRadiusMeters) {
    return evaluateGlobalCrustReliefCommon(
        localEastMeters,
        localNorthMeters,
        planetRadiusMeters,
        uniforms.crustReliefWaveVectorAndPhase,
        uniforms.crustReliefAmplitudes03,
        uniforms.crustReliefAmplitudes47
    );
}

// Samples local planetary chemical crust maturity [0..1] from the shared Delaunay spatial patch (#95, #112).
float samplePatchCrustMaturityScale(
    float localEastMeters,
    float localNorthMeters,
    float planetRadiusMeters,
    uint triangleCount
) {
    if (triangleCount == 0u) {
        return 0.0;
    }
    const SurfaceDelaunaySample patchSample = samplePlanetDelaunayPatchCommon(
        planetPatchTriangles, triangleCount, localEastMeters, localNorthMeters, planetRadiusMeters
    );
    if (!patchSample.differentiationActive) {
        return 0.0;
    }
    return clamp(patchSample.chemicalCrustMeters / 200.0, 0.0, 1.0);
}

// Physical coordinate-preserving domain shift:
// - Preserves exact bit-identical overlap where source coordinates lie inside [0..511]^2.
// - Never wraps departing cells onto disjoint coordinates; newly exposed cells sample the finest
//   covering parent domain at their true physical coordinates (or the exact local Delaunay planet
//   triangulation at Domain 3's edge, #107).
// - Records workgroup totals for boundary volume, enthalpy, radiative and geothermal transfers.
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
        resolvedState.cumulativeGeothermalDepthEnthalpy = float2(0.0);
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

                const float weightedDepthSouthWest = weightSouthWest * sampleSouthWest.depthMomentumTemperature.x;
                const float weightedDepthSouthEast = weightSouthEast * sampleSouthEast.depthMomentumTemperature.x;
                const float weightedDepthNorthWest = weightNorthWest * sampleNorthWest.depthMomentumTemperature.x;
                const float weightedDepthNorthEast = weightNorthEast * sampleNorthEast.depthMomentumTemperature.x;
                const float parentDepth =
                    weightedDepthSouthWest + weightedDepthSouthEast + weightedDepthNorthWest + weightedDepthNorthEast;
                const bool parentColumnIsDry = parentDepth <= 0.0;

                const SurfaceCellState nearestParentSample =
                    (weightNorth < 0.5)
                        ? ((weightEast < 0.5) ? sampleSouthWest : sampleSouthEast)
                        : ((weightEast < 0.5) ? sampleNorthWest : sampleNorthEast);
                const uint nearestParentMaterialIndex = clamp(uint(nearestParentSample.substrateAndMaterial.y + 0.5), 0u, 127u);
                const uint thermodynamicMaterialIndex = resolveStoredThermodynamicMaterialIndex(
                    nearestParentSample.precisionAndThermodynamics.z, nearestParentMaterialIndex, materialTable
                );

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

                const uint patchTriangleCountForParent = uint(uniforms.planetPatchParameters.x + 0.5);
                const uint planetThermodynamicMaterialIndex = clamp(uint(uniforms.planetFallbackThermodynamics.z + 0.5), 0u, 127u);
                const bool parentMatchesPlanetThermodynamics = thermodynamicMaterialIndex == planetThermodynamicMaterialIndex;

                float baseTheta = 0.0;
                float parentResidualTheta = 0.0;
                float resolvedBedrockMeters = 0.0;
                float resolvedThermalColumnDepth = 0.0;
                float drySubstrateTemperatureKelvin = nearestParentSample.depthMomentumTemperature.w;
                float drySubstrateSolidFraction = nearestParentSample.enthalpyAndRates.w;
                uint drySubstrateMaterialIndex = nearestParentMaterialIndex;
                bool parentHasCustomSolidMaterial = false;
                bool hasRouteIndependentChildBase = false;
                uint childPlanetMaterialIndex = planetThermodynamicMaterialIndex;

                if (patchTriangleCountForParent > 0u) {
                    // Full differential parent inheritance (#108, #113): subtract exact sphere-intrinsic base
                    // terrain (Delaunay elevation, 48-bit enthalpy, thermal depth, and crust relief) at all 4
                    // parent corners, bilinearly inherit only true local anomalies, and reconstruct the child
                    // base at exact physical coordinates so routes with different anchor rotations agree.
                    const GpuMaterialParameters planetThermodynamicMaterial = materialTable[planetThermodynamicMaterialIndex];
                    const float planetMaterialFloor = computeMinimumSpecificEnthalpyEquivalentKelvin(planetThermodynamicMaterial);
                    const float planetEffectiveFloor =
                        (uniforms.planetFallbackPrecision.y > 0.0)
                            ? min(planetMaterialFloor, uniforms.planetFallbackPrecision.y)
                            : planetMaterialFloor;
                    const float planetMaximumEnthalpy = computeMaximumSpecificEnthalpyEquivalentKelvin(planetThermodynamicMaterial);

                    const AuthoritativeBaseSurfaceSample childBase = evaluateAuthoritativeBaseSurfaceSampleCommon(
                        planetPatchTriangles, patchTriangleCountForParent, newEastMeters, newNorthMeters, planetRadius,
                        materialTable, planetThermodynamicMaterial, planetThermodynamicMaterialIndex, planetEffectiveFloor, planetMaximumEnthalpy, true,
                        uniforms.crustReliefWaveVectorAndPhase, uniforms.crustReliefAmplitudes03, uniforms.crustReliefAmplitudes47,
                        0xFFFFFFFFu
                    );
                    childPlanetMaterialIndex = childBase.delaunaySample.selectedMaterialIndex;
                    const AuthoritativeBaseSurfaceSample parentBaseSouthWest = evaluateAuthoritativeBaseSurfaceSampleCommon(
                        planetPatchTriangles, patchTriangleCountForParent, parentNewEast0, parentNewNorth0, planetRadius,
                        materialTable, planetThermodynamicMaterial, planetThermodynamicMaterialIndex, planetEffectiveFloor, planetMaximumEnthalpy, true,
                        uniforms.crustReliefWaveVectorAndPhase, uniforms.crustReliefAmplitudes03, uniforms.crustReliefAmplitudes47,
                        childBase.matchedTriangleIndex
                    );
                    const AuthoritativeBaseSurfaceSample parentBaseSouthEast = evaluateAuthoritativeBaseSurfaceSampleCommon(
                        planetPatchTriangles, patchTriangleCountForParent, parentNewEast1, parentNewNorth0, planetRadius,
                        materialTable, planetThermodynamicMaterial, planetThermodynamicMaterialIndex, planetEffectiveFloor, planetMaximumEnthalpy, true,
                        uniforms.crustReliefWaveVectorAndPhase, uniforms.crustReliefAmplitudes03, uniforms.crustReliefAmplitudes47,
                        childBase.matchedTriangleIndex
                    );
                    const AuthoritativeBaseSurfaceSample parentBaseNorthWest = evaluateAuthoritativeBaseSurfaceSampleCommon(
                        planetPatchTriangles, patchTriangleCountForParent, parentNewEast0, parentNewNorth1, planetRadius,
                        materialTable, planetThermodynamicMaterial, planetThermodynamicMaterialIndex, planetEffectiveFloor, planetMaximumEnthalpy, true,
                        uniforms.crustReliefWaveVectorAndPhase, uniforms.crustReliefAmplitudes03, uniforms.crustReliefAmplitudes47,
                        childBase.matchedTriangleIndex
                    );
                    const AuthoritativeBaseSurfaceSample parentBaseNorthEast = evaluateAuthoritativeBaseSurfaceSampleCommon(
                        planetPatchTriangles, patchTriangleCountForParent, parentNewEast1, parentNewNorth1, planetRadius,
                        materialTable, planetThermodynamicMaterial, planetThermodynamicMaterialIndex, planetEffectiveFloor, planetMaximumEnthalpy, true,
                        uniforms.crustReliefWaveVectorAndPhase, uniforms.crustReliefAmplitudes03, uniforms.crustReliefAmplitudes47,
                        childBase.matchedTriangleIndex
                    );

                    const float parentBedrockAnomaly =
                        weightSouthWest * (sampleSouthWest.substrateAndMaterial.x - parentBaseSouthWest.bedrockElevationMeters) +
                        weightSouthEast * (sampleSouthEast.substrateAndMaterial.x - parentBaseSouthEast.bedrockElevationMeters) +
                        weightNorthWest * (sampleNorthWest.substrateAndMaterial.x - parentBaseNorthWest.bedrockElevationMeters) +
                        weightNorthEast * (sampleNorthEast.substrateAndMaterial.x - parentBaseNorthEast.bedrockElevationMeters);
                    resolvedBedrockMeters = childBase.bedrockElevationMeters + parentBedrockAnomaly;

                    const float4 parentThermalDepthMeters = float4(
                        sampleSouthWest.precisionAndThermodynamics.w, sampleSouthEast.precisionAndThermodynamics.w,
                        sampleNorthWest.precisionAndThermodynamics.w, sampleNorthEast.precisionAndThermodynamics.w
                    );
                    const float4 parentBaseThermalDepthMeters = float4(
                        parentBaseSouthWest.thermalColumnDepthMeters, parentBaseSouthEast.thermalColumnDepthMeters,
                        parentBaseNorthWest.thermalColumnDepthMeters, parentBaseNorthEast.thermalColumnDepthMeters
                    );
                    const float4 parentThermalDepthAnomalies = float4(
                        parentThermalDepthMeters.x >= 0.0 ? parentThermalDepthMeters.x - parentBaseThermalDepthMeters.x : 0.0,
                        parentThermalDepthMeters.y >= 0.0 ? parentThermalDepthMeters.y - parentBaseThermalDepthMeters.y : 0.0,
                        parentThermalDepthMeters.z >= 0.0 ? parentThermalDepthMeters.z - parentBaseThermalDepthMeters.z : 0.0,
                        parentThermalDepthMeters.w >= 0.0 ? parentThermalDepthMeters.w - parentBaseThermalDepthMeters.w : 0.0
                    );
                    const float parentThermalDepthAnomaly = dot(
                        float4(weightSouthWest, weightSouthEast, weightNorthWest, weightNorthEast),
                        parentThermalDepthAnomalies
                    );
                    resolvedThermalColumnDepth = max(childBase.thermalColumnDepthMeters + parentThermalDepthAnomaly, 0.0);

                    const AuthoritativeBaseSurfaceSample nearestParentBase =
                        (weightNorth < 0.5)
                            ? ((weightEast < 0.5) ? parentBaseSouthWest : parentBaseSouthEast)
                            : ((weightEast < 0.5) ? parentBaseNorthWest : parentBaseNorthEast);
                    parentHasCustomSolidMaterial =
                        (nearestParentMaterialIndex != nearestParentBase.materialIndex) &&
                        (nearestParentSample.enthalpyAndRates.w >= kRheologicalLockupSolidFraction) &&
                        isRetainableSolidMaterialIndex(nearestParentMaterialIndex, materialTable);
                    hasRouteIndependentChildBase = true;

                    if (parentColumnIsDry && parentMatchesPlanetThermodynamics) {
                        // There is no mobile enthalpy anomaly. Keep the exact destination base
                        // phase and lithology from the existing patch rule, including solid edits.
                        drySubstrateTemperatureKelvin = childBase.temperatureKelvin;
                        drySubstrateSolidFraction = childBase.solidFraction;
                        drySubstrateMaterialIndex = parentHasCustomSolidMaterial && childBase.isRheologicallyLocked &&
                            isRetainableSolidMaterialIndex(childBase.materialIndex, materialTable)
                            ? nearestParentMaterialIndex
                            : childBase.materialIndex;
                    } else if (parentMatchesPlanetThermodynamics) {
                        baseTheta = childBase.baseTheta;

                        // Conservative depth-weighted 48-bit column-enthalpy anomaly (#78, #86, #113):
                        // evaluate each corner against its own sphere-intrinsic base directly and combine
                        // the sub-ULP residuals before computeDoubleSingleProductResidual so fast-math
                        // backends (Metal / DXIL) cannot cancel baseTheta and swallow H_lo into H_hi.
                        const float parentAnomalyEnthalpySouthWest = computeDoubleSingleProductResidual(
                            sampleSouthWest.enthalpyAndRates.x,
                            sampleSouthWest.precisionAndThermodynamics.x -
                                sampleSouthWest.depthMomentumTemperature.x * parentBaseSouthWest.residualTheta,
                            sampleSouthWest.depthMomentumTemperature.x,
                            parentBaseSouthWest.baseTheta
                        );
                        const float parentAnomalyEnthalpySouthEast = computeDoubleSingleProductResidual(
                            sampleSouthEast.enthalpyAndRates.x,
                            sampleSouthEast.precisionAndThermodynamics.x -
                                sampleSouthEast.depthMomentumTemperature.x * parentBaseSouthEast.residualTheta,
                            sampleSouthEast.depthMomentumTemperature.x,
                            parentBaseSouthEast.baseTheta
                        );
                        const float parentAnomalyEnthalpyNorthWest = computeDoubleSingleProductResidual(
                            sampleNorthWest.enthalpyAndRates.x,
                            sampleNorthWest.precisionAndThermodynamics.x -
                                sampleNorthWest.depthMomentumTemperature.x * parentBaseNorthWest.residualTheta,
                            sampleNorthWest.depthMomentumTemperature.x,
                            parentBaseNorthWest.baseTheta
                        );
                        const float parentAnomalyEnthalpyNorthEast = computeDoubleSingleProductResidual(
                            sampleNorthEast.enthalpyAndRates.x,
                            sampleNorthEast.precisionAndThermodynamics.x -
                                sampleNorthEast.depthMomentumTemperature.x * parentBaseNorthEast.residualTheta,
                            sampleNorthEast.depthMomentumTemperature.x,
                            parentBaseNorthEast.baseTheta
                        );

                        const float parentEnthalpyAnomaly =
                            (weightSouthWest * parentAnomalyEnthalpySouthWest +
                             weightSouthEast * parentAnomalyEnthalpySouthEast +
                             weightNorthWest * parentAnomalyEnthalpyNorthWest +
                             weightNorthEast * parentAnomalyEnthalpyNorthEast) / parentDepth;
                        parentResidualTheta = childBase.residualTheta + parentEnthalpyAnomaly;
                    }
                } else {
                    resolvedBedrockMeters =
                        weightSouthWest * sampleSouthWest.substrateAndMaterial.x +
                        weightSouthEast * sampleSouthEast.substrateAndMaterial.x +
                        weightNorthWest * sampleNorthWest.substrateAndMaterial.x +
                        weightNorthEast * sampleNorthEast.substrateAndMaterial.x;
                    resolvedThermalColumnDepth = interpolateSurfaceThermalColumnDepthMeters(
                        float4(
                            sampleSouthWest.precisionAndThermodynamics.w, sampleSouthEast.precisionAndThermodynamics.w,
                            sampleNorthWest.precisionAndThermodynamics.w, sampleNorthEast.precisionAndThermodynamics.w
                        ),
                        float4(weightSouthWest, weightSouthEast, weightNorthWest, weightNorthEast)
                    );
                }

                if (parentColumnIsDry) {
                    // Reference depths increase outward, so a dry parent also yields a dry child.
                    // Mobile enthalpy is zero regardless of the substrate's temperature or phase.
                    resolvedState.depthMomentumTemperature =
                        float4(0.0, 0.0, 0.0, drySubstrateTemperatureKelvin);
                    resolvedState.enthalpyAndRates = float4(0.0, 0.0, 0.0, drySubstrateSolidFraction);
                    resolvedState.substrateAndMaterial = float4(
                        resolvedBedrockMeters, float(drySubstrateMaterialIndex), nearestParentSample.substrateAndMaterial.z, 0.0
                    );
                    resolvedState.precisionAndThermodynamics =
                        float4(0.0, 0.0, float(thermodynamicMaterialIndex), resolvedThermalColumnDepth);
                    sampledFromParentDomain = true;
                    break;
                }

                if (!hasRouteIndependentChildBase || !parentMatchesPlanetThermodynamics) {
                    // Center the split enthalpy on a contributing wet column so the residuals
                    // retain their precision even when the southwest corner is dry.
                    const float largestWetContribution = max(max(weightedDepthSouthWest, weightedDepthSouthEast),
                        max(weightedDepthNorthWest, weightedDepthNorthEast));
                    const SurfaceCellState referenceSample = weightedDepthSouthWest == largestWetContribution
                        ? sampleSouthWest
                        : (weightedDepthSouthEast == largestWetContribution ? sampleSouthEast
                        : (weightedDepthNorthWest == largestWetContribution ? sampleNorthWest : sampleNorthEast));
                    baseTheta = referenceSample.enthalpyAndRates.x / referenceSample.depthMomentumTemperature.x;
                    const float residualEnthalpySouthWest = computeDoubleSingleProductResidual(
                        sampleSouthWest.enthalpyAndRates.x, sampleSouthWest.precisionAndThermodynamics.x,
                        sampleSouthWest.depthMomentumTemperature.x, baseTheta
                    );
                    const float residualEnthalpySouthEast = computeDoubleSingleProductResidual(
                        sampleSouthEast.enthalpyAndRates.x, sampleSouthEast.precisionAndThermodynamics.x,
                        sampleSouthEast.depthMomentumTemperature.x, baseTheta
                    );
                    const float residualEnthalpyNorthWest = computeDoubleSingleProductResidual(
                        sampleNorthWest.enthalpyAndRates.x, sampleNorthWest.precisionAndThermodynamics.x,
                        sampleNorthWest.depthMomentumTemperature.x, baseTheta
                    );
                    const float residualEnthalpyNorthEast = computeDoubleSingleProductResidual(
                        sampleNorthEast.enthalpyAndRates.x, sampleNorthEast.precisionAndThermodynamics.x,
                        sampleNorthEast.depthMomentumTemperature.x, baseTheta
                    );
                    parentResidualTheta =
                        (weightSouthWest * residualEnthalpySouthWest +
                         weightSouthEast * residualEnthalpySouthEast +
                         weightNorthWest * residualEnthalpyNorthWest +
                         weightNorthEast * residualEnthalpyNorthEast) / parentDepth;
                }

                const GpuMaterialParameters thermodynamicMaterial = materialTable[thermodynamicMaterialIndex];
                const float materialMinimumEnthalpy = computeMinimumSpecificEnthalpyEquivalentKelvin(thermodynamicMaterial);
                const float effectiveFloorEnthalpy =
                    (uniforms.planetFallbackPrecision.y > 0.0)
                        ? min(materialMinimumEnthalpy, uniforms.planetFallbackPrecision.y)
                        : materialMinimumEnthalpy;
                const float maximumEnthalpy = computeMaximumSpecificEnthalpyEquivalentKelvin(thermodynamicMaterial);
                const float parentSpecificEnthalpy = baseTheta + parentResidualTheta;
                const float clampedSpecificEnthalpy = clamp(parentSpecificEnthalpy, effectiveFloorEnthalpy, maximumEnthalpy);
                const bool wasClamped =
                    (parentSpecificEnthalpy < effectiveFloorEnthalpy) || (parentSpecificEnthalpy > maximumEnthalpy);

                float equilibratedTemperature = 0.0;
                float equilibratedSolidFraction = 0.0;
                uint equilibratedMaterialIndex = nearestParentMaterialIndex;
                bool isRheologicallyLocked = false;
                equilibratePhaseFromEnthalpy(
                    clampedSpecificEnthalpy,
                    thermodynamicMaterial,
                    thermodynamicMaterialIndex,
                    equilibratedTemperature,
                    equilibratedSolidFraction,
                    equilibratedMaterialIndex,
                    isRheologicallyLocked
                );
                if (hasRouteIndependentChildBase) {
                    if (parentHasCustomSolidMaterial && isRheologicallyLocked &&
                        isRetainableSolidMaterialIndex(equilibratedMaterialIndex, materialTable)) {
                        equilibratedMaterialIndex = nearestParentMaterialIndex;
                    } else if (parentMatchesPlanetThermodynamics) {
                        equilibratedMaterialIndex = resolvePlanetSurfaceMaterialIndex(
                            childPlanetMaterialIndex, thermodynamicMaterialIndex, equilibratedMaterialIndex,
                            isRheologicallyLocked, materialTable
                        );
                    } else {
                        equilibratedMaterialIndex = preserveDifferentiatedSolidMaterialIndex(
                            nearestParentMaterialIndex,
                            nearestParentSample.enthalpyAndRates.w,
                            equilibratedMaterialIndex,
                            isRheologicallyLocked, materialTable
                        );
                    }
                } else {
                    equilibratedMaterialIndex = preserveDifferentiatedSolidMaterialIndex(
                        nearestParentMaterialIndex,
                        nearestParentSample.enthalpyAndRates.w,
                        equilibratedMaterialIndex,
                        isRheologicallyLocked, materialTable
                    );
                }

                const float parentReferenceDepth = uniforms.domainReferenceDepthsMeters[parentDomain];
                // Transfer the depth anomaly between reference columns and allow the reconstructed column to be dry.
                const float resolvedDepth = max(0.0, targetReferenceDepth + (parentDepth - parentReferenceDepth));
                const float parentVelocityEast =
                    (weightSouthWest * sampleSouthWest.depthMomentumTemperature.y +
                     weightSouthEast * sampleSouthEast.depthMomentumTemperature.y +
                     weightNorthWest * sampleNorthWest.depthMomentumTemperature.y +
                     weightNorthEast * sampleNorthEast.depthMomentumTemperature.y) / parentDepth;
                const float parentVelocityNorth =
                    (weightSouthWest * sampleSouthWest.depthMomentumTemperature.z +
                     weightSouthEast * sampleSouthEast.depthMomentumTemperature.z +
                     weightNorthWest * sampleNorthWest.depthMomentumTemperature.z +
                     weightNorthEast * sampleNorthEast.depthMomentumTemperature.z) / parentDepth;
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
                resolvedState.substrateAndMaterial = float4(
                    resolvedBedrockMeters,
                    float(equilibratedMaterialIndex),
                    nearestParentSample.substrateAndMaterial.z,
                    0.0
                );
                resolvedState.precisionAndThermodynamics = float4(
                    resolvedEnthalpyLow,
                    0.0,
                    float(thermodynamicMaterialIndex),
                    resolvedThermalColumnDepth
                );
                sampledFromParentDomain = true;
                break;
            }
        }

        if (!sampledFromParentDomain) {
            const float fallbackDepth = max(0.0, targetReferenceDepth + uniforms.planetFallbackState.x);
            const uint patchTriangleCount = uint(uniforms.planetPatchParameters.x + 0.5);
            if (patchTriangleCount > 0u) {
                // Evaluate the exact sphere-intrinsic base surface via EvaluateAuthoritativeBaseSurface.slang (#107, #112, #113).
                const uint thermodynamicMaterialIndex = clamp(uint(uniforms.planetFallbackThermodynamics.z + 0.5), 0u, 127u);
                const GpuMaterialParameters thermodynamicMaterial = materialTable[thermodynamicMaterialIndex];
                const float materialMinimumEnthalpy = computeMinimumSpecificEnthalpyEquivalentKelvin(thermodynamicMaterial);
                const float effectiveFloorEnthalpy =
                    (uniforms.planetFallbackPrecision.y > 0.0)
                        ? min(materialMinimumEnthalpy, uniforms.planetFallbackPrecision.y)
                        : materialMinimumEnthalpy;
                const float maximumEnthalpy = computeMaximumSpecificEnthalpyEquivalentKelvin(thermodynamicMaterial);

                const AuthoritativeBaseSurfaceSample baseSample = evaluateAuthoritativeBaseSurfaceSampleCommon(
                    planetPatchTriangles, patchTriangleCount, newEastMeters, newNorthMeters, planetRadius,
                    materialTable, thermodynamicMaterial, thermodynamicMaterialIndex, effectiveFloorEnthalpy, maximumEnthalpy, true,
                    uniforms.crustReliefWaveVectorAndPhase, uniforms.crustReliefAmplitudes03, uniforms.crustReliefAmplitudes47,
                    0xFFFFFFFFu
                );

                float localEnthalpyHigh = 0.0;
                float localEnthalpyLow = 0.0;
                if (baseSample.wasClamped) {
                    computeDoubleSingleProductPlusResidual(
                        fallbackDepth, baseSample.clampedSpecificEnthalpy, 0.0, localEnthalpyHigh, localEnthalpyLow
                    );
                } else {
                    computeDoubleSingleProductPlusResidual(
                        fallbackDepth, baseSample.baseTheta, fallbackDepth * baseSample.residualTheta, localEnthalpyHigh, localEnthalpyLow
                    );
                }

                const float2 localColumnMomentum = computeAuthoritativeBaseSurfaceColumnMomentum(
                    planetPatchTriangles, baseSample, fallbackDepth
                );
                resolvedState.depthMomentumTemperature =
                    float4(fallbackDepth, localColumnMomentum, baseSample.temperatureKelvin);
                resolvedState.enthalpyAndRates = float4(localEnthalpyHigh, 0.0, 0.0, baseSample.solidFraction);
                resolvedState.substrateAndMaterial = float4(
                    baseSample.bedrockElevationMeters,
                    float(baseSample.materialIndex),
                    0.0,
                    0.0
                );
                resolvedState.precisionAndThermodynamics = float4(
                    localEnthalpyLow,
                    0.0,
                    float(thermodynamicMaterialIndex),
                    baseSample.thermalColumnDepthMeters
                );
            } else {
                const float fallbackTemperature = uniforms.planetFallbackState.y;
                const float fallbackSpecificEnthalpyHigh = uniforms.planetFallbackThermodynamics.x;
                const float fallbackSpecificEnthalpyLow = uniforms.planetFallbackPrecision.x;
                const float fallbackSolidFraction = uniforms.planetFallbackThermodynamics.y;
                const float fallbackThermodynamicMaterialIndex = uniforms.planetFallbackThermodynamics.z;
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
                    fallbackThermodynamicMaterialIndex,
                    fallbackThermalColumnDepth
                );
            }
        }
    }

    surfaceStatesOutput[destinationIndex] = resolvedState;

    const float cellSpacing = uniforms.domainSpacingsMeters[domainIndex];
    const float cellArea = cellSpacing * cellSpacing;
    sharedDeltaVolume[groupIndex] = (resolvedState.depthMomentumTemperature.x - previousDestinationState.depthMomentumTemperature.x) * cellArea;
    const float2 previousEnthalpy = float2(
        previousDestinationState.enthalpyAndRates.x, previousDestinationState.precisionAndThermodynamics.x
    );
    const float2 resolvedEnthalpy = float2(
        resolvedState.enthalpyAndRates.x, resolvedState.precisionAndThermodynamics.x
    );
    sharedDeltaEnthalpy[groupIndex] = subtractSurfaceLedgerParts(resolvedEnthalpy, previousEnthalpy) * cellArea;
    sharedDeltaRadiatedEnthalpy[groupIndex] = subtractSurfaceLedgerParts(
        float2(resolvedState.substrateAndMaterial.w, resolvedState.precisionAndThermodynamics.y),
        float2(previousDestinationState.substrateAndMaterial.w, previousDestinationState.precisionAndThermodynamics.y)
    ) * cellArea;
    sharedDeltaGeothermalEnthalpy[groupIndex] = subtractSurfaceLedgerParts(
        resolvedState.cumulativeGeothermalDepthEnthalpy, previousDestinationState.cumulativeGeothermalDepthEnthalpy
    ) * cellArea;
    GroupMemoryBarrierWithGroupSync();

    for (uint stride = 32u; stride > 0u; stride >>= 1u) {
        if (groupIndex < stride) {
            sharedDeltaVolume[groupIndex] += sharedDeltaVolume[groupIndex + stride];
            sharedDeltaEnthalpy[groupIndex] += sharedDeltaEnthalpy[groupIndex + stride];
            sharedDeltaRadiatedEnthalpy[groupIndex] += sharedDeltaRadiatedEnthalpy[groupIndex + stride];
            sharedDeltaGeothermalEnthalpy[groupIndex] += sharedDeltaGeothermalEnthalpy[groupIndex + stride];
        }
        GroupMemoryBarrierWithGroupSync();
    }

    if (groupIndex == 0u) {
        const uint scratchSlot = domainIndex * kGroupsPerDomain + groupIdentifier.y * 64u + groupIdentifier.x;
        groupFluxScratch[scratchSlot] = float4(
            sharedDeltaVolume[0],
            sharedDeltaEnthalpy[0].x,
            sharedDeltaRadiatedEnthalpy[0].x,
            sharedDeltaGeothermalEnthalpy[0].x
        );
        // Keep the trailing column, radiative, and geothermal transfers separate from their leading totals.
        groupFluxScratch[4u * kGroupsPerDomain + scratchSlot] = float4(
            sharedDeltaEnthalpy[0].y,
            sharedDeltaRadiatedEnthalpy[0].y,
            sharedDeltaGeothermalEnthalpy[0].y,
            0.0
        );
    }
}
