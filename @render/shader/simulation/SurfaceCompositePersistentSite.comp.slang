// Reprojecting a persistent site and recording the resulting boundary transfer share one destination sample (#113). (288 lines)
#include "simulation/math/AccurateSinc.slang"
#include "simulation/material/GpuMaterialParameters.slang"
#include "simulation/material/PhaseEquilibrium.slang"
#include "simulation/material/PhaseMaterialIdentity.slang"
#include "simulation/radiation/RadiativeBudgetArithmetic.slang"
#include "simulation/math/DoubleSingleProductPlusResidual.slang"
#include "simulation/surface/planetPatch/EvaluateAuthoritativeBaseSurface.slang"
#include "simulation/surface/planetPatch/SamplePlanetDelaunayPatch.slang"
#include "simulation/SurfaceThermalDepth.slang"
#include "simulation/SurfaceCellState.slang"
#include "simulation/SurfaceDomainLedgerCommon.slang"

struct SurfaceCompositeSiteUniforms {
    float4 domainSpacingsMeters;
    float4 domainReferenceDepthsMeters;
    float4 activeRemainderEastMeters;
    float4 activeRemainderNorthMeters;
    float4 siteCenterActiveEastNorthUpAndRadiusMeters;
    float4 activeToSiteRowEastAndPlanetRadius;
    float4 activeToSiteRowNorthAndDomainMask;
    float4 activeToSiteRowUpAndUnused;
};

#ifdef DERIVEAN_DXIL
ConstantBuffer<SurfaceCompositeSiteUniforms> uniforms : register(b0, space2);
StructuredBuffer<SurfaceCellState> sourceSiteStates : register(t0, space0);
StructuredBuffer<GpuMaterialParameters> materialTable : register(t1, space0);
RWStructuredBuffer<SurfaceCellState> activeSurfaceStates : register(u0, space1);
RWStructuredBuffer<float4> groupFluxScratch : register(u1, space1);
#else
ConstantBuffer<SurfaceCompositeSiteUniforms> uniforms;
StructuredBuffer<SurfaceCellState> sourceSiteStates;
StructuredBuffer<GpuMaterialParameters> materialTable;
RWStructuredBuffer<SurfaceCellState> activeSurfaceStates;
RWStructuredBuffer<float4> groupFluxScratch;
#endif

static const uint kDomainDimension = 512u;
static const uint kCellsPerDomain = 512u * 512u;
static const uint kGroupsPerDomain = 64u * 64u;

groupshared float sharedDeltaVolume[64];
groupshared float sharedDeltaEnthalpy[64];

uint computeClampedCellIndex(uint domainIndex, int eastIndex, int northIndex) {
    const uint clampedEast = uint(clamp(eastIndex, 0, 511));
    const uint clampedNorth = uint(clamp(northIndex, 0, 511));
    return domainIndex * kCellsPerDomain + clampedNorth * kDomainDimension + clampedEast;
}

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

    float cellDeltaVolume = 0.0;
    float cellDeltaEnthalpy = 0.0;

    const uint domainMask = uint(uniforms.activeToSiteRowNorthAndDomainMask.w + 0.5);
    const float compositeRadiusMeters = max(uniforms.siteCenterActiveEastNorthUpAndRadiusMeters.w, 0.0);
    if (((domainMask & (1u << domainIndex)) != 0u) && compositeRadiusMeters > 0.0) {
        const float cellSpacing = uniforms.domainSpacingsMeters[domainIndex];
        const float halfSpanMeters = 256.0 * cellSpacing;
        const float localEastMeters =
            (float(eastIndex) + 0.5) * cellSpacing - halfSpanMeters - uniforms.activeRemainderEastMeters[domainIndex];
        const float localNorthMeters =
            (float(northIndex) + 0.5) * cellSpacing - halfSpanMeters - uniforms.activeRemainderNorthMeters[domainIndex];
        const float planetRadiusMeters = max(uniforms.activeToSiteRowEastAndPlanetRadius.w, 1.0);

        const float distanceMeters = sqrt(localEastMeters * localEastMeters + localNorthMeters * localNorthMeters);
        const float angularDistanceRadians = distanceMeters / planetRadiusMeters;
        const float sincValue = computeAccurateSincGpu(angularDistanceRadians);
        const float halfAngleRadians = 0.5 * angularDistanceRadians;
        const float halfSine = halfAngleRadians * computeAccurateSincGpu(halfAngleRadians);
        const float3 activeUnitEastNorthUp = float3(
            (localEastMeters / planetRadiusMeters) * sincValue,
            (localNorthMeters / planetRadiusMeters) * sincValue,
            1.0 - 2.0 * halfSine * halfSine
        );

        const float chordLength =
            length(activeUnitEastNorthUp - uniforms.siteCenterActiveEastNorthUpAndRadiusMeters.xyz);
        const float sphereDistanceMeters =
            2.0 * planetRadiusMeters * asin(clamp(0.5 * chordLength, 0.0, 1.0));

        const float domainCompositeRadiusMeters = compositeRadiusMeters + 2.0 * cellSpacing;
        if (sphereDistanceMeters <= domainCompositeRadiusMeters) {
            const float3 rowEast = uniforms.activeToSiteRowEastAndPlanetRadius.xyz;
            const float3 rowNorth = uniforms.activeToSiteRowNorthAndDomainMask.xyz;
            const float3 rowUp = uniforms.activeToSiteRowUpAndUnused.xyz;
            const float3 siteUnitEastNorthUp = float3(
                dot(rowEast, activeUnitEastNorthUp),
                dot(rowNorth, activeUnitEastNorthUp),
                dot(rowUp, activeUnitEastNorthUp)
            );
            const float siteSineTheta = length(siteUnitEastNorthUp.xy);
            const float siteTheta = atan2(siteSineTheta, siteUnitEastNorthUp.z);
            const float inverseSinc = (siteSineTheta > 1.0e-6) ? (siteTheta / siteSineTheta) : 1.0;
            const float siteEastMeters = siteUnitEastNorthUp.x * planetRadiusMeters * inverseSinc;
            const float siteNorthMeters = siteUnitEastNorthUp.y * planetRadiusMeters * inverseSinc;

            const float continuousSourceEast = (siteEastMeters + halfSpanMeters) / cellSpacing - 0.5;
            const float continuousSourceNorth = (siteNorthMeters + halfSpanMeters) / cellSpacing - 0.5;
            if (continuousSourceEast >= 0.0 && continuousSourceEast <= 511.0 &&
                continuousSourceNorth >= 0.0 && continuousSourceNorth <= 511.0) {
                const int baseEast = int(floor(continuousSourceEast));
                const int baseNorth = int(floor(continuousSourceNorth));
                const float weightEast = continuousSourceEast - float(baseEast);
                const float weightNorth = continuousSourceNorth - float(baseNorth);

                const SurfaceCellState sampleSouthWest =
                    sourceSiteStates[computeClampedCellIndex(domainIndex, baseEast, baseNorth)];
                const SurfaceCellState sampleSouthEast =
                    sourceSiteStates[computeClampedCellIndex(domainIndex, baseEast + 1, baseNorth)];
                const SurfaceCellState sampleNorthWest =
                    sourceSiteStates[computeClampedCellIndex(domainIndex, baseEast, baseNorth + 1)];
                const SurfaceCellState sampleNorthEast =
                    sourceSiteStates[computeClampedCellIndex(domainIndex, baseEast + 1, baseNorth + 1)];

                const float weightSouthWest = (1.0 - weightEast) * (1.0 - weightNorth);
                const float weightSouthEast = weightEast * (1.0 - weightNorth);
                const float weightNorthWest = (1.0 - weightEast) * weightNorth;
                const float weightNorthEast = weightEast * weightNorth;

                const float4 weightedDepths = float4(
                    weightSouthWest * sampleSouthWest.depthMomentumTemperature.x,
                    weightSouthEast * sampleSouthEast.depthMomentumTemperature.x,
                    weightNorthWest * sampleNorthWest.depthMomentumTemperature.x,
                    weightNorthEast * sampleNorthEast.depthMomentumTemperature.x
                );
                const float depthMeters = max(0.0, weightedDepths.x + weightedDepths.y + weightedDepths.z + weightedDepths.w);
                const float siteMomentumEast =
                    weightSouthWest * sampleSouthWest.depthMomentumTemperature.y +
                    weightSouthEast * sampleSouthEast.depthMomentumTemperature.y +
                    weightNorthWest * sampleNorthWest.depthMomentumTemperature.y +
                    weightNorthEast * sampleNorthEast.depthMomentumTemperature.y;
                const float siteMomentumNorth =
                    weightSouthWest * sampleSouthWest.depthMomentumTemperature.z +
                    weightSouthEast * sampleSouthEast.depthMomentumTemperature.z +
                    weightNorthWest * sampleNorthWest.depthMomentumTemperature.z +
                    weightNorthEast * sampleNorthEast.depthMomentumTemperature.z;
                // Rotate canonical-site tangent momentum back into active anchor East-North-Up frame via R^T.
                const float activeMomentumEast = rowEast.x * siteMomentumEast + rowNorth.x * siteMomentumNorth;
                const float activeMomentumNorth = rowEast.y * siteMomentumEast + rowNorth.y * siteMomentumNorth;

                const float bedrockMeters =
                    weightSouthWest * sampleSouthWest.substrateAndMaterial.x +
                    weightSouthEast * sampleSouthEast.substrateAndMaterial.x +
                    weightNorthWest * sampleNorthWest.substrateAndMaterial.x +
                    weightNorthEast * sampleNorthEast.substrateAndMaterial.x;
                const float thermalColumnDepth = interpolateSurfaceThermalColumnDepthMeters(
                    float4(
                        sampleSouthWest.precisionAndThermodynamics.w, sampleSouthEast.precisionAndThermodynamics.w,
                        sampleNorthWest.precisionAndThermodynamics.w, sampleNorthEast.precisionAndThermodynamics.w
                    ),
                    float4(weightSouthWest, weightSouthEast, weightNorthWest, weightNorthEast)
                );

                const SurfaceCellState nearestSample =
                    (weightNorth < 0.5)
                        ? ((weightEast < 0.5) ? sampleSouthWest : sampleSouthEast)
                        : ((weightEast < 0.5) ? sampleNorthWest : sampleNorthEast);
                // Dry columns retain substrate metadata and have no fluid enthalpy or momentum.
                float equilibratedTemperature = nearestSample.depthMomentumTemperature.w;
                float equilibratedSolidFraction = nearestSample.enthalpyAndRates.w;
                float equilibratedMaterialIndex = nearestSample.substrateAndMaterial.y;
                float thermodynamicMaterialIndex = nearestSample.precisionAndThermodynamics.z;
                float resolvedEnthalpyHigh = 0.0;
                float resolvedEnthalpyLow = 0.0;
                bool isRheologicallyLocked = true;
                if (depthMeters > 0.0) {
                    SurfaceCellState materialSample = nearestSample;
                    if (nearestSample.depthMomentumTemperature.x <= 0.0) {
                        // Use the largest contributing wet column when interpolation reaches over a dry substrate.
                        const float southDepth = max(weightedDepths.x, weightedDepths.y);
                        const float northDepth = max(weightedDepths.z, weightedDepths.w);
                        materialSample = southDepth >= northDepth
                            ? (weightedDepths.x >= weightedDepths.y ? sampleSouthWest : sampleSouthEast)
                            : (weightedDepths.z >= weightedDepths.w ? sampleNorthWest : sampleNorthEast);
                    }
                    const SurfaceCellState referenceSample =
                        sampleSouthWest.depthMomentumTemperature.x > 0.0 ? sampleSouthWest : materialSample;
                    const float baseTheta = referenceSample.enthalpyAndRates.x / referenceSample.depthMomentumTemperature.x;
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
                    const float residualEnthalpy =
                        weightSouthWest * residualEnthalpySouthWest + weightSouthEast * residualEnthalpySouthEast +
                        weightNorthWest * residualEnthalpyNorthWest + weightNorthEast * residualEnthalpyNorthEast;
                    const float specificEnthalpy = baseTheta + residualEnthalpy / depthMeters;
                    const uint sourceMaterialIndex = min(uint(materialSample.substrateAndMaterial.y + 0.5), 127u);
                    const uint parentMaterialIndex = resolveStoredThermodynamicMaterialIndex(
                        materialSample.precisionAndThermodynamics.z, sourceMaterialIndex, materialTable
                    );
                    uint equilibratedPhaseMaterialIndex;
                    equilibratePhaseFromEnthalpy(
                        specificEnthalpy, materialTable[parentMaterialIndex], parentMaterialIndex, equilibratedTemperature,
                        equilibratedSolidFraction, equilibratedPhaseMaterialIndex, isRheologicallyLocked
                    );
                    equilibratedMaterialIndex = float(preserveDifferentiatedSolidMaterialIndex(
                        sourceMaterialIndex, materialSample.enthalpyAndRates.w, equilibratedPhaseMaterialIndex, isRheologicallyLocked, materialTable
                    ));
                    thermodynamicMaterialIndex = float(parentMaterialIndex);
                    computeDoubleSingleProductPlusResidual(
                        depthMeters, baseTheta, residualEnthalpy, resolvedEnthalpyHigh, resolvedEnthalpyLow
                    );
                }

                const uint destinationIndex = domainIndex * kCellsPerDomain + northIndex * kDomainDimension + eastIndex;
                const SurfaceCellState previousState = activeSurfaceStates[destinationIndex];
                // Keep the destination's thermal history. The composite's energy change enters the boundary ledger.
                SurfaceCellState compositedState = previousState;
                compositedState.depthMomentumTemperature = float4(
                    depthMeters,
                    isRheologicallyLocked ? 0.0 : activeMomentumEast,
                    isRheologicallyLocked ? 0.0 : activeMomentumNorth,
                    equilibratedTemperature
                );
                compositedState.enthalpyAndRates = float4(
                    resolvedEnthalpyHigh,
                    0.0,
                    0.0,
                    equilibratedSolidFraction
                );
                compositedState.substrateAndMaterial = float4(
                    bedrockMeters,
                    equilibratedMaterialIndex,
                    nearestSample.substrateAndMaterial.z,
                    previousState.substrateAndMaterial.w
                );
                compositedState.precisionAndThermodynamics = float4(
                    resolvedEnthalpyLow,
                    previousState.precisionAndThermodynamics.y,
                    thermodynamicMaterialIndex,
                    thermalColumnDepth
                );
                activeSurfaceStates[destinationIndex] = compositedState;

                const float cellArea = cellSpacing * cellSpacing;
                cellDeltaVolume = (depthMeters - previousState.depthMomentumTemperature.x) * cellArea;
                cellDeltaEnthalpy = differenceOfSurfaceLedgerPairs(
                    float2(resolvedEnthalpyHigh, resolvedEnthalpyLow),
                    float2(previousState.enthalpyAndRates.x, previousState.precisionAndThermodynamics.x)
                ) * cellArea;
            }
        }
    }

    sharedDeltaVolume[groupIndex] = cellDeltaVolume;
    sharedDeltaEnthalpy[groupIndex] = cellDeltaEnthalpy;
    GroupMemoryBarrierWithGroupSync();

    for (uint stride = 32u; stride > 0u; stride >>= 1u) {
        if (groupIndex < stride) {
            sharedDeltaVolume[groupIndex] += sharedDeltaVolume[groupIndex + stride];
            sharedDeltaEnthalpy[groupIndex] += sharedDeltaEnthalpy[groupIndex + stride];
        }
        GroupMemoryBarrierWithGroupSync();
    }

    if (groupIndex == 0u) {
        const uint scratchSlot = domainIndex * kGroupsPerDomain + groupIdentifier.y * 64u + groupIdentifier.x;
        groupFluxScratch[scratchSlot] = float4(sharedDeltaVolume[0], sharedDeltaEnthalpy[0], 0.0, 0.0);
    }
}
