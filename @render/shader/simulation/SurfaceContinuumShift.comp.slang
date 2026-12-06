#include "simulation/PhaseEquilibriumCommon.slang"

struct SurfaceCellState {
    float4 depthMomentumTemperature;
    float4 enthalpyAndRates;
    float4 substrateAndMaterial;
    float4 precisionAndThermodynamics;
};

struct ShiftUniforms {
    int4 shiftColumnsEastPerDomain;
    int4 shiftColumnsNorthPerDomain;
    float4 domainSpacingsMeters;
    float4 domainReferenceDepthsMeters;
    float4 preShiftRemainderEastMeters;
    float4 preShiftRemainderNorthMeters;
    float4 planetFallbackState;          // x = depthAnomalyMeters, y = temperatureKelvin, z = gpuMaterialIndex, w = bedrockMeters
    float4 planetFallbackThermodynamics; // x = specificEnthalpyK, y = solidFraction, z = thermoMaterialIndex, w = thermalColumnDepthMeters
};

#ifdef DERIVEAN_DXIL
ConstantBuffer<ShiftUniforms> uniforms : register(b0, space2);
StructuredBuffer<SurfaceCellState> surfaceStatesInput : register(t0, space0);
StructuredBuffer<GpuMaterialParameters> materialTable : register(t1, space0);
RWStructuredBuffer<SurfaceCellState> surfaceStatesOutput : register(u0, space1);
RWStructuredBuffer<float4> groupFluxScratch : register(u1, space1);
#else
ConstantBuffer<ShiftUniforms> uniforms;
StructuredBuffer<SurfaceCellState> surfaceStatesInput;
StructuredBuffer<GpuMaterialParameters> materialTable;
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

// Physical coordinate-preserving domain shift:
// - Preserves exact bit-identical overlap where source coordinates lie inside [0..511]^2.
// - Never wraps departing cells onto disjoint coordinates; newly exposed cells sample the finest
//   covering parent domain at their true physical coordinates (or the live planet state at Domain 3's edge).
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
                // Interpolate conserved column enthalpy (h * theta) directly and re-equilibrate phase
                // so newly exposed finer cells across a phase boundary stay thermodynamically consistent (#78).
                const float parentDepthEnthalpy =
                    weightSouthWest * (sampleSouthWest.enthalpyAndRates.x + sampleSouthWest.precisionAndThermodynamics.x) +
                    weightSouthEast * (sampleSouthEast.enthalpyAndRates.x + sampleSouthEast.precisionAndThermodynamics.x) +
                    weightNorthWest * (sampleNorthWest.enthalpyAndRates.x + sampleNorthWest.precisionAndThermodynamics.x) +
                    weightNorthEast * (sampleNorthEast.enthalpyAndRates.x + sampleNorthEast.precisionAndThermodynamics.x);
                const float parentSpecificEnthalpy = parentDepthEnthalpy / safeParentDepth;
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
                const float parentBedrock =
                    weightSouthWest * sampleSouthWest.substrateAndMaterial.x +
                    weightSouthEast * sampleSouthEast.substrateAndMaterial.x +
                    weightNorthWest * sampleNorthWest.substrateAndMaterial.x +
                    weightNorthEast * sampleNorthEast.substrateAndMaterial.x;

                const uint parentMaterialIndex = clamp(uint(sampleSouthWest.substrateAndMaterial.y + 0.5), 0u, 127u);
                const uint thermoMaterialIndex = resolveStoredThermodynamicMaterialIndex(
                    sampleSouthWest.precisionAndThermodynamics.z, parentMaterialIndex, materialTable
                );
                const GpuMaterialParameters thermoMaterial = materialTable[thermoMaterialIndex];
                const float minimumEnthalpy = computeMinimumSpecificEnthalpyEquivalentKelvin(thermoMaterial);
                const float maximumEnthalpy = computeMaximumSpecificEnthalpyEquivalentKelvin(thermoMaterial);
                const float clampedSpecificEnthalpy = clamp(parentSpecificEnthalpy, minimumEnthalpy, maximumEnthalpy);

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

                const float parentReferenceDepth = uniforms.domainReferenceDepthsMeters[parentDomain];
                const float resolvedDepth = max(targetReferenceDepth * 0.2, targetReferenceDepth + (parentDepth - parentReferenceDepth));
                const float resolvedVelocityEast = isRheologicallyLocked ? 0.0 : parentVelocityEast;
                const float resolvedVelocityNorth = isRheologicallyLocked ? 0.0 : parentVelocityNorth;

                resolvedState.depthMomentumTemperature = float4(
                    resolvedDepth,
                    resolvedDepth * resolvedVelocityEast,
                    resolvedDepth * resolvedVelocityNorth,
                    equilibratedTemperature
                );
                resolvedState.enthalpyAndRates = float4(
                    resolvedDepth * clampedSpecificEnthalpy,
                    0.0,
                    0.0,
                    equilibratedSolidFraction
                );
                resolvedState.substrateAndMaterial = float4(
                    parentBedrock,
                    float(equilibratedMaterialIndex),
                    sampleSouthWest.substrateAndMaterial.z,
                    0.0
                );
                resolvedState.precisionAndThermodynamics = float4(
                    0.0,
                    0.0,
                    float(thermoMaterialIndex),
                    sampleSouthWest.precisionAndThermodynamics.w
                );
                sampledFromParentDomain = true;
                break;
            }
        }

        if (!sampledFromParentDomain) {
            const float fallbackDepth = max(targetReferenceDepth * 0.2, targetReferenceDepth + uniforms.planetFallbackState.x);
            const float fallbackTemperature = uniforms.planetFallbackState.y;
            const float fallbackSpecificEnthalpy = uniforms.planetFallbackThermodynamics.x;
            const float fallbackSolidFraction = uniforms.planetFallbackThermodynamics.y;
            const float fallbackThermoMaterialIndex = uniforms.planetFallbackThermodynamics.z;
            const float fallbackThermalColumnDepth = uniforms.planetFallbackThermodynamics.w;
            resolvedState.depthMomentumTemperature = float4(fallbackDepth, 0.0, 0.0, fallbackTemperature);
            resolvedState.enthalpyAndRates = float4(fallbackDepth * fallbackSpecificEnthalpy, 0.0, 0.0, fallbackSolidFraction);
            resolvedState.substrateAndMaterial = float4(
                uniforms.planetFallbackState.w,
                uniforms.planetFallbackState.z,
                0.0,
                0.0
            );
            resolvedState.precisionAndThermodynamics = float4(
                0.0,
                0.0,
                fallbackThermoMaterialIndex,
                fallbackThermalColumnDepth
            );
        }
    }

    surfaceStatesOutput[destinationIndex] = resolvedState;

    const float cellSpacing = uniforms.domainSpacingsMeters[domainIndex];
    const float cellArea = cellSpacing * cellSpacing;
    sharedDeltaVolume[groupIndex] = (resolvedState.depthMomentumTemperature.x - previousDestinationState.depthMomentumTemperature.x) * cellArea;
    sharedDeltaEnthalpy[groupIndex] =
        ((resolvedState.enthalpyAndRates.x + resolvedState.precisionAndThermodynamics.x) -
         (previousDestinationState.enthalpyAndRates.x + previousDestinationState.precisionAndThermodynamics.x)) * cellArea;
    sharedDeltaRadiatedEnthalpy[groupIndex] =
        ((resolvedState.substrateAndMaterial.w + resolvedState.precisionAndThermodynamics.y) -
         (previousDestinationState.substrateAndMaterial.w + previousDestinationState.precisionAndThermodynamics.y)) * cellArea;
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
