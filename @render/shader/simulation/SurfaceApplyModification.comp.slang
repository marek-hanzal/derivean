// Cohesive GPU sphere-anchored local surface modification pass across active D0..D3 domains with per-cell
// thermodynamic bounds and exact per-workgroup volume/enthalpy ledger reduction (#113, 253 lines).
#include "simulation/PhaseEquilibriumCommon.slang"
#include "simulation/SurfaceDelaunayPatchCommon.slang"

struct SurfaceCellState {
    float4 depthMomentumTemperature;
    float4 enthalpyAndRates;
    float4 substrateAndMaterial;
    float4 precisionAndThermodynamics;
};

struct SurfaceModificationUniforms {
    float4 domainSpacingsMeters;
    float4 domainReferenceDepthsMeters;
    float4 domainRemainderEastMeters;
    float4 domainRemainderNorthMeters;
    float4 centerEastNorthUpAndRadiusMeters;
    float4 planetRadiusAndElevationDeltas;
    float4 thermalAndMaterialOverrides;
};

#ifdef DERIVEAN_DXIL
ConstantBuffer<SurfaceModificationUniforms> uniforms : register(b0, space2);
StructuredBuffer<GpuMaterialParameters> materialTable : register(t0, space0);
RWStructuredBuffer<SurfaceCellState> surfaceStates : register(u0, space1);
RWStructuredBuffer<float4> groupFluxScratch : register(u1, space1);
#else
ConstantBuffer<SurfaceModificationUniforms> uniforms;
StructuredBuffer<GpuMaterialParameters> materialTable;
RWStructuredBuffer<SurfaceCellState> surfaceStates;
RWStructuredBuffer<float4> groupFluxScratch;
#endif

static const uint kDomainDimension = 512u;
static const uint kCellsPerDomain = 512u * 512u;
static const uint kGroupsPerDomain = 64u * 64u;
static const float kPi = 3.14159265358979323846;

groupshared float sharedDeltaVolume[64];
groupshared float sharedDeltaEnthalpy[64];

float3 computeActiveCellUnitEastNorthUp(float localEastMeters, float localNorthMeters, float planetRadiusMeters) {
    const float safeRadius = max(planetRadiusMeters, 1.0);
    const float distanceMeters = sqrt(localEastMeters * localEastMeters + localNorthMeters * localNorthMeters);
    const float angularDistanceRadians = distanceMeters / safeRadius;
    const float sincValue = computeAccurateSincGpu(angularDistanceRadians);
    const float halfAngleRadians = 0.5 * angularDistanceRadians;
    const float halfSine = halfAngleRadians * computeAccurateSincGpu(halfAngleRadians);
    return float3(
        (localEastMeters / safeRadius) * sincValue,
        (localNorthMeters / safeRadius) * sincValue,
        1.0 - 2.0 * halfSine * halfSine
    );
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

    const float cellSpacing = uniforms.domainSpacingsMeters[domainIndex];
    const float referenceDepth = uniforms.domainReferenceDepthsMeters[domainIndex];
    const float localEastMeters =
        (float(eastIndex) + 0.5 - 256.0) * cellSpacing - uniforms.domainRemainderEastMeters[domainIndex];
    const float localNorthMeters =
        (float(northIndex) + 0.5 - 256.0) * cellSpacing - uniforms.domainRemainderNorthMeters[domainIndex];
    const float planetRadiusMeters = max(uniforms.planetRadiusAndElevationDeltas.x, 1.0);
    const float modificationRadiusMeters = max(uniforms.centerEastNorthUpAndRadiusMeters.w, 0.0);

    const float3 cellUnitEastNorthUp =
        computeActiveCellUnitEastNorthUp(localEastMeters, localNorthMeters, planetRadiusMeters);
    const float chordLength = length(cellUnitEastNorthUp - uniforms.centerEastNorthUpAndRadiusMeters.xyz);
    const float sphereDistanceMeters =
        2.0 * planetRadiusMeters * asin(clamp(0.5 * chordLength, 0.0, 1.0));

    float cellDeltaVolume = 0.0;
    float cellDeltaEnthalpy = 0.0;
    if (modificationRadiusMeters > 0.0 && sphereDistanceMeters <= modificationRadiusMeters) {
        const uint cellIndex = domainIndex * kCellsPerDomain + northIndex * kDomainDimension + eastIndex;
        const SurfaceCellState previousState = surfaceStates[cellIndex];
        SurfaceCellState updatedState = previousState;

        const bool useSmoothFalloff = (uniforms.planetRadiusAndElevationDeltas.w > 0.5);
        const float weight = useSmoothFalloff
            ? (0.5 * (1.0 + cos(kPi * clamp(sphereDistanceMeters / modificationRadiusMeters, 0.0, 1.0))))
            : 1.0;

        const float previousDepth = max(previousState.depthMomentumTemperature.x, 1.0e-3);
        const float updatedDepth = max(
            referenceDepth * 0.2,
            previousDepth + weight * uniforms.planetRadiusAndElevationDeltas.z
        );
        const float updatedBedrock =
            previousState.substrateAndMaterial.x + weight * uniforms.planetRadiusAndElevationDeltas.y;

        uint currentMaterialIndex = clamp(uint(previousState.substrateAndMaterial.y + 0.5), 0u, 127u);
        const uint previousThermodynamicMaterialIndex = resolveStoredThermodynamicMaterialIndex(
            previousState.precisionAndThermodynamics.z,
            currentMaterialIndex,
            materialTable
        );
        uint thermodynamicMaterialIndex = previousThermodynamicMaterialIndex;
        const bool hasMaterialOverride = (uniforms.thermalAndMaterialOverrides.y >= 0.0);
        if (hasMaterialOverride) {
            currentMaterialIndex = clamp(uint(uniforms.thermalAndMaterialOverrides.y + 0.5), 0u, 127u);
            thermodynamicMaterialIndex = resolveThermodynamicMaterialIndex(currentMaterialIndex, materialTable);
        }

        const GpuMaterialParameters thermodynamicMaterial = materialTable[thermodynamicMaterialIndex];
        const float materialMinimumEnthalpy = computeMinimumSpecificEnthalpyEquivalentKelvin(thermodynamicMaterial);
        const float radiativeFloorTemperatureKelvin = uniforms.thermalAndMaterialOverrides.z;
        const float effectiveFloorEnthalpy =
            (radiativeFloorTemperatureKelvin > 0.0)
                ? min(
                    materialMinimumEnthalpy,
                    computeSpecificEnthalpyEquivalentKelvin(radiativeFloorTemperatureKelvin, thermodynamicMaterial)
                )
                : materialMinimumEnthalpy;
        const float maximumEnthalpy = computeMaximumSpecificEnthalpyEquivalentKelvin(thermodynamicMaterial);

        float baseTheta = previousState.enthalpyAndRates.x / previousDepth;
        float residualTheta = computeDoubleSingleProductResidual(
            previousState.enthalpyAndRates.x,
            previousState.precisionAndThermodynamics.x,
            previousDepth,
            baseTheta
        ) / previousDepth;
        const bool hasTemperatureOverride = (uniforms.thermalAndMaterialOverrides.x >= 0.0);
        if (hasTemperatureOverride) {
            const float targetTemperatureKelvin = uniforms.thermalAndMaterialOverrides.x;
            baseTheta = computeSpecificEnthalpyEquivalentKelvin(targetTemperatureKelvin, thermodynamicMaterial);
            residualTheta = 0.0;
        } else if (hasMaterialOverride && thermodynamicMaterialIndex != previousThermodynamicMaterialIndex) {
            // Preserve physical cell temperature across thermodynamic parent transitions (#113).
            baseTheta = computeSpecificEnthalpyEquivalentKelvin(
                previousState.depthMomentumTemperature.w,
                thermodynamicMaterial
            );
            residualTheta = 0.0;
        }

        const float rawSpecificEnthalpy = baseTheta + residualTheta;
        const float resolvedSpecificEnthalpy = clamp(
            rawSpecificEnthalpy,
            effectiveFloorEnthalpy,
            maximumEnthalpy
        );
        const bool wasClamped =
            (rawSpecificEnthalpy < effectiveFloorEnthalpy) || (rawSpecificEnthalpy > maximumEnthalpy);
        float equilibratedTemperature = previousState.depthMomentumTemperature.w;
        float equilibratedSolidFraction = previousState.enthalpyAndRates.w;
        uint equilibratedMaterialIndex = currentMaterialIndex;
        bool isRheologicallyLocked = false;
        equilibratePhaseFromEnthalpy(
            resolvedSpecificEnthalpy,
            thermodynamicMaterial,
            thermodynamicMaterialIndex,
            equilibratedTemperature,
            equilibratedSolidFraction,
            equilibratedMaterialIndex,
            isRheologicallyLocked
        );
        if (hasMaterialOverride && isRheologicallyLocked) {
            equilibratedMaterialIndex = currentMaterialIndex;
        } else if (!hasMaterialOverride) {
            equilibratedMaterialIndex = preserveDifferentiatedSolidMaterialIndex(
                currentMaterialIndex,
                previousState.enthalpyAndRates.w,
                equilibratedMaterialIndex,
                isRheologicallyLocked
            );
        }

        float updatedEnthalpyHigh = 0.0;
        float updatedEnthalpyLow = 0.0;
        if (wasClamped) {
            computeDoubleSingleProductPlusResidual(
                updatedDepth,
                resolvedSpecificEnthalpy,
                0.0,
                updatedEnthalpyHigh,
                updatedEnthalpyLow
            );
        } else {
            computeDoubleSingleProductPlusResidual(
                updatedDepth,
                baseTheta,
                updatedDepth * residualTheta,
                updatedEnthalpyHigh,
                updatedEnthalpyLow
            );
        }
        const float velocityScale = isRheologicallyLocked ? 0.0 : (updatedDepth / previousDepth);
        updatedState.depthMomentumTemperature = float4(
            updatedDepth,
            previousState.depthMomentumTemperature.y * velocityScale,
            previousState.depthMomentumTemperature.z * velocityScale,
            equilibratedTemperature
        );
        updatedState.enthalpyAndRates = float4(
            updatedEnthalpyHigh,
            0.0,
            0.0,
            equilibratedSolidFraction
        );
        updatedState.substrateAndMaterial = float4(
            updatedBedrock,
            float(equilibratedMaterialIndex),
            previousState.substrateAndMaterial.z,
            previousState.substrateAndMaterial.w
        );
        updatedState.precisionAndThermodynamics = float4(
            updatedEnthalpyLow,
            previousState.precisionAndThermodynamics.y,
            float(thermodynamicMaterialIndex),
            previousState.precisionAndThermodynamics.w
        );
        surfaceStates[cellIndex] = updatedState;

        const float cellArea = cellSpacing * cellSpacing;
        cellDeltaVolume = (updatedDepth - previousState.depthMomentumTemperature.x) * cellArea;
        cellDeltaEnthalpy =
            ((updatedEnthalpyHigh - previousState.enthalpyAndRates.x) +
             (updatedEnthalpyLow - previousState.precisionAndThermodynamics.x)) * cellArea;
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
