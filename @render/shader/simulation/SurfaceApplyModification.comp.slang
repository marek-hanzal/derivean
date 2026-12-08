// The surface edit and exact volume and enthalpy ledger use the same per-cell clamp and workgroup reduction (#113). (266 lines)
#include "simulation/math/AccurateSinc.slang"
#include "simulation/material/GpuMaterialParameters.slang"
#include "simulation/material/PhaseEquilibrium.slang"
#include "simulation/material/PhaseMaterialIdentity.slang"
#include "simulation/material/SpecificEnthalpy.slang"
#include "simulation/radiation/RadiativeBudgetArithmetic.slang"
#include "simulation/math/DoubleSingleProductPlusResidual.slang"
#include "simulation/surface/planetPatch/EvaluateAuthoritativeBaseSurface.slang"
#include "simulation/surface/planetPatch/SamplePlanetDelaunayPatch.slang"
#include "simulation/SurfaceCellState.slang"
#include "simulation/SurfaceDomainLedgerCommon.slang"

struct SurfaceModificationUniforms {
    float4 domainSpacingsMeters;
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

SurfaceCellState updateSurfaceColumnMatter(
    SurfaceCellState previousState,
    float previousDepth,
    float updatedDepth,
    bool hasMaterialOverride,
    bool hasTemperatureOverride
) {
    SurfaceCellState updatedState = previousState;
    uint currentMaterialIndex = clamp(uint(previousState.substrateAndMaterial.y + 0.5), 0u, 127u);
    const uint previousThermodynamicMaterialIndex = resolveStoredThermodynamicMaterialIndex(
        previousState.precisionAndThermodynamics.z,
        currentMaterialIndex,
        materialTable
    );
    uint thermodynamicMaterialIndex = previousThermodynamicMaterialIndex;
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

    float baseTheta = 0.0;
    float residualTheta = 0.0;
    if (hasTemperatureOverride) {
        const float targetTemperatureKelvin = uniforms.thermalAndMaterialOverrides.x;
        baseTheta = computeSpecificEnthalpyEquivalentKelvin(targetTemperatureKelvin, thermodynamicMaterial);
    } else if (previousDepth == 0.0 || thermodynamicMaterialIndex != previousThermodynamicMaterialIndex) {
        // Dry columns retain temperature for rewetting. A material override also retains temperature (#113).
        baseTheta = computeSpecificEnthalpyEquivalentKelvin(
            previousState.depthMomentumTemperature.w,
            thermodynamicMaterial
        );
    } else {
        baseTheta = previousState.enthalpyAndRates.x / previousDepth;
        residualTheta = computeDoubleSingleProductResidual(
            previousState.enthalpyAndRates.x,
            previousState.precisionAndThermodynamics.x,
            previousDepth,
            baseTheta
        ) / previousDepth;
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
    const float solidFractionForMaterialRetention = hasMaterialOverride
        ? equilibratedSolidFraction
        : previousState.enthalpyAndRates.w;
    equilibratedMaterialIndex = preserveDifferentiatedSolidMaterialIndex(
        currentMaterialIndex,
        solidFractionForMaterialRetention,
        equilibratedMaterialIndex,
        isRheologicallyLocked,
        materialTable
    );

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
    const float velocityScale = (isRheologicallyLocked || previousDepth == 0.0)
        ? 0.0 : (updatedDepth / previousDepth);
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
        previousState.substrateAndMaterial.x,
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
    return updatedState;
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

        const float previousDepth = previousState.depthMomentumTemperature.x;
        const float updatedDepth = max(0.0, previousDepth + weight * uniforms.planetRadiusAndElevationDeltas.z);
        const bool hasMaterialOverride = (uniforms.thermalAndMaterialOverrides.y >= 0.0);
        const bool hasTemperatureOverride = (uniforms.thermalAndMaterialOverrides.x >= 0.0);
        if (updatedDepth != previousDepth || hasMaterialOverride || hasTemperatureOverride) {
            updatedState = updateSurfaceColumnMatter(
                previousState, previousDepth, updatedDepth, hasMaterialOverride, hasTemperatureOverride
            );
        }
        updatedState.substrateAndMaterial.x += weight * uniforms.planetRadiusAndElevationDeltas.y;
        surfaceStates[cellIndex] = updatedState;

        const float cellArea = cellSpacing * cellSpacing;
        cellDeltaVolume = (updatedDepth - previousDepth) * cellArea;
        cellDeltaEnthalpy = differenceOfSurfaceLedgerPairs(
            float2(updatedState.enthalpyAndRates.x, updatedState.precisionAndThermodynamics.x),
            float2(previousState.enthalpyAndRates.x, previousState.precisionAndThermodynamics.x)
        ) * cellArea;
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
