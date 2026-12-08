#include "simulation/radiation/RadiativeBudgetArithmetic.slang"
#include "simulation/material/SpecificEnthalpy.slang"
#include "simulation/material/PhaseEquilibrium.slang"
#include "simulation/DoubleSingleCommon.slang"
#include "simulation/surface/transport/AdvanceSurfaceCellSubstep.slang"
#include "simulation/surface/SurfaceGridAddressing.slang"
#include "simulation/SurfaceCellState.slang"
#include "simulation/surface/transport/SurfaceTransportLimits.slang"
#include "simulation/SurfaceCouplingRing.slang"
#include "simulation/SurfaceDomainLedgerCommon.slang"

struct CouplingRefluxUniforms {
    uint fineDomainIndex;
    uint coarseDomainIndex;
    uint scratchStartOffset;
    uint scratchEntryCount;
    float coarseReferenceDepthMeters;
    float coarseCellAreaSquareMeters;
    float reservedPadding0;
    float reservedPadding1;
    uint ringMinimumEastIndex;
    uint ringMaximumEastIndex;
    uint ringMinimumNorthIndex;
    uint ringMaximumNorthIndex;
};

#ifdef DERIVEAN_DXIL
ConstantBuffer<CouplingRefluxUniforms> uniforms : register(b0, space2);
StructuredBuffer<float4> groupFluxScratch : register(t0, space0);
StructuredBuffer<GpuMaterialParameters> materialTable : register(t1, space0);
RWStructuredBuffer<SurfaceCellState> surfaceStates : register(u0, space1);
RWStructuredBuffer<SurfaceDomainLedgerEntry> domainBoundaryLedger : register(u1, space1);
#else
ConstantBuffer<CouplingRefluxUniforms> uniforms;
StructuredBuffer<float4> groupFluxScratch;
StructuredBuffer<GpuMaterialParameters> materialTable;
RWStructuredBuffer<SurfaceCellState> surfaceStates;
RWStructuredBuffer<SurfaceDomainLedgerEntry> domainBoundaryLedger;
#endif

groupshared float4 sharedFineTransfer[256];
groupshared uint sharedMaterialTransfer[256];
groupshared float sharedFineSpeedSquared[256];
groupshared float2 sharedCoarsePhaseCapacity[256];
groupshared float3 sharedMomentumBudget[256];
groupshared float2 sharedCoarseTransfer[256];

uint computeRefluxCellIndex(uint ringIndex) {
    const uint2 coordinate = resolveExteriorRingCoordinates(
        ringIndex, uniforms.ringMinimumEastIndex, uniforms.ringMaximumEastIndex,
        uniforms.ringMinimumNorthIndex, uniforms.ringMaximumNorthIndex
    );
    return computeCellFlatIndex(uniforms.coarseDomainIndex, coordinate.x, coordinate.y);
}

float computeRefluxDepth(float previousDepth, float pairedVolume) {
    const float minimumCoarseDepth = max(1.0e-3, uniforms.coarseReferenceDepthMeters * 0.15);
    return max(min(previousDepth, minimumCoarseDepth), previousDepth + pairedVolume / uniforms.coarseCellAreaSquareMeters);
}

float applyLocalRefluxEnthalpy(
    inout SurfaceCellState coarseState, float updatedDepth, float requestedEnthalpyChange
) {
    const uint currentMaterialIndex = min(uint(coarseState.substrateAndMaterial.y + 0.5), 127u);
    const uint thermodynamicMaterialIndex = resolveStoredThermodynamicMaterialIndex(
        coarseState.precisionAndThermodynamics.z, currentMaterialIndex, materialTable
    );
    const GpuMaterialParameters material = materialTable[thermodynamicMaterialIndex];
    const float minimumSpecificEnthalpy = computeMinimumSpecificEnthalpyEquivalentKelvin(material);
    const float maximumSpecificEnthalpy = computeMaximumSpecificEnthalpyEquivalentKelvin(material);
    float enthalpyHigh = coarseState.enthalpyAndRates.x;
    float enthalpyLow = coarseState.precisionAndThermodynamics.x;
    // The face limits reserve this headroom before the halo writes. Clamp the paired increment
    // locally to cover rounding at the bounds, retaining the stored residual in the carry.
    const float minimumEnthalpyChange = -computeDoubleSingleProductResidual(
        enthalpyHigh, enthalpyLow, updatedDepth, minimumSpecificEnthalpy
    );
    const float maximumEnthalpyChange = -computeDoubleSingleProductResidual(
        enthalpyHigh, enthalpyLow, updatedDepth, maximumSpecificEnthalpy
    );
    const float appliedEnthalpyChange = clamp(requestedEnthalpyChange, minimumEnthalpyChange, maximumEnthalpyChange);
    addDoubleSingleFastMathSafe(enthalpyHigh, enthalpyLow, appliedEnthalpyChange);
    const float specificEnthalpy = clamp(
        (enthalpyHigh + enthalpyLow) / updatedDepth, minimumSpecificEnthalpy, maximumSpecificEnthalpy
    );
    float temperatureKelvin;
    float solidFraction;
    uint equilibratedMaterialIndex;
    bool isRheologicallyLocked;
    equilibratePhaseFromEnthalpy(
        specificEnthalpy, material, thermodynamicMaterialIndex, temperatureKelvin,
        solidFraction, equilibratedMaterialIndex, isRheologicallyLocked
    );
    coarseState.depthMomentumTemperature.w = temperatureKelvin;
    coarseState.substrateAndMaterial.y = float(preserveDifferentiatedSolidMaterialIndex(
        currentMaterialIndex, coarseState.enthalpyAndRates.w, equilibratedMaterialIndex, isRheologicallyLocked, materialTable
    ));
    coarseState.enthalpyAndRates.x = enthalpyHigh;
    coarseState.enthalpyAndRates.w = solidFraction;
    coarseState.precisionAndThermodynamics.x = enthalpyLow;
    coarseState.precisionAndThermodynamics.z = float(thermodynamicMaterialIndex);
    return appliedEnthalpyChange;
}

// Each scratch entry pairs the fine mass and enthalpy changes with the facing exterior coarse cell
// (Berger & Colella 1989 §3). Only the residual impulse uses the ring-wide momentum reservoir (#177).
[shader("compute")]
[numthreads(256, 1, 1)]
void csMain(uint3 localThreadIdentifier : SV_GroupThreadID) {
    const uint laneIndex = localThreadIdentifier.x;
    const float coarseArea = uniforms.coarseCellAreaSquareMeters;
    const uint ringCellCount = uniforms.scratchEntryCount;
    float4 fineTransfer = float4(0.0);
    uint hasLocalMaterialTransfer = 0u;
    float maximumFineSpeedSquared = 0.0;
    for (uint ringIndex = laneIndex; ringIndex < ringCellCount; ringIndex += 256u) {
        const uint scratchIndex = uniforms.scratchStartOffset + ringIndex;
        const float4 transfer = groupFluxScratch[scratchIndex];
        const float4 inflow = groupFluxScratch[kExteriorInflowScratchStart + scratchIndex];
        fineTransfer += transfer;
        hasLocalMaterialTransfer |= (any(transfer.xy != float2(0.0)) || inflow.z > 0.0) ? 1u : 0u;
        maximumFineSpeedSquared = max(maximumFineSpeedSquared, inflow.w);
    }
    sharedFineTransfer[laneIndex] = fineTransfer;
    sharedMaterialTransfer[laneIndex] = hasLocalMaterialTransfer;
    sharedFineSpeedSquared[laneIndex] = maximumFineSpeedSquared;
    GroupMemoryBarrierWithGroupSync();
    for (uint stride = 128u; stride > 0u; stride >>= 1u) {
        if (laneIndex < stride) {
            sharedFineTransfer[laneIndex] += sharedFineTransfer[laneIndex + stride];
            sharedMaterialTransfer[laneIndex] |= sharedMaterialTransfer[laneIndex + stride];
            sharedFineSpeedSquared[laneIndex] = max(sharedFineSpeedSquared[laneIndex], sharedFineSpeedSquared[laneIndex + stride]);
        }
        GroupMemoryBarrierWithGroupSync();
    }
    const float4 totalFineTransfer = sharedFineTransfer[0];
    const bool hasMaterialTransfer = sharedMaterialTransfer[0] != 0u;
    if (laneIndex == 0u) {
        recordSurfaceBoundaryTransfer(domainBoundaryLedger, uniforms.fineDomainIndex, float4(totalFineTransfer.xy, 0.0, 0.0));
    }
    if (!hasMaterialTransfer && all(totalFineTransfer.zw == float2(0.0))) {
        if (laneIndex == 0u) {
            recordSurfaceBoundaryTransfer(domainBoundaryLedger, uniforms.coarseDomainIndex, float4(0.0));
        }
        return;
    }

    // Apply each paired mass and heat transfer once before measuring the receiving reservoir.
    float3 momentumBudget = float3(0.0);
    float2 coarseTransfer = float2(0.0);
    float2 coarsePhaseCapacity = float2(0.0); // peak speed squared, whether an initially mobile column lost mobility
    for (uint ringIndex = laneIndex; ringIndex < ringCellCount; ringIndex += 256u) {
        const uint cellIndex = computeRefluxCellIndex(ringIndex);
        SurfaceCellState coarseState = surfaceStates[cellIndex];
        const float previousDepth = computeWetColumnDepthMeters(coarseState.depthMomentumTemperature.x);
        const float initialMobileFraction = computeMobileLiquidFraction(coarseState.enthalpyAndRates.w);
        if (previousDepth <= 0.0 || initialMobileFraction <= 0.0) {
            continue;
        }

        const float2 previousMomentum = coarseState.depthMomentumTemperature.yz;
        const float2 previousVelocity = previousMomentum / previousDepth;
        coarsePhaseCapacity.x = max(coarsePhaseCapacity.x, dot(previousVelocity, previousVelocity));
        const uint scratchIndex = uniforms.scratchStartOffset + ringIndex;
        const float2 pairedTransfer = -groupFluxScratch[scratchIndex].xy;
        const float3 inflow = groupFluxScratch[kExteriorInflowScratchStart + scratchIndex].xyz;
        const bool changesVolumeOrEnthalpy = any(pairedTransfer != float2(0.0));
        float updatedDepth = previousDepth;
        float mobileFraction = initialMobileFraction;
        if (changesVolumeOrEnthalpy || inflow.z > 0.0) {
            float appliedEnthalpyChange = 0.0;
            if (changesVolumeOrEnthalpy) {
                updatedDepth = computeRefluxDepth(previousDepth, pairedTransfer.x);
                appliedEnthalpyChange = applyLocalRefluxEnthalpy(coarseState, updatedDepth, pairedTransfer.y / coarseArea);
            }
            // A segment can send and receive mass in one dispatch. Use gross inflow to
            // recover outflow, which carries the coarse donor's existing velocity.
            const float outflowDepth = max(0.0, inflow.z / coarseArea - (updatedDepth - previousDepth));
            const float retainedFraction = saturate(1.0 - outflowDepth / previousDepth);
            const float2 retainedMomentum = retainedFraction * previousMomentum;
            mobileFraction = computeMobileLiquidFraction(coarseState.enthalpyAndRates.w);
            if (mobileFraction < initialMobileFraction) {
                coarsePhaseCapacity.y = 1.0;
            }
            const float2 locallyPairedMomentum = retainedMomentum + inflow.xy / coarseArea;
            momentumBudget.xy += (locallyPairedMomentum - previousMomentum) * coarseArea;
            coarseState.depthMomentumTemperature.x = updatedDepth;
            // Both the retained and newly deposited mass carry their momentum into the substrate at lockup.
            if (mobileFraction > 0.0) {
                coarseState.depthMomentumTemperature.yz = locallyPairedMomentum;
            } else {
                coarseState.depthMomentumTemperature.yz = float2(0.0);
            }
            surfaceStates[cellIndex] = coarseState;
            coarseTransfer += float2(updatedDepth - previousDepth, appliedEnthalpyChange) * coarseArea;
        }
        momentumBudget.z += computeWetColumnDepthMeters(updatedDepth) * mobileFraction * coarseArea;
    }
    sharedMomentumBudget[laneIndex] = momentumBudget;
    if (hasMaterialTransfer) {
        sharedCoarseTransfer[laneIndex] = coarseTransfer;
        sharedCoarsePhaseCapacity[laneIndex] = coarsePhaseCapacity;
        // The impulse pass reads the phase-equilibrated columns from device memory.
        AllMemoryBarrierWithGroupSync();
    } else {
        GroupMemoryBarrierWithGroupSync();
    }
    for (uint stride = 128u; stride > 0u; stride >>= 1u) {
        if (laneIndex < stride) {
            sharedMomentumBudget[laneIndex] += sharedMomentumBudget[laneIndex + stride];
            if (hasMaterialTransfer) {
                sharedCoarseTransfer[laneIndex] += sharedCoarseTransfer[laneIndex + stride];
                sharedCoarsePhaseCapacity[laneIndex] = max(sharedCoarsePhaseCapacity[laneIndex], sharedCoarsePhaseCapacity[laneIndex + stride]);
            }
        }
        GroupMemoryBarrierWithGroupSync();
    }
    const float totalMomentumWeight = sharedMomentumBudget[0].z;
    const float2 residualMomentum = -totalFineTransfer.zw - sharedMomentumBudget[0].xy;
    if (totalMomentumWeight > 0.0 && any(residualMomentum != float2(0.0))) {
        float2 impulsePerMobileVolume = residualMomentum / totalMomentumWeight;
        if (hasMaterialTransfer && sharedCoarsePhaseCapacity[0].y > 0.0) {
            // The halo limited its impulse against the pre-equilibration reservoir. When mobility falls,
            // bound the added velocity by the fastest participating flow. The substrate takes the remainder.
            const float speedLimit = sqrt(max(sharedFineSpeedSquared[0], sharedCoarsePhaseCapacity[0].x));
            const float residualMagnitude = length(residualMomentum);
            impulsePerMobileVolume = (residualMagnitude > speedLimit * totalMomentumWeight)
                ? (residualMomentum / residualMagnitude) * speedLimit : impulsePerMobileVolume;
        }
        for (uint ringIndex = laneIndex; ringIndex < ringCellCount; ringIndex += 256u) {
            const uint cellIndex = computeRefluxCellIndex(ringIndex);
            const SurfaceCellState coarseState = surfaceStates[cellIndex];
            const float mobileDepth = computeWetColumnDepthMeters(coarseState.depthMomentumTemperature.x) *
                computeMobileLiquidFraction(coarseState.enthalpyAndRates.w);
            if (mobileDepth > 0.0) {
                surfaceStates[cellIndex].depthMomentumTemperature.yz =
                    coarseState.depthMomentumTemperature.yz + mobileDepth * impulsePerMobileVolume;
            }
        }
    }

    if (laneIndex == 0u) {
        const float2 totalCoarseTransfer = hasMaterialTransfer ? sharedCoarseTransfer[0] : float2(0.0);
        recordSurfaceBoundaryTransfer(domainBoundaryLedger, uniforms.coarseDomainIndex, float4(totalCoarseTransfer, 0.0, 0.0));
    }
}
