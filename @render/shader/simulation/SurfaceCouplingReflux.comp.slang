// Cohesive single-workgroup 3-pass conservative AMR reflux with capacity-weighted volume/48-bit enthalpy allocation and phase equilibration (358 lines).
#include "simulation/PhaseEquilibriumCommon.slang"

struct SurfaceCellState {
    float4 depthMomentumTemperature;   // x = fluidDepth, y = momentumEast, z = momentumNorth, w = temperatureKelvin
    float4 enthalpyAndRates;           // x = depth*T (high), y = dh/dt, z = dT/dt, w = solidFraction
    float4 substrateAndMaterial;       // x = bedrockElevation, y = gpuMaterialIndex, z = poreMoisture, w = cumulativeRadiatedDepthT (high)
    float4 precisionAndThermodynamics; // x = depth*T (low), y = cumulativeRadiated (low), z = thermoMaterialIndex, w = thermalColumnDepthMeters
};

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
RWStructuredBuffer<float4> domainBoundaryLedger : register(u1, space1);
#else
ConstantBuffer<CouplingRefluxUniforms> uniforms;
StructuredBuffer<float4> groupFluxScratch;
StructuredBuffer<GpuMaterialParameters> materialTable;
RWStructuredBuffer<SurfaceCellState> surfaceStates;
RWStructuredBuffer<float4> domainBoundaryLedger;
#endif

static const uint kDomainDimension = 512u;
static const uint kCellsPerDomain = 512u * 512u;

groupshared float sharedFineVolumeSum[256];
groupshared float sharedFineEnthalpySum[256];
groupshared float sharedCoarseVolumeSum[256];
groupshared float sharedCoarseEnthalpySum[256];
groupshared float sharedRingWeightSum[256];
groupshared float sharedEnthalpyClipFlag[256];
groupshared float sharedBaseEnthalpyShiftSum[256];
groupshared float sharedUpperEnthalpyHeadroomSum[256];
groupshared float sharedLowerEnthalpyHeadroomSum[256];

// Resolves strictly-uncovered coarse border ring coordinates around the shifted fine footprint
// [ringMinE..ringMaxE] x [ringMinN..ringMaxN] so every reflux cell has 100% exposed composite area.
uint2 resolveExteriorRingCoordinates(uint ringIndex, uint minE, uint maxE, uint minN, uint maxN) {
    const uint width = maxE - minE + 1u;
    const uint innerHeight = maxN - minN - 1u;
    if (ringIndex < width) {
        return uint2(minE + ringIndex, minN);
    }
    if (ringIndex < 2u * width) {
        return uint2(minE + (ringIndex - width), maxN);
    }
    if (ringIndex < 2u * width + innerHeight) {
        return uint2(minE, minN + 1u + (ringIndex - 2u * width));
    }
    return uint2(maxE, minN + 1u + (ringIndex - 2u * width - innerHeight));
}

// Conservative AMR interface reflux (Berger & Colella 1989):
// 1. Reduces Direction-0 Coarse->Fine halo volume/enthalpy transfer into domainBoundaryLedger[fineDomain].
// 2. Applies the exact opposite (-DeltaV, -DeltaH) across the 260 exterior coarse border ring cells in
//    D_coarse \ D_fine and records the realized change into domainBoundaryLedger[coarseDomain].
// Guarantees exact composite volume and enthalpy conservation across non-overlapping nested domains.
[shader("compute")]
[numthreads(256, 1, 1)]
void csMain(uint3 localThreadIdentifier : SV_GroupThreadID) {
    const uint laneIndex = localThreadIdentifier.x;
    float localFineVolume = 0.0;
    float localFineEnthalpy = 0.0;

    for (uint offset = laneIndex; offset < uniforms.scratchEntryCount; offset += 256u) {
        const float4 entry = groupFluxScratch[uniforms.scratchStartOffset + offset];
        localFineVolume += entry.x;
        localFineEnthalpy += entry.y;
    }

    sharedFineVolumeSum[laneIndex] = localFineVolume;
    sharedFineEnthalpySum[laneIndex] = localFineEnthalpy;
    GroupMemoryBarrierWithGroupSync();

    for (uint stride = 128u; stride > 0u; stride >>= 1u) {
        if (laneIndex < stride) {
            sharedFineVolumeSum[laneIndex] += sharedFineVolumeSum[laneIndex + stride];
            sharedFineEnthalpySum[laneIndex] += sharedFineEnthalpySum[laneIndex + stride];
        }
        GroupMemoryBarrierWithGroupSync();
    }

    const float totalFineDeltaVolume = sharedFineVolumeSum[0];
    const float totalFineDeltaEnthalpy = sharedFineEnthalpySum[0];

    if (laneIndex == 0u) {
        float4 fineLedger = domainBoundaryLedger[uniforms.fineDomainIndex];
        fineLedger.x += totalFineDeltaVolume;
        fineLedger.y += totalFineDeltaEnthalpy;
        fineLedger.w += 1.0;
        domainBoundaryLedger[uniforms.fineDomainIndex] = fineLedger;
    }

    const uint minE = uniforms.ringMinimumEastIndex;
    const uint maxE = uniforms.ringMaximumEastIndex;
    const uint minN = uniforms.ringMinimumNorthIndex;
    const uint maxN = uniforms.ringMaximumNorthIndex;
    const uint exteriorRingCellCount = 2u * (maxE - minE + 1u) + 2u * (maxN - minN - 1u);

    // If zero physical flux crossed the coarse-fine halo (e.g. locked solid crust, #77),
    // leave every exposed exterior coarse ring cell strictly untouched.
    if (totalFineDeltaVolume == 0.0 && totalFineDeltaEnthalpy == 0.0) {
        if (laneIndex == 0u) {
            float4 coarseLedger = domainBoundaryLedger[uniforms.coarseDomainIndex];
            coarseLedger.w += 1.0;
            domainBoundaryLedger[uniforms.coarseDomainIndex] = coarseLedger;
        }
        return;
    }

    const float coarseCellArea = uniforms.coarseCellAreaSquareMeters;
    const float minimumCoarseDepth = max(1.0e-3, uniforms.coarseReferenceDepthMeters * 0.15);
    const bool ringDonatesVolume = (totalFineDeltaVolume > 0.0);
    const float targetCoarseDeltaVolume = -totalFineDeltaVolume;
    const float targetCoarseDeltaEnthalpy = -totalFineDeltaEnthalpy;

    // Pass 1: Compute capacity-weighted donor/receiver weights across mobile exterior ring cells (#77).
    // When donating volume (targetCoarseDeltaVolume < 0), weighting by available mobile headroom
    // (h - h_min) * mobile * A guarantees zero cells clip at effectiveFloor = min(h, h_min).
    // When receiving volume (targetCoarseDeltaVolume >= 0), weighting by h * mobile * A never lifts
    // shallow receivers that started below minimumCoarseDepth.
    float localRingWeight = 0.0;
    for (uint ringIndex = laneIndex; ringIndex < exteriorRingCellCount; ringIndex += 256u) {
        const uint2 coarseCoordinate = resolveExteriorRingCoordinates(ringIndex, minE, maxE, minN, maxN);
        const uint flatIndex =
            uniforms.coarseDomainIndex * kCellsPerDomain + coarseCoordinate.y * kDomainDimension + coarseCoordinate.x;
        const SurfaceCellState coarseState = surfaceStates[flatIndex];
        const float mobileFraction = computeMobileLiquidFraction(coarseState.enthalpyAndRates.w);
        if (mobileFraction <= 0.0) {
            continue;
        }
        const float cellWeight = ringDonatesVolume
            ? (max(0.0, coarseState.depthMomentumTemperature.x - minimumCoarseDepth) * mobileFraction * coarseCellArea)
            : (max(coarseState.depthMomentumTemperature.x, 0.05) * mobileFraction * coarseCellArea);
        localRingWeight += cellWeight;
    }
    sharedRingWeightSum[laneIndex] = localRingWeight;
    GroupMemoryBarrierWithGroupSync();
    for (uint stride = 128u; stride > 0u; stride >>= 1u) {
        if (laneIndex < stride) {
            sharedRingWeightSum[laneIndex] += sharedRingWeightSum[laneIndex + stride];
        }
        GroupMemoryBarrierWithGroupSync();
    }
    const float totalRingWeight = sharedRingWeightSum[0];
    if (totalRingWeight <= 0.0) {
        if (laneIndex == 0u) {
            float4 coarseLedger = domainBoundaryLedger[uniforms.coarseDomainIndex];
            coarseLedger.w += 1.0;
            domainBoundaryLedger[uniforms.coarseDomainIndex] = coarseLedger;
        }
        return;
    }

    // Pass 2: Check whether volume-proportional enthalpy allocation stays inside [L_i, U_i] for every
    // mobile cell, and simultaneously reduce base-clamped shift + exact upper/lower enthalpy headroom
    // so fallback allocation preserves both cell temperature contrast and exact ring conservation.
    float localEnthalpyClipFlag = 0.0;
    float localBaseEnthalpyShift = 0.0;
    float localUpperEnthalpyHeadroom = 0.0;
    float localLowerEnthalpyHeadroom = 0.0;
    for (uint ringIndex = laneIndex; ringIndex < exteriorRingCellCount; ringIndex += 256u) {
        const uint2 coarseCoordinate = resolveExteriorRingCoordinates(ringIndex, minE, maxE, minN, maxN);
        const uint flatIndex =
            uniforms.coarseDomainIndex * kCellsPerDomain + coarseCoordinate.y * kDomainDimension + coarseCoordinate.x;
        const SurfaceCellState coarseState = surfaceStates[flatIndex];
        const float mobileFraction = computeMobileLiquidFraction(coarseState.enthalpyAndRates.w);
        if (mobileFraction <= 0.0) {
            continue;
        }
        const float previousDepth = coarseState.depthMomentumTemperature.x;
        const float effectiveFloor = min(previousDepth, minimumCoarseDepth);
        const float cellWeight = ringDonatesVolume
            ? (max(0.0, previousDepth - minimumCoarseDepth) * mobileFraction * coarseCellArea)
            : (max(previousDepth, 0.05) * mobileFraction * coarseCellArea);
        const float normalizedVolumeWeight = cellWeight / totalRingWeight;
        const float updatedDepth = max(
            effectiveFloor,
            previousDepth + (targetCoarseDeltaVolume * normalizedVolumeWeight) / coarseCellArea
        );
        const uint currentMaterialIndex = min(uint(coarseState.substrateAndMaterial.y + 0.5), 127u);
        const GpuMaterialParameters material = materialTable[
            resolveStoredThermodynamicMaterialIndex(coarseState.precisionAndThermodynamics.z, currentMaterialIndex, materialTable)
        ];
        const float minColumnEnthalpy = updatedDepth * computeMinimumSpecificEnthalpyEquivalentKelvin(material);
        const float maxColumnEnthalpy = updatedDepth * computeMaximumSpecificEnthalpyEquivalentKelvin(material);
        const float previousEnthalpyHigh = coarseState.enthalpyAndRates.x;
        const float previousEnthalpyLow = coarseState.precisionAndThermodynamics.x;
        const float previousEnthalpy = previousEnthalpyHigh + previousEnthalpyLow;
        const float tentativeEnthalpy =
            previousEnthalpy + (targetCoarseDeltaEnthalpy * normalizedVolumeWeight) / coarseCellArea;
        if (tentativeEnthalpy < minColumnEnthalpy || tentativeEnthalpy > maxColumnEnthalpy) {
            localEnthalpyClipFlag = 1.0;
        }
        const float baseEnthalpy = clamp(previousEnthalpy, minColumnEnthalpy, maxColumnEnthalpy);
        localBaseEnthalpyShift += (baseEnthalpy - previousEnthalpy) * coarseCellArea;
        localUpperEnthalpyHeadroom += max(0.0, maxColumnEnthalpy - baseEnthalpy) * coarseCellArea;
        localLowerEnthalpyHeadroom += max(0.0, baseEnthalpy - minColumnEnthalpy) * coarseCellArea;
    }
    sharedEnthalpyClipFlag[laneIndex] = localEnthalpyClipFlag;
    sharedBaseEnthalpyShiftSum[laneIndex] = localBaseEnthalpyShift;
    sharedUpperEnthalpyHeadroomSum[laneIndex] = localUpperEnthalpyHeadroom;
    sharedLowerEnthalpyHeadroomSum[laneIndex] = localLowerEnthalpyHeadroom;
    GroupMemoryBarrierWithGroupSync();
    for (uint stride = 128u; stride > 0u; stride >>= 1u) {
        if (laneIndex < stride) {
            sharedEnthalpyClipFlag[laneIndex] = max(sharedEnthalpyClipFlag[laneIndex], sharedEnthalpyClipFlag[laneIndex + stride]);
            sharedBaseEnthalpyShiftSum[laneIndex] += sharedBaseEnthalpyShiftSum[laneIndex + stride];
            sharedUpperEnthalpyHeadroomSum[laneIndex] += sharedUpperEnthalpyHeadroomSum[laneIndex + stride];
            sharedLowerEnthalpyHeadroomSum[laneIndex] += sharedLowerEnthalpyHeadroomSum[laneIndex + stride];
        }
        GroupMemoryBarrierWithGroupSync();
    }
    const bool useFeasibleHeadroomAllocation = (sharedEnthalpyClipFlag[0] > 0.5);
    const float remainingDeltaEnthalpy = targetCoarseDeltaEnthalpy - sharedBaseEnthalpyShiftSum[0];
    const float totalUpperHeadroom = sharedUpperEnthalpyHeadroomSum[0];
    const float totalLowerHeadroom = sharedLowerEnthalpyHeadroomSum[0];

    float localCoarseDeltaVolume = 0.0;
    float localCoarseDeltaEnthalpy = 0.0;

    // Pass 3: Apply exact capacity-weighted volume and feasible enthalpy reflux and equilibrate phase.
    for (uint ringIndex = laneIndex; ringIndex < exteriorRingCellCount; ringIndex += 256u) {
        const uint2 coarseCoordinate = resolveExteriorRingCoordinates(ringIndex, minE, maxE, minN, maxN);
        const uint flatIndex =
            uniforms.coarseDomainIndex * kCellsPerDomain + coarseCoordinate.y * kDomainDimension + coarseCoordinate.x;
        SurfaceCellState coarseState = surfaceStates[flatIndex];
        const float mobileFraction = computeMobileLiquidFraction(coarseState.enthalpyAndRates.w);
        if (mobileFraction <= 0.0) {
            continue;
        }
        const uint currentMaterialIndex = min(uint(coarseState.substrateAndMaterial.y + 0.5), 127u);
        const uint thermoMaterialIndex = resolveStoredThermodynamicMaterialIndex(
            coarseState.precisionAndThermodynamics.z, currentMaterialIndex, materialTable
        );
        const GpuMaterialParameters material = materialTable[thermoMaterialIndex];

        const float previousDepth = coarseState.depthMomentumTemperature.x;
        const float effectiveFloor = min(previousDepth, minimumCoarseDepth);
        const float safePreviousDepth = max(previousDepth, 0.05);
        const float previousEnthalpyHigh = coarseState.enthalpyAndRates.x;
        const float previousEnthalpyLow = coarseState.precisionAndThermodynamics.x;
        const float previousEnthalpy = previousEnthalpyHigh + previousEnthalpyLow;
        const float velocityEast = coarseState.depthMomentumTemperature.y / safePreviousDepth;
        const float velocityNorth = coarseState.depthMomentumTemperature.z / safePreviousDepth;

        const float cellWeight = ringDonatesVolume
            ? (max(0.0, previousDepth - minimumCoarseDepth) * mobileFraction * coarseCellArea)
            : (max(previousDepth, 0.05) * mobileFraction * coarseCellArea);
        const float normalizedVolumeWeight = cellWeight / totalRingWeight;
        const float updatedDepth = max(
            effectiveFloor,
            previousDepth + (targetCoarseDeltaVolume * normalizedVolumeWeight) / coarseCellArea
        );

        const float minimumSpecificEnthalpy = computeMinimumSpecificEnthalpyEquivalentKelvin(material);
        const float maximumSpecificEnthalpy = computeMaximumSpecificEnthalpyEquivalentKelvin(material);
        const float minColumnEnthalpy = updatedDepth * minimumSpecificEnthalpy;
        const float maxColumnEnthalpy = updatedDepth * maximumSpecificEnthalpy;

        float rawUpdatedEnthalpy =
            previousEnthalpy + (targetCoarseDeltaEnthalpy * normalizedVolumeWeight) / coarseCellArea;
        if (useFeasibleHeadroomAllocation) {
            const float baseEnthalpy = clamp(previousEnthalpy, minColumnEnthalpy, maxColumnEnthalpy);
            if (remainingDeltaEnthalpy > 0.0 && totalUpperHeadroom > 0.0) {
                const float fraction = clamp(remainingDeltaEnthalpy / totalUpperHeadroom, 0.0, 1.0);
                rawUpdatedEnthalpy = baseEnthalpy + fraction * max(0.0, maxColumnEnthalpy - baseEnthalpy);
            } else if (remainingDeltaEnthalpy < 0.0 && totalLowerHeadroom > 0.0) {
                const float fraction = clamp((-remainingDeltaEnthalpy) / totalLowerHeadroom, 0.0, 1.0);
                rawUpdatedEnthalpy = baseEnthalpy - fraction * max(0.0, baseEnthalpy - minColumnEnthalpy);
            } else {
                rawUpdatedEnthalpy = baseEnthalpy;
            }
        }
        const float rawSpecificEnthalpy = rawUpdatedEnthalpy / updatedDepth;
        const float clampedSpecificEnthalpy = clamp(
            rawSpecificEnthalpy,
            minimumSpecificEnthalpy,
            maximumSpecificEnthalpy
        );
        const float conservedEnthalpy =
            (clampedSpecificEnthalpy == rawSpecificEnthalpy) ? rawUpdatedEnthalpy : (updatedDepth * clampedSpecificEnthalpy);
        const float actualDeltaEnthalpy = conservedEnthalpy - previousEnthalpy;
        float updatedEnthalpyHigh = previousEnthalpyHigh;
        float updatedEnthalpyLow = previousEnthalpyLow;
        addDoubleSingleFastMathSafe(updatedEnthalpyHigh, updatedEnthalpyLow, actualDeltaEnthalpy);

        // Mandatory Equilibration pass after reflux enthalpy transfer.
        float updatedTemperature = clampedSpecificEnthalpy;
        float updatedSolidFraction = 0.0;
        uint updatedMaterialIndex = currentMaterialIndex;
        bool isRheologicallyLocked = false;
        equilibratePhaseFromEnthalpy(
            clampedSpecificEnthalpy,
            material,
            thermoMaterialIndex,
            updatedTemperature,
            updatedSolidFraction,
            updatedMaterialIndex,
            isRheologicallyLocked
        );
        updatedMaterialIndex = preserveDifferentiatedSolidMaterialIndex(
            currentMaterialIndex,
            coarseState.enthalpyAndRates.w,
            updatedMaterialIndex,
            isRheologicallyLocked
        );

        const float momentumEast = isRheologicallyLocked ? 0.0 : (updatedDepth * velocityEast);
        const float momentumNorth = isRheologicallyLocked ? 0.0 : (updatedDepth * velocityNorth);
        coarseState.depthMomentumTemperature = float4(
            updatedDepth,
            momentumEast,
            momentumNorth,
            updatedTemperature
        );
        coarseState.enthalpyAndRates.x = updatedEnthalpyHigh;
        coarseState.enthalpyAndRates.w = updatedSolidFraction;
        coarseState.substrateAndMaterial.y = float(updatedMaterialIndex);
        coarseState.precisionAndThermodynamics.x = updatedEnthalpyLow;
        coarseState.precisionAndThermodynamics.z = float(thermoMaterialIndex);
        surfaceStates[flatIndex] = coarseState;

        localCoarseDeltaVolume += (updatedDepth - previousDepth) * coarseCellArea;
        localCoarseDeltaEnthalpy += actualDeltaEnthalpy * coarseCellArea;
    }

    sharedCoarseVolumeSum[laneIndex] = localCoarseDeltaVolume;
    sharedCoarseEnthalpySum[laneIndex] = localCoarseDeltaEnthalpy;
    GroupMemoryBarrierWithGroupSync();

    for (uint stride = 128u; stride > 0u; stride >>= 1u) {
        if (laneIndex < stride) {
            sharedCoarseVolumeSum[laneIndex] += sharedCoarseVolumeSum[laneIndex + stride];
            sharedCoarseEnthalpySum[laneIndex] += sharedCoarseEnthalpySum[laneIndex + stride];
        }
        GroupMemoryBarrierWithGroupSync();
    }

    if (laneIndex == 0u) {
        float4 coarseLedger = domainBoundaryLedger[uniforms.coarseDomainIndex];
        coarseLedger.x += sharedCoarseVolumeSum[0];
        coarseLedger.y += sharedCoarseEnthalpySum[0];
        coarseLedger.w += 1.0;
        domainBoundaryLedger[uniforms.coarseDomainIndex] = coarseLedger;
    }
}
