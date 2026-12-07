// Cohesive two-way AMR halo coupling and conservative 8x8 restriction shader with 48-bit enthalpy, paired momentum accounting (Berger & Colella 1989 §3), and mandatory phase equilibration (592 lines).
#include "simulation/SurfaceContinuumCommon.slang"
#include "simulation/SurfaceCouplingRing.slang"

struct CouplingUniforms {
    uint fineDomainIndex;
    uint coarseDomainIndex;
    uint couplingDirection; // 0 = halo relaxation, 1 = 8x8 restriction, 2 = exterior momentum summary
    uint dispatchGroupCountX;
    float fineReferenceDepthMeters;
    float coarseReferenceDepthMeters;
    float boundaryBlendWeight;
    float restrictionBlendWeight;
    float targetDomainCellAreaSquareMeters;
    float relativeOffsetEastCoarseCells;
    float relativeOffsetNorthCoarseCells;
    uint scratchWriteStartOffset;
    uint ringMinimumEastIndex;
    uint ringMaximumEastIndex;
    uint ringMinimumNorthIndex;
    uint ringMaximumNorthIndex;
};

#ifdef DERIVEAN_DXIL
ConstantBuffer<CouplingUniforms> uniforms : register(b0, space2);
StructuredBuffer<GpuMaterialParameters> materialTable : register(t0, space0);
RWStructuredBuffer<SurfaceCellState> surfaceStates : register(u0, space1);
RWStructuredBuffer<float4> groupFluxScratch : register(u1, space1);
#else
ConstantBuffer<CouplingUniforms> uniforms;
StructuredBuffer<GpuMaterialParameters> materialTable;
RWStructuredBuffer<SurfaceCellState> surfaceStates;
RWStructuredBuffer<float4> groupFluxScratch;
#endif

static const uint kSummarizeExteriorMomentum = 2u;
// A face supports up to 16 × 8 fine cells at 8:1 spacing. Each receives at most 1/128
// of the coarse mobile volume, equivalent to half the coarse mobile depth per fine area.
static const float kExteriorImpulseDepthShare = 0.5;

// Numerical regularization depth for halo velocity and specific enthalpy reconstruction.
static const float kHaloReconstructionDepthFloorMeters = 0.05;

groupshared float sharedDeltaVolume[64];
groupshared float sharedDeltaEnthalpy[64];
groupshared float sharedDeltaMomentumEast[64];
groupshared float sharedDeltaMomentumNorth[64];

uint computeFlatCellIndex(uint domainIndex, uint eastIndex, uint northIndex) {
    return domainIndex * kCellsPerDomain + (northIndex & 511u) * kDomainDimension + (eastIndex & 511u);
}

// A dry coarse face cannot balance a halo transfer. In a thin film the exchange falls with
// the available column. Corners are limited by both faces.
void constrainExteriorFaceCoupling(
    SurfaceCellState faceCell,
    inout float couplingWeight,
    inout float minimumMobileDepthMeters
) {
    const float wetDepthMeters = computeWetColumnDepthMeters(faceCell.depthMomentumTemperature.x);
    const float mobileFraction = computeMobileLiquidFraction(faceCell.enthalpyAndRates.w);
    couplingWeight = min(couplingWeight, mobileFraction *
        saturate((wetDepthMeters - kDryDepthThresholdMeters) / kHaloReconstructionDepthFloorMeters));
    minimumMobileDepthMeters = min(minimumMobileDepthMeters, wetDepthMeters * mobileFraction);
}

float2 computeBoundedHaloVelocityChange(float2 requestedChange, float2 actualRelativeVelocity) {
    const float requestedSpeedSquared = dot(requestedChange, requestedChange);
    if (requestedSpeedSquared == 0.0) {
        return float2(0.0);
    }
    // Project the relative velocity of the actual reflux reservoir onto the proposed direction.
    // The projected change must satisfy |change|² <= dot(actual relative velocity, change).
    return requestedChange * saturate(dot(actualRelativeVelocity, requestedChange) / requestedSpeedSquared);
}

uint resolveExteriorMomentumScratchSlot() {
    // All three halo reductions write [0, dispatchGroupCountX). Each ring budget has its own slot above them.
    return uniforms.dispatchGroupCountX + uniforms.fineDomainIndex;
}

// Bounds a fine halo cell's proposed (rawDeltaDepth, rawDeltaEnthalpy) against a facing exposed exterior
// coarse ring cell so total ring reflux across all <= 128 facing fine cells (area <= 2 * A_coarse) is
// mathematically guaranteed to remain realizable without hitting depth or enthalpy bounds (#77).
float constrainScaleToExteriorFaceCell(
    float currentScale,
    SurfaceCellState faceCell,
    float minimumCoarseDepth,
    float rawDeltaDepth,
    float rawDeltaEnthalpy
) {
    const float faceMobile = computeMobileLiquidFraction(faceCell.enthalpyAndRates.w);
    if (faceMobile <= 0.0) {
        return 0.0;
    }
    const uint faceMatSlot = min(uint(faceCell.substrateAndMaterial.y + 0.5), 127u);
    const GpuMaterialParameters faceMat = materialTable[
        resolveStoredThermodynamicMaterialIndex(faceCell.precisionAndThermodynamics.z, faceMatSlot, materialTable)
    ];
    const float faceMinTheta = computeMinimumSpecificEnthalpyEquivalentKelvin(faceMat);
    const float faceMaxTheta = computeMaximumSpecificEnthalpyEquivalentKelvin(faceMat);

    const float faceDepth = faceCell.depthMomentumTemperature.x;
    const float faceEnthalpy = faceCell.enthalpyAndRates.x + faceCell.precisionAndThermodynamics.x;
    float scale = currentScale;

    if (rawDeltaDepth > 0.0) {
        const float depthDonateHeadroom = max(0.0, faceDepth - minimumCoarseDepth) * faceMobile;
        scale = min(scale, (0.25 * depthDonateHeadroom) / rawDeltaDepth);
    }

    const float upperDemand = faceMaxTheta * rawDeltaDepth - rawDeltaEnthalpy;
    if (upperDemand > 0.0) {
        const float upperHeadroom = max(0.0, faceDepth * faceMaxTheta - faceEnthalpy) * faceMobile;
        scale = min(scale, (0.25 * upperHeadroom) / upperDemand);
    }

    const float lowerDemand = rawDeltaEnthalpy - faceMinTheta * rawDeltaDepth;
    if (lowerDemand > 0.0) {
        const float lowerHeadroom = max(0.0, faceEnthalpy - faceDepth * faceMinTheta) * faceMobile;
        scale = min(scale, (0.25 * lowerHeadroom) / lowerDemand);
    }

    return clamp(scale, 0.0, 1.0);
}

// Maps compact 1D perimeter workgroup index [0..495] to its 2D (groupEast, groupNorth) tile covering
// exclusively the 16-cell border halo around a 512x512 domain (496 tiles vs 4,096 full-grid tiles = 8.25x fewer).
uint2 resolvePerimeterGroupCoordinates(uint linearGroupIndex) {
    if (linearGroupIndex < 128u) {
        return uint2(linearGroupIndex & 63u, linearGroupIndex >> 6u);
    }
    if (linearGroupIndex < 256u) {
        const uint offset = linearGroupIndex - 128u;
        return uint2(offset & 63u, 62u + (offset >> 6u));
    }
    if (linearGroupIndex < 376u) {
        const uint offset = linearGroupIndex - 256u;
        return uint2(offset & 1u, 2u + (offset >> 1u));
    }
    const uint offset = linearGroupIndex - 376u;
    return uint2(62u + (offset & 1u), 2u + (offset >> 1u));
}

// Race-free two-way Adaptive Mesh Refinement coupling between 8:1 power-of-two 512x512 GPU domains
// (Berger & Oliger 1984; Berger & Colella 1989 §3) with exact workgroup-reduced boundary volume,
// enthalpy, and paired momentum accounting.
[shader("compute")]
[numthreads(8, 8, 1)]
void csMain(
    uint3 dispatchThreadIdentifier : SV_DispatchThreadID,
    uint3 groupIdentifier : SV_GroupID,
    uint3 localThreadIdentifier : SV_GroupThreadID,
    uint groupIndex : SV_GroupIndex
) {
    float localDeltaVolumeCubicMeters = 0.0;
    float localDeltaEnthalpyKelvinCubicMeters = 0.0;
    float localDeltaIntegratedMomentumEast = 0.0;
    float localDeltaIntegratedMomentumNorth = 0.0;

    const uint fineDomain = uniforms.fineDomainIndex;
    const uint coarseDomain = uniforms.coarseDomainIndex;
    const float cellArea = uniforms.targetDomainCellAreaSquareMeters;

    if (uniforms.couplingDirection == kSummarizeExteriorMomentum) {
        const uint ringCellCount = countExteriorRingCells(
            uniforms.ringMinimumEastIndex, uniforms.ringMaximumEastIndex,
            uniforms.ringMinimumNorthIndex, uniforms.ringMaximumNorthIndex
        );
        for (uint ringIndex = groupIndex; ringIndex < ringCellCount; ringIndex += 64u) {
            const uint2 coordinate = resolveExteriorRingCoordinates(
                ringIndex, uniforms.ringMinimumEastIndex, uniforms.ringMaximumEastIndex,
                uniforms.ringMinimumNorthIndex, uniforms.ringMaximumNorthIndex
            );
            const SurfaceCellState ringCell = surfaceStates[computeFlatCellIndex(coarseDomain, coordinate.x, coordinate.y)];
            const float wetDepthMeters = computeWetColumnDepthMeters(ringCell.depthMomentumTemperature.x);
            if (wetDepthMeters > 0.0) {
                const float mobileArea = computeMobileLiquidFraction(ringCell.enthalpyAndRates.w) * cellArea;
                localDeltaVolumeCubicMeters += wetDepthMeters * mobileArea;
                localDeltaIntegratedMomentumEast += ringCell.depthMomentumTemperature.y * mobileArea;
                localDeltaIntegratedMomentumNorth += ringCell.depthMomentumTemperature.z * mobileArea;
            }
        }
    } else if (uniforms.couplingDirection == 0u) {
        const uint2 borderGroup = resolvePerimeterGroupCoordinates(groupIdentifier.x);
        const uint eastIndex = borderGroup.x * 8u + localThreadIdentifier.x;
        const uint northIndex = borderGroup.y * 8u + localThreadIdentifier.y;
        if (eastIndex < kDomainDimension && northIndex < kDomainDimension) {
            const uint edgeDistance = min(
                min(eastIndex, kDomainDimension - 1u - eastIndex),
                min(northIndex, kDomainDimension - 1u - northIndex)
            );
            if (edgeDistance < 16u) {
                const float coarseContinuousEast =
                    224.0 + uniforms.relativeOffsetEastCoarseCells + (float(eastIndex) + 0.5) * 0.125 - 0.5;
                const float coarseContinuousNorth =
                    224.0 + uniforms.relativeOffsetNorthCoarseCells + (float(northIndex) + 0.5) * 0.125 - 0.5;
                const uint coarseEastBase = uint(floor(coarseContinuousEast));
                const uint coarseNorthBase = uint(floor(coarseContinuousNorth));
                const float weightEast = coarseContinuousEast - float(coarseEastBase);
                const float weightNorth = coarseContinuousNorth - float(coarseNorthBase);

                const SurfaceCellState sampleSouthWest = surfaceStates[computeFlatCellIndex(coarseDomain, coarseEastBase, coarseNorthBase)];
                const SurfaceCellState sampleSouthEast = surfaceStates[computeFlatCellIndex(coarseDomain, coarseEastBase + 1u, coarseNorthBase)];
                const SurfaceCellState sampleNorthWest = surfaceStates[computeFlatCellIndex(coarseDomain, coarseEastBase, coarseNorthBase + 1u)];
                const SurfaceCellState sampleNorthEast = surfaceStates[computeFlatCellIndex(coarseDomain, coarseEastBase + 1u, coarseNorthBase + 1u)];

                const float weightSouthWest = (1.0 - weightEast) * (1.0 - weightNorth);
                const float weightSouthEast = weightEast * (1.0 - weightNorth);
                const float weightNorthWest = (1.0 - weightEast) * weightNorth;
                const float weightNorthEast = weightEast * weightNorth;

                const float coarseDepthMeters =
                    weightSouthWest * sampleSouthWest.depthMomentumTemperature.x +
                    weightSouthEast * sampleSouthEast.depthMomentumTemperature.x +
                    weightNorthWest * sampleNorthWest.depthMomentumTemperature.x +
                    weightNorthEast * sampleNorthEast.depthMomentumTemperature.x;
                const float safeCoarseDepth = max(coarseDepthMeters, kHaloReconstructionDepthFloorMeters);
                const float coarseDepthEnthalpy =
                    weightSouthWest * (sampleSouthWest.enthalpyAndRates.x + sampleSouthWest.precisionAndThermodynamics.x) +
                    weightSouthEast * (sampleSouthEast.enthalpyAndRates.x + sampleSouthEast.precisionAndThermodynamics.x) +
                    weightNorthWest * (sampleNorthWest.enthalpyAndRates.x + sampleNorthWest.precisionAndThermodynamics.x) +
                    weightNorthEast * (sampleNorthEast.enthalpyAndRates.x + sampleNorthEast.precisionAndThermodynamics.x);
                const float coarseSpecificEnthalpy = coarseDepthEnthalpy / safeCoarseDepth;
                const float coarseSolidFraction =
                    weightSouthWest * sampleSouthWest.enthalpyAndRates.w +
                    weightSouthEast * sampleSouthEast.enthalpyAndRates.w +
                    weightNorthWest * sampleNorthWest.enthalpyAndRates.w +
                    weightNorthEast * sampleNorthEast.enthalpyAndRates.w;
                const float coarseVelocityEast =
                    (weightSouthWest * sampleSouthWest.depthMomentumTemperature.y +
                     weightSouthEast * sampleSouthEast.depthMomentumTemperature.y +
                     weightNorthWest * sampleNorthWest.depthMomentumTemperature.y +
                     weightNorthEast * sampleNorthEast.depthMomentumTemperature.y) / safeCoarseDepth;
                const float coarseVelocityNorth =
                    (weightSouthWest * sampleSouthWest.depthMomentumTemperature.z +
                     weightSouthEast * sampleSouthEast.depthMomentumTemperature.z +
                     weightNorthWest * sampleNorthWest.depthMomentumTemperature.z +
                     weightNorthEast * sampleNorthEast.depthMomentumTemperature.z) / safeCoarseDepth;

                const uint fineFlatIndex = computeFlatCellIndex(fineDomain, eastIndex, northIndex);
                SurfaceCellState fineState = surfaceStates[fineFlatIndex];
                const float previousDepthMeters = fineState.depthMomentumTemperature.x;
                const float2 previousMomentum = fineState.depthMomentumTemperature.yz;
                const float previousEnthalpyHigh = fineState.enthalpyAndRates.x;
                const float previousEnthalpyLow = fineState.precisionAndThermodynamics.x;
                const float previousEnthalpy = previousEnthalpyHigh + previousEnthalpyLow;
                const float minimumFineDepth = max(1.0e-3, min(previousDepthMeters, uniforms.fineReferenceDepthMeters * 0.15));
                const float coarseAnomalyMeters = coarseDepthMeters - uniforms.coarseReferenceDepthMeters;
                const float targetFineDepthMeters =
                    max(minimumFineDepth, uniforms.fineReferenceDepthMeters + coarseAnomalyMeters);

                const float haloRamp = 1.0 - float(edgeDistance) / 16.0;
                const float baseBlendFactor = clamp(haloRamp * haloRamp * uniforms.boundaryBlendWeight, 0.0, 0.85);

                const float fineMobileFraction = computeMobileLiquidFraction(fineState.enthalpyAndRates.w);
                const float coarseMobileFraction = computeMobileLiquidFraction(coarseSolidFraction);
                const float minimumCoarseDepth = max(1.0e-3, uniforms.coarseReferenceDepthMeters * 0.15);

                const uint faceCoarseEast = uint(clamp(
                    int(floor(224.0 + uniforms.relativeOffsetEastCoarseCells + (float(eastIndex) + 0.5) * 0.125)),
                    int(uniforms.ringMinimumEastIndex + 1u),
                    int(uniforms.ringMaximumEastIndex - 1u)
                ));
                const uint faceCoarseNorth = uint(clamp(
                    int(floor(224.0 + uniforms.relativeOffsetNorthCoarseCells + (float(northIndex) + 0.5) * 0.125)),
                    int(uniforms.ringMinimumNorthIndex + 1u),
                    int(uniforms.ringMaximumNorthIndex - 1u)
                ));

                float exteriorRingCouplingWeight = 1.0;
                float minimumExteriorMobileDepthMeters = asfloat(0x7f7fffffu);
                if (eastIndex < 16u) {
                    const SurfaceCellState faceCell = surfaceStates[computeFlatCellIndex(coarseDomain, uniforms.ringMinimumEastIndex, faceCoarseNorth)];
                    constrainExteriorFaceCoupling(faceCell, exteriorRingCouplingWeight, minimumExteriorMobileDepthMeters);
                }
                if (eastIndex >= 496u) {
                    const SurfaceCellState faceCell = surfaceStates[computeFlatCellIndex(coarseDomain, uniforms.ringMaximumEastIndex, faceCoarseNorth)];
                    constrainExteriorFaceCoupling(faceCell, exteriorRingCouplingWeight, minimumExteriorMobileDepthMeters);
                }
                if (northIndex < 16u) {
                    const SurfaceCellState faceCell = surfaceStates[computeFlatCellIndex(coarseDomain, faceCoarseEast, uniforms.ringMinimumNorthIndex)];
                    constrainExteriorFaceCoupling(faceCell, exteriorRingCouplingWeight, minimumExteriorMobileDepthMeters);
                }
                if (northIndex >= 496u) {
                    const SurfaceCellState faceCell = surfaceStates[computeFlatCellIndex(coarseDomain, faceCoarseEast, uniforms.ringMaximumNorthIndex)];
                    constrainExteriorFaceCoupling(faceCell, exteriorRingCouplingWeight, minimumExteriorMobileDepthMeters);
                }

                const float blendFactor =
                    baseBlendFactor * min(fineMobileFraction, min(coarseMobileFraction, exteriorRingCouplingWeight));

                if (blendFactor > 0.0) {
                    const float inverseFineWetDepth = (previousDepthMeters > kDryDepthThresholdMeters)
                        ? (1.0 / previousDepthMeters)
                        : 0.0;
                    const float baseFineTheta = previousEnthalpyHigh * inverseFineWetDepth;
                    const float fineRelativeTheta = previousEnthalpyLow * inverseFineWetDepth;
                    const float coarseRelativeEnthalpy =
                        weightSouthWest * computeDoubleSingleProductResidual(
                            sampleSouthWest.enthalpyAndRates.x,
                            sampleSouthWest.precisionAndThermodynamics.x,
                            sampleSouthWest.depthMomentumTemperature.x,
                            baseFineTheta
                        ) +
                        weightSouthEast * computeDoubleSingleProductResidual(
                            sampleSouthEast.enthalpyAndRates.x,
                            sampleSouthEast.precisionAndThermodynamics.x,
                            sampleSouthEast.depthMomentumTemperature.x,
                            baseFineTheta
                        ) +
                        weightNorthWest * computeDoubleSingleProductResidual(
                            sampleNorthWest.enthalpyAndRates.x,
                            sampleNorthWest.precisionAndThermodynamics.x,
                            sampleNorthWest.depthMomentumTemperature.x,
                            baseFineTheta
                        ) +
                        weightNorthEast * computeDoubleSingleProductResidual(
                            sampleNorthEast.enthalpyAndRates.x,
                            sampleNorthEast.precisionAndThermodynamics.x,
                            sampleNorthEast.depthMomentumTemperature.x,
                            baseFineTheta
                        );
                    const float coarseRelativeTheta = coarseRelativeEnthalpy / safeCoarseDepth;
                    const float proposedDepthMeters = lerp(previousDepthMeters, targetFineDepthMeters, blendFactor);
                    const float rawDeltaDepth = proposedDepthMeters - previousDepthMeters;
                    const float blendedRelativeTheta = lerp(fineRelativeTheta, coarseRelativeTheta, blendFactor);
                    const float rawDeltaEnthalpy =
                        rawDeltaDepth * (baseFineTheta + blendedRelativeTheta) +
                        previousDepthMeters * (blendedRelativeTheta - fineRelativeTheta);

                    float realizableScale = 1.0;
                    if (eastIndex < 16u) {
                        const SurfaceCellState faceCell = surfaceStates[computeFlatCellIndex(coarseDomain, uniforms.ringMinimumEastIndex, faceCoarseNorth)];
                        realizableScale = constrainScaleToExteriorFaceCell(realizableScale, faceCell, minimumCoarseDepth, rawDeltaDepth, rawDeltaEnthalpy);
                    }
                    if (eastIndex >= 496u) {
                        const SurfaceCellState faceCell = surfaceStates[computeFlatCellIndex(coarseDomain, uniforms.ringMaximumEastIndex, faceCoarseNorth)];
                        realizableScale = constrainScaleToExteriorFaceCell(realizableScale, faceCell, minimumCoarseDepth, rawDeltaDepth, rawDeltaEnthalpy);
                    }
                    if (northIndex < 16u) {
                        const SurfaceCellState faceCell = surfaceStates[computeFlatCellIndex(coarseDomain, faceCoarseEast, uniforms.ringMinimumNorthIndex)];
                        realizableScale = constrainScaleToExteriorFaceCell(realizableScale, faceCell, minimumCoarseDepth, rawDeltaDepth, rawDeltaEnthalpy);
                    }
                    if (northIndex >= 496u) {
                        const SurfaceCellState faceCell = surfaceStates[computeFlatCellIndex(coarseDomain, faceCoarseEast, uniforms.ringMaximumNorthIndex)];
                        realizableScale = constrainScaleToExteriorFaceCell(realizableScale, faceCell, minimumCoarseDepth, rawDeltaDepth, rawDeltaEnthalpy);
                    }

                    const float updatedDepthMeters = previousDepthMeters + realizableScale * rawDeltaDepth;
                    if (realizableScale > 0.0 && updatedDepthMeters > kDryDepthThresholdMeters) {
                        const float actualDeltaEnthalpy = realizableScale * rawDeltaEnthalpy;
                        float updatedEnthalpyHigh = previousEnthalpyHigh;
                        float updatedEnthalpyLow = previousEnthalpyLow;
                        addDoubleSingleFastMathSafe(updatedEnthalpyHigh, updatedEnthalpyLow, actualDeltaEnthalpy);
                        const float updatedSpecificEnthalpy =
                            (updatedEnthalpyHigh + updatedEnthalpyLow) / updatedDepthMeters;

                        const uint fineMatIndex = min(uint(fineState.substrateAndMaterial.y + 0.5), 127u);
                        const uint fineThermoIndex = resolveStoredThermodynamicMaterialIndex(
                            fineState.precisionAndThermodynamics.z, fineMatIndex, materialTable
                        );
                        const GpuMaterialParameters fineMaterial = materialTable[fineThermoIndex];
                        float equilibratedTemperature = updatedSpecificEnthalpy;
                        float equilibratedSolidFraction = fineState.enthalpyAndRates.w;
                        uint equilibratedMatIndex = fineMatIndex;
                        bool isFineLocked = false;
                        equilibratePhaseFromEnthalpy(
                            updatedSpecificEnthalpy,
                            fineMaterial,
                            fineThermoIndex,
                            equilibratedTemperature,
                            equilibratedSolidFraction,
                            equilibratedMatIndex,
                            isFineLocked
                        );
                        equilibratedMatIndex = preserveDifferentiatedSolidMaterialIndex(
                            fineMatIndex,
                            fineState.enthalpyAndRates.w,
                            equilibratedMatIndex,
                            isFineLocked
                        );

                        const float depthChangeMeters = updatedDepthMeters - previousDepthMeters;
                        const float2 previousVelocity = previousMomentum * inverseFineWetDepth;
                        const float2 coarseVelocity = float2(coarseVelocityEast, coarseVelocityNorth);
                        const float blendedDepthMeters = updatedDepthMeters * (blendFactor * realizableScale);
                        const float4 ringBudget = groupFluxScratch[resolveExteriorMomentumScratchSlot()];
                        const float2 ringVelocity = ringBudget.x > 0.0 ? (ringBudget.zw / ringBudget.x) : float2(0.0);
                        const float2 boundedVelocityChange = computeBoundedHaloVelocityChange(
                            coarseVelocity - previousVelocity, ringVelocity - previousVelocity
                        );
                        const float impulseDepthMeters = min(
                            blendedDepthMeters, kExteriorImpulseDepthShare * minimumExteriorMobileDepthMeters
                        );
                        // Depth advection retains its pairing. Relaxation uses only energy and mass available
                        // in the actual coarse reflux reservoir, including when it is a single wet film (#177).
                        const float2 momentumChange = depthChangeMeters * previousVelocity +
                            impulseDepthMeters * boundedVelocityChange;
                        const float2 updatedMomentum = isFineLocked ? float2(0.0, 0.0) : (previousMomentum + momentumChange);

                        fineState.depthMomentumTemperature = float4(
                            updatedDepthMeters,
                            updatedMomentum,
                            equilibratedTemperature
                        );
                        fineState.enthalpyAndRates.x = updatedEnthalpyHigh;
                        fineState.enthalpyAndRates.w = equilibratedSolidFraction;
                        fineState.substrateAndMaterial.y = float(equilibratedMatIndex);
                        fineState.precisionAndThermodynamics.x = updatedEnthalpyLow;
                        fineState.precisionAndThermodynamics.z = float(fineThermoIndex);
                        surfaceStates[fineFlatIndex] = fineState;

                        localDeltaVolumeCubicMeters = depthChangeMeters * cellArea;
                        localDeltaEnthalpyKelvinCubicMeters = actualDeltaEnthalpy * cellArea;
                        // Paired AMR momentum accounting (Berger & Colella 1989 §3): record exact integrated
                        // momentum transfer (h * u * area) for mobile updates so SurfaceCouplingReflux applies
                        // the opposite impulse on the exterior coarse ring. Rheological lockup immobilizes
                        // momentum into the rigid substrate rather than accelerating coarse fluid (Voller & Prakash 1987).
                        localDeltaIntegratedMomentumEast =
                            isFineLocked ? 0.0 : ((updatedMomentum.x - previousMomentum.x) * cellArea);
                        localDeltaIntegratedMomentumNorth =
                            isFineLocked ? 0.0 : ((updatedMomentum.y - previousMomentum.y) * cellArea);
                    }
                }
            }
        }
    } else {
        const uint coarseEastIndex = 226u + dispatchThreadIdentifier.x;
        const uint coarseNorthIndex = 226u + dispatchThreadIdentifier.y;
        if (coarseEastIndex < 286u && coarseNorthIndex < 286u) {
            const uint fineStartEast = uint(clamp(
                int(round((float(coarseEastIndex) - 224.0 - uniforms.relativeOffsetEastCoarseCells) * 8.0)),
                0,
                504
            ));
            const uint fineStartNorth = uint(clamp(
                int(round((float(coarseNorthIndex) - 224.0 - uniforms.relativeOffsetNorthCoarseCells) * 8.0)),
                0,
                504
            ));

            const uint coarseFlatIndex = computeFlatCellIndex(coarseDomain, coarseEastIndex, coarseNorthIndex);
            SurfaceCellState coarseState = surfaceStates[coarseFlatIndex];
            const float previousDepthMeters = coarseState.depthMomentumTemperature.x;
            const float safeOldCoarseDepth = max(previousDepthMeters, 1.0e-3);
            const float previousEnthalpyHigh = coarseState.enthalpyAndRates.x;
            const float previousEnthalpyLow = coarseState.precisionAndThermodynamics.x;
            const float baseCoarseTheta = previousEnthalpyHigh / safeOldCoarseDepth;

            float fineDepthSum = 0.0;
            float anomalySumMeters = 0.0;
            float relativeEnthalpySum = 0.0;
            float momentumEastSum = 0.0;
            float momentumNorthSum = 0.0;
            float fineMaxMobileFraction = 0.0;

            // Reduce conserved child fields (h, h * deltaTheta, h * u, h * v) over the 8x8 fine block
            // so coarse restriction is depth-weighted and thermodynamically conservative (#77).
            for (uint offsetNorth = 0u; offsetNorth < 8u; ++offsetNorth) {
                for (uint offsetEast = 0u; offsetEast < 8u; ++offsetEast) {
                    const SurfaceCellState fineSample =
                        surfaceStates[computeFlatCellIndex(fineDomain, fineStartEast + offsetEast, fineStartNorth + offsetNorth)];
                    const float fineDepthMeters = max(fineSample.depthMomentumTemperature.x, 0.05);
                    fineDepthSum += fineDepthMeters;
                    anomalySumMeters += fineDepthMeters - uniforms.fineReferenceDepthMeters;
                    relativeEnthalpySum += computeDoubleSingleProductResidual(
                        fineSample.enthalpyAndRates.x,
                        fineSample.precisionAndThermodynamics.x,
                        fineDepthMeters,
                        baseCoarseTheta
                    );
                    momentumEastSum += fineSample.depthMomentumTemperature.y;
                    momentumNorthSum += fineSample.depthMomentumTemperature.z;
                    fineMaxMobileFraction = max(fineMaxMobileFraction, computeMobileLiquidFraction(fineSample.enthalpyAndRates.w));
                }
            }

            const float inverseBlockCellCount = 1.0 / 64.0;
            const float safeFineDepthSum = max(fineDepthSum, 1.0e-3);
            const float meanAnomalyMeters = anomalySumMeters * inverseBlockCellCount;
            const float conservativeFineRelativeTheta = relativeEnthalpySum / safeFineDepthSum;
            const float conservativeFineVelocityEast = momentumEastSum / safeFineDepthSum;
            const float conservativeFineVelocityNorth = momentumNorthSum / safeFineDepthSum;

            // Locked solid rock/ice with all-locked children undergoes zero hydrodynamic restriction (#86).
            const float coarseMobileFraction = computeMobileLiquidFraction(coarseState.enthalpyAndRates.w);
            if (coarseMobileFraction > 0.0 || fineMaxMobileFraction > 0.0) {
                const float targetCoarseDepthMeters = max(
                    uniforms.coarseReferenceDepthMeters * 0.2,
                    uniforms.coarseReferenceDepthMeters + meanAnomalyMeters
                );
                const float restrictionBlend = uniforms.restrictionBlendWeight;
                const float updatedCoarseDepth = lerp(previousDepthMeters, targetCoarseDepthMeters, restrictionBlend);
                // Blend conserved column enthalpy (h * theta) directly (Berger & Colella 1989 §3) in
                // cancellation-free 48-bit form relative to baseCoarseTheta (#77, #86).
                const float deltaCoarseEnthalpy = restrictionBlend * (
                    (targetCoarseDepthMeters - previousDepthMeters) * baseCoarseTheta +
                    targetCoarseDepthMeters * conservativeFineRelativeTheta -
                    previousEnthalpyLow
                );
                float updatedCoarseEnthalpyHigh = previousEnthalpyHigh;
                float updatedCoarseEnthalpyLow = previousEnthalpyLow;
                addDoubleSingleFastMathSafe(updatedCoarseEnthalpyHigh, updatedCoarseEnthalpyLow, deltaCoarseEnthalpy);

                const float updatedCoarseSpecificEnthalpy =
                    (updatedCoarseEnthalpyHigh + updatedCoarseEnthalpyLow) / max(updatedCoarseDepth, 1.0e-3);
                const uint coarseMatIndex = min(uint(coarseState.substrateAndMaterial.y + 0.5), 127u);
                const uint coarseThermoIndex = resolveStoredThermodynamicMaterialIndex(
                    coarseState.precisionAndThermodynamics.z, coarseMatIndex, materialTable
                );
                const GpuMaterialParameters coarseMaterial = materialTable[coarseThermoIndex];

                // Mandatory Equilibration pass: derive coarse T, solidFraction, and material strictly from
                // the updated conserved enthalpy rather than averaging intensive phase fields (#77).
                float equilibratedTemperature = updatedCoarseSpecificEnthalpy;
                float equilibratedSolidFraction = coarseState.enthalpyAndRates.w;
                uint equilibratedMatIndex = coarseMatIndex;
                bool isCoarseLocked = false;
                equilibratePhaseFromEnthalpy(
                    updatedCoarseSpecificEnthalpy,
                    coarseMaterial,
                    coarseThermoIndex,
                    equilibratedTemperature,
                    equilibratedSolidFraction,
                    equilibratedMatIndex,
                    isCoarseLocked
                );
                equilibratedMatIndex = preserveDifferentiatedSolidMaterialIndex(
                    coarseMatIndex,
                    coarseState.enthalpyAndRates.w,
                    equilibratedMatIndex,
                    isCoarseLocked
                );

                // Blend conserved momentum (h * u, h * v) directly (Berger & Colella 1989 §3).
                const float updatedCoarseMomentumEast = isCoarseLocked
                    ? 0.0
                    : lerp(coarseState.depthMomentumTemperature.y, targetCoarseDepthMeters * conservativeFineVelocityEast, restrictionBlend);
                const float updatedCoarseMomentumNorth = isCoarseLocked
                    ? 0.0
                    : lerp(coarseState.depthMomentumTemperature.z, targetCoarseDepthMeters * conservativeFineVelocityNorth, restrictionBlend);

                coarseState.depthMomentumTemperature = float4(
                    updatedCoarseDepth,
                    updatedCoarseMomentumEast,
                    updatedCoarseMomentumNorth,
                    equilibratedTemperature
                );
                coarseState.enthalpyAndRates.x = updatedCoarseEnthalpyHigh;
                coarseState.enthalpyAndRates.w = equilibratedSolidFraction;
                coarseState.substrateAndMaterial.y = float(equilibratedMatIndex);
                coarseState.precisionAndThermodynamics.x = updatedCoarseEnthalpyLow;
                coarseState.precisionAndThermodynamics.z = float(coarseThermoIndex);
                surfaceStates[coarseFlatIndex] = coarseState;

                localDeltaVolumeCubicMeters = (updatedCoarseDepth - previousDepthMeters) * cellArea;
                localDeltaEnthalpyKelvinCubicMeters = deltaCoarseEnthalpy * cellArea;
            }
        }
    }

    sharedDeltaVolume[groupIndex] = localDeltaVolumeCubicMeters;
    sharedDeltaEnthalpy[groupIndex] = localDeltaEnthalpyKelvinCubicMeters;
    sharedDeltaMomentumEast[groupIndex] = localDeltaIntegratedMomentumEast;
    sharedDeltaMomentumNorth[groupIndex] = localDeltaIntegratedMomentumNorth;
    GroupMemoryBarrierWithGroupSync();

    for (uint stride = 32u; stride > 0u; stride >>= 1u) {
        if (groupIndex < stride) {
            sharedDeltaVolume[groupIndex] += sharedDeltaVolume[groupIndex + stride];
            sharedDeltaEnthalpy[groupIndex] += sharedDeltaEnthalpy[groupIndex + stride];
            sharedDeltaMomentumEast[groupIndex] += sharedDeltaMomentumEast[groupIndex + stride];
            sharedDeltaMomentumNorth[groupIndex] += sharedDeltaMomentumNorth[groupIndex + stride];
        }
        GroupMemoryBarrierWithGroupSync();
    }

    if (groupIndex == 0u) {
        const uint scratchSlot = uniforms.couplingDirection == kSummarizeExteriorMomentum
            ? resolveExteriorMomentumScratchSlot()
            : uniforms.scratchWriteStartOffset + groupIdentifier.y * uniforms.dispatchGroupCountX + groupIdentifier.x;
        // Direction 0 (Coarse->Fine) feeds SurfaceCouplingReflux with (deltaVolume, deltaEnthalpy, deltaMomentumEast, deltaMomentumNorth).
        // Direction 1 (Fine->Coarse) feeds SurfaceLedgerAccumulate where .z is shifted radiative enthalpy (always 0.0 here).
        groupFluxScratch[scratchSlot] = float4(
            sharedDeltaVolume[0],
            sharedDeltaEnthalpy[0],
            sharedDeltaMomentumEast[0],
            sharedDeltaMomentumNorth[0]
        );
    }
}
