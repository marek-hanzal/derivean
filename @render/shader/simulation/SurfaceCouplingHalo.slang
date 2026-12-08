// Coarse-to-fine halo transfer computes the fine reconstruction and its paired coarse momentum and enthalpy adjustments together. (346 lines)
#include "simulation/radiation/RadiativeBudgetArithmetic.slang"
#include "simulation/material/SpecificEnthalpy.slang"
#include "simulation/material/PhaseEquilibrium.slang"
#include "simulation/DoubleSingleCommon.slang"

// Cohesive fine halo reconstruction, local capacity limits, and relaxation (340 lines).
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

// Bounds a fine halo cell's proposed (rawDeltaDepth, rawDeltaEnthalpy) against a facing exposed exterior
// coarse ring cell so local reflux from at most 128 facing fine cells (area <= 2 * A_coarse) is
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
    const uint faceMaterialIndex = min(uint(faceCell.substrateAndMaterial.y + 0.5), 127u);
    const GpuMaterialParameters faceMaterial = materialTable[
        resolveStoredThermodynamicMaterialIndex(faceCell.precisionAndThermodynamics.z, faceMaterialIndex, materialTable)
    ];
    const float minimumSpecificEnthalpy = computeMinimumSpecificEnthalpyEquivalentKelvin(faceMaterial);
    const float maximumSpecificEnthalpy = computeMaximumSpecificEnthalpyEquivalentKelvin(faceMaterial);

    const float faceDepth = faceCell.depthMomentumTemperature.x;
    const float faceEnthalpyHigh = faceCell.enthalpyAndRates.x;
    const float faceEnthalpyLow = faceCell.precisionAndThermodynamics.x;
    float scale = currentScale;

    if (rawDeltaDepth > 0.0) {
        const float depthDonateHeadroom = max(0.0, faceDepth - minimumCoarseDepth) * faceMobile;
        scale = min(scale, (0.25 * depthDonateHeadroom) / rawDeltaDepth);
    }

    const float upperDemand = maximumSpecificEnthalpy * rawDeltaDepth - rawDeltaEnthalpy;
    if (upperDemand > 0.0) {
        const float upperHeadroom = max(0.0, -computeDoubleSingleProductResidual(faceEnthalpyHigh, faceEnthalpyLow, faceDepth, maximumSpecificEnthalpy)) * faceMobile;
        scale = min(scale, (0.25 * upperHeadroom) / upperDemand);
    }

    const float lowerDemand = rawDeltaEnthalpy - minimumSpecificEnthalpy * rawDeltaDepth;
    if (lowerDemand > 0.0) {
        const float lowerHeadroom = max(0.0, computeDoubleSingleProductResidual(faceEnthalpyHigh, faceEnthalpyLow, faceDepth, minimumSpecificEnthalpy)) * faceMobile;
        scale = min(scale, (0.25 * lowerHeadroom) / lowerDemand);
    }

    return clamp(scale, 0.0, 1.0);
}

float4 relaxSurfaceHaloCell(uint2 fineCoordinate, uint edgeDistance, inout float4 coarseInflow) {
    const uint eastIndex = fineCoordinate.x;
    const uint northIndex = fineCoordinate.y;
    const uint fineDomain = uniforms.fineDomainIndex;
    const uint coarseDomain = uniforms.coarseDomainIndex;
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
    const float minimumFineDepth = max(1.0e-3, min(previousDepthMeters, uniforms.fineReferenceDepthMeters * 0.15));
    const float coarseAnomalyMeters = coarseDepthMeters - uniforms.coarseReferenceDepthMeters;
    const float targetFineDepthMeters =
        max(minimumFineDepth, uniforms.fineReferenceDepthMeters + coarseAnomalyMeters);

    const float haloRamp = 1.0 - float(edgeDistance) / float(kSurfaceHaloWidth);
    const float baseBlendFactor = clamp(haloRamp * haloRamp * uniforms.boundaryBlendWeight, 0.0, 0.85);

    const float fineMobileFraction = computeMobileLiquidFraction(fineState.enthalpyAndRates.w);
    const float coarseMobileFraction = computeMobileLiquidFraction(coarseSolidFraction);
    const float minimumCoarseDepth = max(1.0e-3, uniforms.coarseReferenceDepthMeters * 0.15);

    const uint faceCoarseEast = resolveCoarseFaceIndex(
        eastIndex, uniforms.relativeOffsetEastCoarseCells, uniforms.ringMinimumEastIndex, uniforms.ringMaximumEastIndex
    );
    const uint faceCoarseNorth = resolveCoarseFaceIndex(
        northIndex, uniforms.relativeOffsetNorthCoarseCells, uniforms.ringMinimumNorthIndex, uniforms.ringMaximumNorthIndex
    );

    float exteriorRingCouplingWeight = 1.0;
    float minimumExteriorMobileDepthMeters = asfloat(0x7f7fffffu);
    if (eastIndex < kSurfaceHaloWidth) {
        const SurfaceCellState faceCell = surfaceStates[computeFlatCellIndex(coarseDomain, uniforms.ringMinimumEastIndex, faceCoarseNorth)];
        constrainExteriorFaceCoupling(faceCell, exteriorRingCouplingWeight, minimumExteriorMobileDepthMeters);
    }
    if (eastIndex >= (kDomainDimension - kSurfaceHaloWidth)) {
        const SurfaceCellState faceCell = surfaceStates[computeFlatCellIndex(coarseDomain, uniforms.ringMaximumEastIndex, faceCoarseNorth)];
        constrainExteriorFaceCoupling(faceCell, exteriorRingCouplingWeight, minimumExteriorMobileDepthMeters);
    }
    if (northIndex < kSurfaceHaloWidth) {
        const SurfaceCellState faceCell = surfaceStates[computeFlatCellIndex(coarseDomain, faceCoarseEast, uniforms.ringMinimumNorthIndex)];
        constrainExteriorFaceCoupling(faceCell, exteriorRingCouplingWeight, minimumExteriorMobileDepthMeters);
    }
    if (northIndex >= (kDomainDimension - kSurfaceHaloWidth)) {
        const SurfaceCellState faceCell = surfaceStates[computeFlatCellIndex(coarseDomain, faceCoarseEast, uniforms.ringMaximumNorthIndex)];
        constrainExteriorFaceCoupling(faceCell, exteriorRingCouplingWeight, minimumExteriorMobileDepthMeters);
    }

    const float blendFactor =
        baseBlendFactor * min(fineMobileFraction, min(coarseMobileFraction, exteriorRingCouplingWeight));

    const bool fineWasWet = previousDepthMeters > kDryDepthThresholdMeters;
    if (blendFactor > 0.0 && (fineWasWet || coarseDepthMeters > kDryDepthThresholdMeters)) {
        const float inverseFineWetDepth = fineWasWet ? (1.0 / previousDepthMeters) : 0.0;
        const float baseFineSpecificEnthalpy = previousEnthalpyHigh * inverseFineWetDepth;
        const float fineRelativeSpecificEnthalpy = previousEnthalpyLow * inverseFineWetDepth;
        const float coarseRelativeEnthalpy =
            weightSouthWest * computeDoubleSingleProductResidual(
                sampleSouthWest.enthalpyAndRates.x,
                sampleSouthWest.precisionAndThermodynamics.x,
                sampleSouthWest.depthMomentumTemperature.x,
                baseFineSpecificEnthalpy
            ) +
            weightSouthEast * computeDoubleSingleProductResidual(
                sampleSouthEast.enthalpyAndRates.x,
                sampleSouthEast.precisionAndThermodynamics.x,
                sampleSouthEast.depthMomentumTemperature.x,
                baseFineSpecificEnthalpy
            ) +
            weightNorthWest * computeDoubleSingleProductResidual(
                sampleNorthWest.enthalpyAndRates.x,
                sampleNorthWest.precisionAndThermodynamics.x,
                sampleNorthWest.depthMomentumTemperature.x,
                baseFineSpecificEnthalpy
            ) +
            weightNorthEast * computeDoubleSingleProductResidual(
                sampleNorthEast.enthalpyAndRates.x,
                sampleNorthEast.precisionAndThermodynamics.x,
                sampleNorthEast.depthMomentumTemperature.x,
                baseFineSpecificEnthalpy
            );
        // Incoming liquid fills an empty halo with the reconstructed coarse specific enthalpy.
        // The blend limits the transferred volume. The depth floor only regularizes wet-to-wet mixing.
        const float coarseRelativeSpecificEnthalpy =
            coarseRelativeEnthalpy / (fineWasWet ? safeCoarseDepth : coarseDepthMeters);
        const float proposedDepthMeters = lerp(previousDepthMeters, targetFineDepthMeters, blendFactor);
        const float rawDeltaDepth = proposedDepthMeters - previousDepthMeters;
        const float blendedRelativeSpecificEnthalpy =
            lerp(fineRelativeSpecificEnthalpy, coarseRelativeSpecificEnthalpy, blendFactor);
        const float rawDeltaEnthalpy = fineWasWet
            ? rawDeltaDepth * (baseFineSpecificEnthalpy + blendedRelativeSpecificEnthalpy) +
                previousDepthMeters * (blendedRelativeSpecificEnthalpy - fineRelativeSpecificEnthalpy)
            : rawDeltaDepth * coarseRelativeSpecificEnthalpy;

        float realizableScale = 1.0;
        if (eastIndex < kSurfaceHaloWidth) {
            const SurfaceCellState faceCell = surfaceStates[computeFlatCellIndex(coarseDomain, uniforms.ringMinimumEastIndex, faceCoarseNorth)];
            realizableScale = constrainScaleToExteriorFaceCell(realizableScale, faceCell, minimumCoarseDepth, rawDeltaDepth, rawDeltaEnthalpy);
        }
        if (eastIndex >= (kDomainDimension - kSurfaceHaloWidth)) {
            const SurfaceCellState faceCell = surfaceStates[computeFlatCellIndex(coarseDomain, uniforms.ringMaximumEastIndex, faceCoarseNorth)];
            realizableScale = constrainScaleToExteriorFaceCell(realizableScale, faceCell, minimumCoarseDepth, rawDeltaDepth, rawDeltaEnthalpy);
        }
        if (northIndex < kSurfaceHaloWidth) {
            const SurfaceCellState faceCell = surfaceStates[computeFlatCellIndex(coarseDomain, faceCoarseEast, uniforms.ringMinimumNorthIndex)];
            realizableScale = constrainScaleToExteriorFaceCell(realizableScale, faceCell, minimumCoarseDepth, rawDeltaDepth, rawDeltaEnthalpy);
        }
        if (northIndex >= (kDomainDimension - kSurfaceHaloWidth)) {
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

            const uint fineMaterialIndex = min(uint(fineState.substrateAndMaterial.y + 0.5), 127u);
            const uint fineThermodynamicMaterialIndex = resolveStoredThermodynamicMaterialIndex(
                fineState.precisionAndThermodynamics.z, fineMaterialIndex, materialTable
            );
            const GpuMaterialParameters fineMaterial = materialTable[fineThermodynamicMaterialIndex];
            float equilibratedTemperature = updatedSpecificEnthalpy;
            float equilibratedSolidFraction = fineState.enthalpyAndRates.w;
            uint equilibratedMaterialIndex = fineMaterialIndex;
            bool isFineLocked = false;
            equilibratePhaseFromEnthalpy(
                updatedSpecificEnthalpy,
                fineMaterial,
                fineThermodynamicMaterialIndex,
                equilibratedTemperature,
                equilibratedSolidFraction,
                equilibratedMaterialIndex,
                isFineLocked
            );
            equilibratedMaterialIndex = preserveDifferentiatedSolidMaterialIndex(
                fineMaterialIndex,
                fineState.enthalpyAndRates.w,
                equilibratedMaterialIndex,
                isFineLocked, materialTable
            );

            const float depthChangeMeters = updatedDepthMeters - previousDepthMeters;
            const float2 previousVelocity = previousMomentum * inverseFineWetDepth;
            const float2 coarseVelocity = float2(coarseVelocityEast, coarseVelocityNorth);
            const float blendedDepthMeters = updatedDepthMeters * (blendFactor * realizableScale);
            const float4 ringBudget = groupFluxScratch[kExteriorMomentumScratchStart + uniforms.fineDomainIndex];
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
            fineState.substrateAndMaterial.y = float(equilibratedMaterialIndex);
            fineState.precisionAndThermodynamics.x = updatedEnthalpyLow;
            fineState.precisionAndThermodynamics.z = float(fineThermodynamicMaterialIndex);
            surfaceStates[fineFlatIndex] = fineState;

            // Lockup transfers momentum to the rigid substrate. Only mobile momentum is paired by reflux.
            const float2 pairedMomentumChange = isFineLocked ? float2(0.0) : updatedMomentum - previousMomentum;
            const float coarseInflowDepth = max(-depthChangeMeters, 0.0);
            const float2 coarseInflowMomentum = isFineLocked ? float2(0.0) : previousVelocity * coarseInflowDepth;
            coarseInflow.xyz += float3(coarseInflowMomentum, coarseInflowDepth) * uniforms.targetDomainCellAreaSquareMeters;
            coarseInflow.w = max(coarseInflow.w, dot(previousVelocity, previousVelocity));
            // Pair the increment supplied to the split accumulator so that forming a single
            // floating-point enthalpy difference cannot drop a sub-resolution transfer.
            return float4(depthChangeMeters, actualDeltaEnthalpy, pairedMomentumChange) *
                uniforms.targetDomainCellAreaSquareMeters;
        }
    }
    return float4(0.0);
}

// Each group owns one exterior coarse segment. Its 8 tangential lanes cover the
// fine centers in that segment, and its normal lanes visit the 16-cell halo once.
float4 relaxSurfaceHaloSegment(uint ringIndex, uint2 threadCoordinate, inout float4 coarseInflow) {
    const uint2 ringMinimum = uint2(uniforms.ringMinimumEastIndex, uniforms.ringMinimumNorthIndex);
    const uint2 ringMaximum = uint2(uniforms.ringMaximumEastIndex, uniforms.ringMaximumNorthIndex);
    const uint2 exteriorCoordinate = resolveExteriorRingCoordinates(
        ringIndex, ringMinimum.x, ringMaximum.x, ringMinimum.y, ringMaximum.y
    );
    const bool eastOrWestFace = exteriorCoordinate.x == ringMinimum.x || exteriorCoordinate.x == ringMaximum.x;
    const bool northOrSouthFace = exteriorCoordinate.y == ringMinimum.y || exteriorCoordinate.y == ringMaximum.y;
    if (eastOrWestFace && northOrSouthFace) {
        // A diagonal exterior corner shares no face with the fine footprint.
        return float4(0.0);
    }

    const uint coarseTangent = eastOrWestFace ? exteriorCoordinate.y : exteriorCoordinate.x;
    const float tangentOffset = eastOrWestFace ? uniforms.relativeOffsetNorthCoarseCells : uniforms.relativeOffsetEastCoarseCells;
    const uint fineTangent = computeFirstFineIndexForCoarseSegment(coarseTangent, tangentOffset) + threadCoordinate.x;
    if (fineTangent >= computeFirstFineIndexForCoarseSegment(coarseTangent + 1u, tangentOffset)) {
        return float4(0.0);
    }

    const bool lowerFace = eastOrWestFace ? exteriorCoordinate.x == ringMinimum.x : exteriorCoordinate.y == ringMinimum.y;
    const uint distanceToOtherFaces = min(fineTangent, kDomainDimension - 1u - fineTangent);
    float4 transfer = float4(0.0);
    for (uint distance = threadCoordinate.y; distance < kSurfaceHaloWidth; distance += kFineCellsPerCoarseCell) {
        // Each fine corner belongs to its nearest face. East/west breaks exact ties.
        if (distance > distanceToOtherFaces || (!eastOrWestFace && distance == distanceToOtherFaces)) {
            continue;
        }
        const uint fineNormal = lowerFace ? distance : kDomainDimension - 1u - distance;
        const uint2 fineCoordinate = eastOrWestFace ? uint2(fineNormal, fineTangent) : uint2(fineTangent, fineNormal);
        transfer += relaxSurfaceHaloCell(fineCoordinate, distance, coarseInflow);
    }
    return transfer;
}
