// Cohesive pure-geometry 10x10 km folded-slab relief sculpture field (264 lines): curved fold coordinate frame,
// asymmetric thrust-belt envelopes, interlocking inclined structural slabs, cellular arête/trihedral-horn skeleton,
// organic branching dendritic couloirs, concave angle-of-repose talus aprons, and unified surface evaluation.
// Strictly physical-geometric mechanisms — zero named geological entities or per-material branches.
#pragma once

#include "landform-sculpture/FoldedSlabBeddingFacets.slang"

static const float foldedSlabDomainHalfExtentMeters = 5000.0;

struct FoldedSlabMacroSample {
    float elevationMeters;
    float rockExposure;
    float structuralSharpness;
    float couloirIncisionMask;
    float dipTangent;
};

struct FoldedSlabSurfaceSample {
    float3 worldPositionMeters;
    float elevationMeters;
    float rockExposure;
    float structuralSharpness;
    float couloirIncisionMask;
    float strataPhase;
    float dipTangent;
};

// Curved tectonic fold coordinate frame with exact local tangent (strike) and perpendicular (dip) axes.
FoldedSlabDomainFrame evaluateFoldedSlabDomainFrame(float2 domainHorizontalMeters) {
    // Rotate domain by 28 degrees so the primary fold belt arcs diagonally across the 10x10 km block.
    const float cosineAngle = 0.8829476;
    const float sineAngle = 0.4694716;
    const float rotatedEast = domainHorizontalMeters.x * cosineAngle + domainHorizontalMeters.y * sineAngle;
    const float rotatedSouth = -domainHorizontalMeters.x * sineAngle + domainHorizontalMeters.y * cosineAngle;

    const float primaryBend = 580.0 * sin(rotatedEast * 0.00060 + 0.25);
    const float secondaryBend = 200.0 * cos(rotatedEast * 0.00120 - 0.65);
    const float bendDerivative =
        580.0 * 0.00060 * cos(rotatedEast * 0.00060 + 0.25) - 200.0 * 0.00120 * sin(rotatedEast * 0.00120 - 0.65);

    const float warpAlong =
        evaluateSculptureFractalNoise2D(domainHorizontalMeters * 0.00020 + float2(3.7, -2.1), 2u, 1103u) * 260.0;
    const float warpAcross =
        evaluateSculptureFractalNoise2D(domainHorizontalMeters * 0.00022 + float2(-5.4, 4.3), 2u, 2311u) * 240.0;

    const float2 rotatedStrikeUnit = normalize(float2(1.0, bendDerivative));
    const float2 worldStrikeUnit = normalize(float2(
        rotatedStrikeUnit.x * cosineAngle - rotatedStrikeUnit.y * sineAngle,
        rotatedStrikeUnit.x * sineAngle + rotatedStrikeUnit.y * cosineAngle));
    const float2 worldDipUnit = float2(-worldStrikeUnit.y, worldStrikeUnit.x);

    // Clean smooth rounded-square perimeter taper so the 10x10 km range rests cleanly on a flat outer apron.
    const float2 absoluteDomain = abs(domainHorizontalMeters);
    const float roundedEdgeDistance =
        length(max(absoluteDomain - float2(3750.0, 3750.0), float2(0.0, 0.0))) +
        max(max(absoluteDomain.x, absoluteDomain.y) - 4620.0, 0.0);
    const float perimeterEnvelopeWeight = 1.0 - smoothstep(100.0, 1080.0, roundedEdgeDistance);

    FoldedSlabDomainFrame frame;
    frame.alongStrikeMeters = rotatedEast + warpAlong;
    frame.acrossStrikeMeters = rotatedSouth - (primaryBend + secondaryBend) + warpAcross;
    frame.strikeAxisUnit = worldStrikeUnit;
    frame.dipAxisUnit = worldDipUnit;
    frame.perimeterEnvelopeWeight = perimeterEnvelopeWeight;
    return frame;
}

// Asymmetric single folded thrust belt profile: broad planar dip ramp on negative side, steeper scarp on positive side.
float evaluateAsymmetricBeltProfile(float signedAcrossMeters, float dipWidthMeters, float scarpWidthMeters,
                                    float crestBevelMeters) {
    const float normalizedDistance = signedAcrossMeters < 0.0 ? (-signedAcrossMeters / max(dipWidthMeters, 1.0))
                                                              : (signedAcrossMeters / max(scarpWidthMeters, 1.0));
    const float normalizedBevel = crestBevelMeters / max(dipWidthMeters, 1.0);
    const float beveledDistance =
        sqrt(normalizedDistance * normalizedDistance + normalizedBevel * normalizedBevel) - normalizedBevel;
    const float linearProfile = saturate(1.0 - beveledDistance);
    return linearProfile * (0.70 + 0.30 * linearProfile);
}

// Evaluates three monumental staggered asymmetric thrust belts separated by wide sculpted intermontane troughs.
void evaluateFoldedBeltEnvelopeMeters(FoldedSlabDomainFrame frame, out float beltHeightMetersOut,
                                      out float beltFlankWeightOut, out float basalFloorMetersOut,
                                      out float smoothApronBaselineMetersOut) {
    const float along = frame.alongStrikeMeters;
    const float across = frame.acrossStrikeMeters;

    // Dominant central massif (~1,600 m base envelope -> soaring to ~2,150 m with tilted slabs & horns).
    const float centralCulmination =
        0.78 + 0.24 * cos(along * 0.00130 - 0.12) + 0.12 * sin(along * 0.00255 + 0.85);
    const float centralAcross = across - 120.0;
    const float centralProfile = evaluateAsymmetricBeltProfile(centralAcross, 2450.0, 1380.0, 62.0);
    const float centralHeightMeters = 1560.0 * centralProfile * saturate(centralCulmination);

    // Front foreland inclined-slab cuesta rampart separated by a broad sculpted glacial-style trough.
    const float frontCulmination = 0.72 + 0.28 * sin(along * 0.00110 + 1.05);
    const float frontAcross = across + 2680.0 - 200.0 * sin(along * 0.00085);
    const float frontProfile = evaluateAsymmetricBeltProfile(frontAcross, 1650.0, 880.0, 48.0);
    const float frontHeightMeters = 980.0 * frontProfile * saturate(frontCulmination);

    // Rear secondary serrated belt building layered far horizons.
    const float rearCulmination = 0.74 + 0.26 * cos(along * 0.00115 + 1.55);
    const float rearAcross = across - 2740.0 + 170.0 * cos(along * 0.00080);
    const float rearProfile = evaluateAsymmetricBeltProfile(rearAcross, 1850.0, 1080.0, 54.0);
    const float rearHeightMeters = 1280.0 * rearProfile * saturate(rearCulmination);

    const float combinedBelts = evaluateSmoothMaximum(
        centralHeightMeters, evaluateSmoothMaximum(frontHeightMeters, rearHeightMeters, 130.0), 150.0);

    // Clean gently undulating basal plain with zero ripples along the outer 10 km rim.
    const float basalFloorMeters =
        48.0 + 22.0 * evaluateSculptureFractalNoise2D(float2(along, across) * 0.00024, 2u, 3701u) *
                   frame.perimeterEnvelopeWeight;

    const float taperedBelts = combinedBelts * frame.perimeterEnvelopeWeight;
    beltHeightMetersOut = basalFloorMeters + taperedBelts;
    beltFlankWeightOut = smoothstep(140.0, 560.0, taperedBelts);
    basalFloorMetersOut = basalFloorMeters;

    // Wide sweeping concave angle-of-repose (~27-31 deg) basal talus apron flanking all three belts.
    const float centralApron = 680.0 * exp(-abs(centralAcross + 220.0) * 0.00072);
    const float frontApron = 420.0 * exp(-abs(frontAcross + 120.0) * 0.00095);
    const float rearApron = 500.0 * exp(-abs(rearAcross + 120.0) * 0.00085);
    const float combinedApron = max(centralApron, max(frontApron, rearApron));
    smoothApronBaselineMetersOut =
        basalFloorMeters + combinedApron * frame.perimeterEnvelopeWeight * (0.86 + 0.14 * saturate(centralCulmination));
}

// Evaluates the macro pure-geometry sculpture: interlocking bold tilted rock slabs, sharp arêtes/pyramidal horns,
// organic branching dendritic couloirs (zero parallel curtain pleats!), and smooth concave talus aprons.
FoldedSlabMacroSample evaluateFoldedSlabMacroSurface(float2 domainHorizontalMeters) {
    const FoldedSlabDomainFrame frame = evaluateFoldedSlabDomainFrame(domainHorizontalMeters);

    float beltHeightMeters = 0.0;
    float beltFlankWeight = 0.0;
    float basalFloorMeters = 48.0;
    float smoothApronBaselineMeters = 48.0;
    evaluateFoldedBeltEnvelopeMeters(frame, beltHeightMeters, beltFlankWeight, basalFloorMeters,
                                     smoothApronBaselineMeters);

    const float dipVariation =
        evaluateSculptureValueNoise2D(float2(frame.alongStrikeMeters, frame.acrossStrikeMeters) * 0.00024, 11317u);
    const float dipTangent = lerp(0.62, 0.96, dipVariation * 0.5 + 0.5);

    // 1. Bold colossal interlocking tilted rock slabs (inclined planar thrust plates leaning at ~34-44 deg).
    const float slabWarpMeters =
        evaluateSculptureValueNoise2D(float2(frame.alongStrikeMeters, frame.acrossStrikeMeters) * 0.00040, 12743u) * 145.0;
    float macroSlabHeightMeters = 0.0;
    float macroScarpEdge = 0.0;
    evaluateOverlappingTiltedSlabField(frame.alongStrikeMeters, frame.acrossStrikeMeters + slabWarpMeters,
                                       1380.0, 1020.0, 1.48, 0.44, 520.0, 14107u, macroSlabHeightMeters, macroScarpEdge);

    // Second rotated meso-slab tier adds fractured overlapping structural spurs without grid repetition.
    const float mesoAlong = frame.alongStrikeMeters * 0.951 + frame.acrossStrikeMeters * 0.309;
    const float mesoAcross = -frame.alongStrikeMeters * 0.309 + frame.acrossStrikeMeters * 0.951;
    float mesoSlabHeightMeters = 0.0;
    float mesoScarpEdge = 0.0;
    evaluateOverlappingTiltedSlabField(mesoAlong + 240.0, mesoAcross + slabWarpMeters * 0.55,
                                       640.0, 480.0, 1.32, 0.38, 225.0, 17911u, mesoSlabHeightMeters, mesoScarpEdge);

    const float combinedSlabsMeters = (macroSlabHeightMeters * 0.78 + mesoSlabHeightMeters * 0.46) * beltFlankWeight;
    const float slabBackedElevationMeters =
        evaluateSmoothMaximum(beltHeightMeters, beltHeightMeters * 0.74 + combinedSlabsMeters, 85.0) +
        (macroSlabHeightMeters * 0.22 + mesoSlabHeightMeters * 0.16 - 48.0) * beltFlankWeight;

    // 2. Branching cellular arête skeleton, trihedral pyramidal horns & oblique cross-fault spire teeth.
    const float2 cellCoordinates = float2(frame.alongStrikeMeters * 0.00054, frame.acrossStrikeMeters * 0.00072);
    const float2 cellWarp = float2(
        evaluateSculptureFractalNoise2D(cellCoordinates * 1.35 + float2(4.2, -1.7), 2u, 4919u),
        evaluateSculptureFractalNoise2D(cellCoordinates * 1.35 + float2(-2.9, 6.1), 2u, 6131u)) * 0.22;
    const CellularCrestFieldSample primaryCells = evaluateCellularCrestField2D(cellCoordinates + cellWarp, 0.82, 7417u);
    const float primaryEdge = evaluateBeveledAbsolute(primaryCells.edgeDistanceToBoundary, 0.011);
    const float primaryArete = pow(saturate(1.0 - primaryEdge * 1.48), 1.38);
    const float primaryHorn = primaryCells.tripleJunctionWeight * primaryArete;

    const float2 spurCoordinates = float2(
        frame.alongStrikeMeters * 0.00118 + frame.acrossStrikeMeters * 0.00058,
        -frame.alongStrikeMeters * 0.00058 + frame.acrossStrikeMeters * 0.00130);
    const CellularCrestFieldSample spurCells =
        evaluateCellularCrestField2D(spurCoordinates + cellWarp * 1.5, 0.84, 8837u);
    const float spurEdge = evaluateBeveledAbsolute(spurCells.edgeDistanceToBoundary, 0.014);
    const float secondarySpur = pow(saturate(1.0 - spurEdge * 1.60), 1.48);

    const float faultCoordinate =
        (frame.alongStrikeMeters * 0.90 + frame.acrossStrikeMeters * 0.44) * 0.0034 +
        evaluateSculptureValueNoise2D(cellCoordinates * 2.0, 9923u) * 0.34;
    const float spireTooth = 1.0 - 2.0 * evaluateBeveledAbsolute(frac(faultCoordinate) - 0.5, 0.036);

    const float upperMask = smoothstep(0.16, 0.80, beltFlankWeight);
    const float crestModulationMeters =
        (primaryHorn * 320.0 + primaryArete * 265.0 + secondarySpur * 110.0 - (1.0 - primaryArete) * 145.0 +
         (spireTooth - 0.50) * 120.0 * pow(primaryArete, 2.0)) * upperMask;

    const float skeletalBedrockMeters = max(slabBackedElevationMeters + crestModulationMeters, basalFloorMeters);

    // 3. Organic branching dendritic V-shaped couloirs & cirque chutes (anisotropic cellular drainage, zero parallel blinds!).
    const float2 couloirWarp = float2(
        evaluateSculptureFractalNoise2D(float2(frame.alongStrikeMeters, frame.acrossStrikeMeters) * 0.00095, 2u, 19373u),
        evaluateSculptureFractalNoise2D(float2(frame.alongStrikeMeters, frame.acrossStrikeMeters) * 0.00095 + float2(7.3, -4.1), 2u, 20411u)) * 0.32;
    const CellularCrestFieldSample primaryChuteCells = evaluateCellularCrestField2D(
        float2(frame.alongStrikeMeters * 0.00185, frame.acrossStrikeMeters * 0.00072) + couloirWarp, 0.86, 21491u);
    const CellularCrestFieldSample secondaryChuteCells = evaluateCellularCrestField2D(
        float2(frame.alongStrikeMeters * 0.0038 + frame.acrossStrikeMeters * 0.0012,
               -frame.alongStrikeMeters * 0.0012 + frame.acrossStrikeMeters * 0.0022) + couloirWarp * 1.4,
        0.88, 22699u);

    const float primaryChuteEdge = evaluateBeveledAbsolute(primaryChuteCells.edgeDistanceToBoundary, 0.018);
    const float secondaryChuteEdge = evaluateBeveledAbsolute(secondaryChuteCells.edgeDistanceToBoundary, 0.022);
    const float primaryCouloir = pow(saturate(1.0 - primaryChuteEdge * 2.55), 1.75);
    const float secondaryCouloir = pow(saturate(1.0 - secondaryChuteEdge * 2.85), 1.80);

    const float couloirAltitudeGate =
        smoothstep(260.0, 740.0, skeletalBedrockMeters) * (1.0 - 0.55 * pow(primaryArete, 2.8)) * beltFlankWeight;
    const float couloirCarveMeters = -(primaryCouloir * 125.0 + secondaryCouloir * 48.0) * couloirAltitudeGate;
    const float couloirMask = saturate(primaryCouloir * 0.85 + secondaryCouloir * 0.45) * couloirAltitudeGate;

    const float carvedBedrockMeters = max(skeletalBedrockMeters + couloirCarveMeters, basalFloorMeters);

    // 4. Sweeping silky-smooth concave talus aprons & protruding debris fans beneath dendritic couloir mouths.
    const float footslopeGate = smoothstep(100.0, 380.0, skeletalBedrockMeters) *
                                (1.0 - smoothstep(540.0, 1060.0, skeletalBedrockMeters)) * frame.perimeterEnvelopeWeight;
    const float debrisFanLobe = pow(saturate(1.0 - primaryChuteEdge * 1.45), 1.55) * footslopeGate;
    const float talusApronMeters = smoothApronBaselineMeters + debrisFanLobe * 135.0;

    // Smooth maximum cleanly buries lower couloir mouths beneath smooth concave scree cones while sharp rock erupts above.
    const float macroElevationMeters = evaluateSmoothMaximum(carvedBedrockMeters, talusApronMeters, 34.0);
    const float rockExposure = smoothstep(-6.0, 48.0, carvedBedrockMeters - talusApronMeters) * beltFlankWeight;

    const float crestSharpness = saturate(pow(primaryArete, 2.6) * 0.88 + pow(secondarySpur, 2.6) * 0.48);
    const float slabSharpness = saturate(macroScarpEdge * 0.90 + mesoScarpEdge * 0.58) * beltFlankWeight;

    FoldedSlabMacroSample result;
    result.elevationMeters = macroElevationMeters;
    result.rockExposure = rockExposure;
    result.structuralSharpness =
        saturate(max(crestSharpness, max(slabSharpness, couloirMask * 0.72)) * (0.25 + 0.75 * rockExposure));
    result.couloirIncisionMask = couloirMask;
    result.dipTangent = dipTangent;
    return result;
}

// Unified pure-geometry evaluator combining macro sculpture with band-limited close-up rock strata & fracture detail.
FoldedSlabSurfaceSample evaluateFoldedSlabSurface(float2 domainHorizontalMeters, float filterWidthMeters) {
    const FoldedSlabMacroSample macroSample = evaluateFoldedSlabMacroSurface(domainHorizontalMeters);
    float strataPhase = 0.0;
    const float detailElevationMeters = evaluateFineStructuralDetailMeters(
        domainHorizontalMeters, macroSample.elevationMeters, macroSample.rockExposure, macroSample.dipTangent,
        filterWidthMeters, strataPhase);
    const float finalElevationMeters = max(macroSample.elevationMeters + detailElevationMeters, 8.0);

    FoldedSlabSurfaceSample surfaceSample;
    surfaceSample.worldPositionMeters = float3(domainHorizontalMeters.x, finalElevationMeters, domainHorizontalMeters.y);
    surfaceSample.elevationMeters = finalElevationMeters;
    surfaceSample.rockExposure = macroSample.rockExposure;
    surfaceSample.structuralSharpness = macroSample.structuralSharpness;
    surfaceSample.couloirIncisionMask = macroSample.couloirIncisionMask;
    surfaceSample.strataPhase = strataPhase;
    surfaceSample.dipTangent = macroSample.dipTangent;
    return surfaceSample;
}

float evaluateFoldedSlabElevationMeters(float2 domainHorizontalMeters, float filterWidthMeters) {
    return evaluateFoldedSlabSurface(domainHorizontalMeters, filterWidthMeters).elevationMeters;
}
