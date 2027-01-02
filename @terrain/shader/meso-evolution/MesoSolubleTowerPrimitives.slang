// Pure physical-geometric Guilin / Li-style soluble tower-karst (fenglin) primitives & organic variable-width
// meandering floodplain watercourse: 34..42 tall (185..375 m) sculpted rocky-buttressed sugarloaf carbonate towers &
// 2..3 peak clusters (54..66 deg clean flanks, concave talus skirts, ZERO organ-pipe grid aliasing, ZERO fused ridge
// mass) rising directly from a wide silky-flat alluviated valley floor. Strictly <= 250 lines, zero abbreviations.
#pragma once

#include "landform-sculpture/FoldedSlabNoiseCommon.slang"
#include "meso-evolution/MesoEvolutionTypes.slang"

// Organic Kinoshita-skewed asymmetric meandering watercourse centerline East coordinate (varying bend radii).
float evaluateSolubleValleyChannelAxisEastMeters(float southMeters, uint seedSalt) {
    const float regionalDriftEast = 440.0 - southMeters * 0.06;
    const float primaryPhaseWarp =
        evaluateSimplexNoiseWithGradient2D(float2(southMeters * 0.00022 + 1.4, 2.9), seedSalt ^ 0x2291u).x * 1.25;
    const float secondaryPhaseWarp =
        evaluateSimplexNoiseWithGradient2D(float2(southMeters * 0.00038 - 2.3, 4.1), seedSalt ^ 0x5C83u).x * 0.90;
    const float broadPhase = southMeters * 0.00096 + primaryPhaseWarp;
    const float skewedBroadSwing = sin(broadPhase + 0.36 * cos(broadPhase)) * 630.0;
    const float tightPhase = southMeters * 0.00172 + secondaryPhaseWarp + 0.92;
    const float asymmetricSecondarySwing = sin(tightPhase - 0.24 * sin(tightPhase)) * 245.0;
    const float organicDrift =
        evaluateSimplexNoiseWithGradient2D(float2(southMeters * 0.00040 + 3.1, -1.7), seedSalt ^ 0x89D5u).x * 210.0;
    return regionalDriftEast + skewedBroadSwing + asymmetricSecondarySwing + organicDrift;
}

// Evaluates variable channel half-width, bend curvature, asymmetric bank profile, and emergent braided gravel bars.
void evaluateSolubleFloodplainChannelProfile(float2 domainHorizontalMeters, uint seedSalt,
                                             out float waterCarveDepthMetersOut, out float gravelBarLiftMetersOut,
                                             out float channelClearanceMaskOut) {
    const float stepMeters = 240.0;
    const float axisCenter = evaluateSolubleValleyChannelAxisEastMeters(domainHorizontalMeters.y, seedSalt);
    const float axisNorth = evaluateSolubleValleyChannelAxisEastMeters(domainHorizontalMeters.y - stepMeters, seedSalt);
    const float axisSouth = evaluateSolubleValleyChannelAxisEastMeters(domainHorizontalMeters.y + stepMeters, seedSalt);
    const float curvature = (axisNorth + axisSouth - 2.0 * axisCenter) / (stepMeters * stepMeters);
    const float bendIntensity = saturate(abs(curvature) * 1250.0);

    const float reachWidthNoise =
        evaluateSimplexNoiseWithGradient2D(float2(domainHorizontalMeters.y * 0.00054 + 1.9, -2.7), seedSalt ^ 0x71E9u)
                .x *
            0.5 +
        0.5;
    const float downstreamWidening = lerp(0.86, 1.18, smoothstep(-4400.0, 4200.0, domainHorizontalMeters.y));
    const float channelHalfWidthMeters =
        clamp(lerp(130.0, 295.0, reachWidthNoise) * lerp(1.10, 0.76, bendIntensity * 0.52) * downstreamWidening, 118.0,
              325.0);

    const float signedOffsetMeters = domainHorizontalMeters.x - axisCenter;
    const float lateralDistanceMeters = abs(signedOffsetMeters);
    const float normalizedSigned = clamp(signedOffsetMeters / max(channelHalfWidthMeters * 1.4, 120.0), -1.0, 1.0);
    const float smoothBend = clamp(curvature * 1450.0, -1.0, 1.0);
    const float outerBankWeight = smoothstep(-0.72, 0.72, -normalizedSigned * smoothBend);
    const float innerEdgeRatio = lerp(0.46, 0.74, outerBankWeight);
    const float outerEdgeRatio = lerp(1.48, 1.04, outerBankWeight);
    const float channelProfile =
        1.0 - smoothstep(channelHalfWidthMeters * innerEdgeRatio, channelHalfWidthMeters * outerEdgeRatio,
                         lateralDistanceMeters);

    // Clearly visible emergent braided gravel point-bars & mid-channel bars inside wide sweeping bends!
    const float wideReachGate = smoothstep(165.0, 255.0, channelHalfWidthMeters);
    const float barOffsetMeters = -sign(smoothBend + 1.0e-4) * channelHalfWidthMeters * 0.34;
    const float barDistance = abs(signedOffsetMeters - barOffsetMeters);
    const float barPatchNoise = smoothstep(
        0.38, 0.72,
        evaluateSimplexNoiseWithGradient2D(float2(domainHorizontalMeters.y * 0.00078 + 2.3, 1.1), seedSalt ^ 0xA41Bu)
                .x *
                0.5 +
            0.5);
    const float braidedPointBarMask =
        (1.0 - smoothstep(28.0, channelHalfWidthMeters * 0.48, barDistance)) * wideReachGate * barPatchNoise *
        smoothstep(0.12, 0.55, bendIntensity);

    waterCarveDepthMetersOut = max(channelProfile * 24.0 - braidedPointBarMask * 21.5, 0.0);
    gravelBarLiftMetersOut = braidedPointBarMask * 3.8;
    channelClearanceMaskOut =
        1.0 - smoothstep(channelHalfWidthMeters * 1.05, channelHalfWidthMeters * 1.95, lateralDistanceMeters);
}

// Smooth, scalloped western limestone plateau boundary (> 0 on plateau, < 0 on wide tower floodplain).
float evaluateWesternCarbonatePlateauSignedMeters(float2 domainHorizontalMeters, uint seedSalt) {
    const float2 warp = float2(
        evaluateSimplexFractalNoise2D(domainHorizontalMeters * 0.00028 + float2(1.4, -2.2), 3u, seedSalt ^ 0x31A7u),
        evaluateSimplexFractalNoise2D(domainHorizontalMeters * 0.00028 + float2(-2.9, 1.8), 3u, seedSalt ^ 0x74C9u)) *
                        640.0;
    const float2 warpedMeters = domainHorizontalMeters + warp;
    return -warpedMeters.x * 0.92 + warpedMeters.y * 0.12 - 1280.0;
}

// Evaluates ONE proud, tall, sculpted rocky-buttressed Guilin sugarloaf carbonate tower (54..66 deg clean flanks,
// subtle rocky buttress shoulders, asymmetrical domed/conical limestone crown, concave talus skirt — ZERO smooth
// gumdrop look and ZERO vertical organ-pipe grid striping!).
float evaluateSingleSugarloafTowerMeters(float2 domainHorizontalMeters, float2 towerCenterMeters,
                                         float baseRadiusMeters, float peakHeightMeters, float azimuthRadians,
                                         float aspectRatio, float domeExponent, uint seedSalt) {
    const float2 offsetMeters = domainHorizontalMeters - towerCenterMeters;
    const float maxReachMeters = baseRadiusMeters * 1.56;
    if (dot(offsetMeters, offsetMeters) >= maxReachMeters * maxReachMeters) {
        return 0.0;
    }

    const float cosineAngle = cos(azimuthRadians);
    const float sineAngle = sin(azimuthRadians);
    const float2 rotatedOffset = float2(offsetMeters.x * cosineAngle + offsetMeters.y * sineAngle,
                                        -offsetMeters.x * sineAngle + offsetMeters.y * cosineAngle);
    const float2 ellipticalOffset = float2(rotatedOffset.x / max(aspectRatio, 0.7), rotatedOffset.y * aspectRatio);

    // Broad sculptural 3-lobe / 4-lobe limestone rock-buttress ribs + low-frequency warp (zero grid organ pipes!).
    const float polarAngle = atan2(ellipticalOffset.y, ellipticalOffset.x);
    const float buttressPhase = float(seedSalt & 0xFFu) * 0.0245;
    const float rockButtressLobes =
        (cos(polarAngle * 3.0 + buttressPhase) * 0.085 + cos(polarAngle * 5.0 - buttressPhase * 1.7) * 0.042) *
        smoothstep(0.14, 0.72, length(ellipticalOffset) / max(baseRadiusMeters, 90.0));
    const float organicPlanWarp =
        evaluateSimplexFractalNoise2D(domainHorizontalMeters * 0.0020 + towerCenterMeters * 0.0007, 2u,
                                      seedSalt ^ 0x3E41u) *
        0.135;
    const float normalizedRadius =
        length(ellipticalOffset) / max(baseRadiusMeters, 90.0) + rockButtressLobes + organicPlanWarp;
    if (normalizedRadius >= 1.44) {
        return 0.0;
    }

    // Proud steep sugarloaf / beehive silhouette (~55..66 deg clean rocky flanks tapering gracefully to crown!).
    const float coreBody =
        evaluateSafeMesoNonNegativePower(1.0 - smoothstep(0.02, 1.00, normalizedRadius), domeExponent);
    const float concaveTalusSkirt =
        0.16 * evaluateSafeMesoNonNegativePower(1.0 - smoothstep(0.62, 1.38, normalizedRadius), 2.10);
    const float combinedProfile = evaluateSmoothMaximumZeroPreserving(coreBody, concaveTalusSkirt, 0.075);

    // Sculpted rocky limestone crown crags & subtle broad bedding facets (eliminates smooth gumdrop/Hershey-kiss look!).
    const float3 crownFacets = evaluateErodedRidgedMultifractal2D(
        domainHorizontalMeters + towerCenterMeters * 0.15, 0.0029, 2u, 2.02, 0.48, 0.22, 0.68, 0.16, 0.34,
        seedSalt ^ 0x91D3u);
    const float rockArticulation = lerp(1.0, 0.83 + 0.30 * crownFacets.x, smoothstep(0.22, 0.80, coreBody));
    return combinedProfile * peakHeightMeters * rockArticulation;
}

// Deterministic 3x3 jittered field of 34..42 tall (195..388 m) standalone & 2..3 peak clustered Guilin fenglin
// sugarloaf towers rising directly from the flat alluviated valley floor (zero sliced domain-edge towers!).
float evaluateIsolatedSolubleTowerFieldMeters(float2 domainHorizontalMeters, uint seedSalt) {
    const float cellSpacingMeters = 785.0;
    const float2 gridCoordinate = domainHorizontalMeters / cellSpacingMeters;
    const int2 baseCell = int2(floor(gridCoordinate));
    float maximumTowerMeters = 0.0;

    [unroll]
    for (int offsetY = -1; offsetY <= 1; ++offsetY) {
        [unroll]
        for (int offsetX = -1; offsetX <= 1; ++offsetX) {
            const int2 cellIndex = baseCell + int2(offsetX, offsetY);
            const float2 jitter = hashLatticeCellUnitPair(cellIndex, seedSalt ^ 0x4A17u);
            const float2 towerCenter = (float2(cellIndex) + float2(0.14, 0.14) + jitter * 0.72) * cellSpacingMeters;

            if (towerCenter.x < -1340.0 || towerCenter.x > 3950.0 || abs(towerCenter.y) > 3960.0) {
                continue;
            }
            if (evaluateWesternCarbonatePlateauSignedMeters(towerCenter, seedSalt) > -135.0) {
                continue;
            }
            // Open selective flat emerald floodplain meadows (~22% empty cells) for natural Guilin clustering rhythm!
            if (hashLatticeCellUnit(cellIndex, seedSalt ^ 0x7C23u) < 0.22) {
                continue;
            }
            const float channelCenterEast = evaluateSolubleValleyChannelAxisEastMeters(towerCenter.y, seedSalt);
            const float baseRadiusMeters = lerp(215.0, 340.0, hashLatticeCellUnit(cellIndex, seedSalt ^ 0x91B5u));
            if (abs(towerCenter.x - channelCenterEast) < baseRadiusMeters * 0.88 + 235.0) {
                continue;
            }

            const float edgeFadeFactor =
                (1.0 - smoothstep(3220.0, 4000.0, towerCenter.x)) *
                (1.0 - smoothstep(3300.0, 4020.0, abs(towerCenter.y)));
            const float rawHeightMeters = lerp(
                205.0, 388.0, evaluateSafeMesoNonNegativePower(hashLatticeCellUnit(cellIndex, seedSalt ^ 0xB53Du), 0.76));
            const float peakHeightMeters = rawHeightMeters * lerp(0.58, 1.0, edgeFadeFactor);
            const float azimuthRadians = hashLatticeCellUnit(cellIndex, seedSalt ^ 0xD247u) * 3.14159265;
            const float aspectRatio = lerp(1.06, 1.38, hashLatticeCellUnit(cellIndex, seedSalt ^ 0xE619u));
            const float domeExponent = lerp(0.66, 0.94, hashLatticeCellUnit(cellIndex, seedSalt ^ 0xF12Bu));
            const uint towerSeed = seedSalt ^ uint(cellIndex.x * 73856093) ^ uint(cellIndex.y * 19349663);

            const float primaryTowerMeters = evaluateSingleSugarloafTowerMeters(
                domainHorizontalMeters, towerCenter, baseRadiusMeters, peakHeightMeters, azimuthRadians, aspectRatio,
                domeExponent, towerSeed);
            maximumTowerMeters = evaluateSmoothMaximumZeroPreserving(maximumTowerMeters, primaryTowerMeters, 8.0);

            // ~46% of tower sites spawn a distinct companion sugarloaf peak (iconic 2-peak Guilin clusters!).
            const float clusterRoll = hashLatticeCellUnit(cellIndex, seedSalt ^ 0x5E83u);
            if (clusterRoll > 0.54) {
                const float companionAngle = hashLatticeCellUnit(cellIndex, seedSalt ^ 0x6A39u) * 6.283185307;
                const float companionSpacing = baseRadiusMeters * lerp(1.06, 1.36, clusterRoll);
                const float2 companionCenter =
                    towerCenter + float2(cos(companionAngle), sin(companionAngle)) * companionSpacing;
                const float companionChannelDistance =
                    abs(companionCenter.x - evaluateSolubleValleyChannelAxisEastMeters(companionCenter.y, seedSalt));
                if (companionCenter.x < 3960.0 && abs(companionCenter.y) < 3960.0 &&
                    companionChannelDistance > baseRadiusMeters * 0.72 + 225.0 &&
                    evaluateWesternCarbonatePlateauSignedMeters(companionCenter, seedSalt) < -180.0) {
                    const float companionRadius = baseRadiusMeters * lerp(0.64, 0.84, clusterRoll);
                    const float companionHeight = peakHeightMeters * lerp(0.58, 0.82, (clusterRoll - 0.54) / 0.46);
                    const float companionTowerMeters = evaluateSingleSugarloafTowerMeters(
                        domainHorizontalMeters, companionCenter, companionRadius, companionHeight,
                        azimuthRadians + 0.92, lerp(1.05, 1.30, clusterRoll), lerp(0.70, 0.96, clusterRoll),
                        towerSeed ^ 0xA5A5u);
                    maximumTowerMeters =
                        evaluateSmoothMaximumZeroPreserving(maximumTowerMeters, companionTowerMeters, 10.0);
                }
            }
        }
    }
    return maximumTowerMeters;
}
