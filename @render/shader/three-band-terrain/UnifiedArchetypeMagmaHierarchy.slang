// Multi-scale convective boundary-layer domain regimes (168..672 m hot upwelling pools vs. cool downwelling shield
// compression zones) and 3-tier rigid tilted crustal slabs (63 m mature shields, 28 m rafting plates, 10.5 m founder
// blocks) mirroring CPU InternalMoltenCrustHierarchy.hpp bit-for-bit with live deterministic foundering & rift drift.
// References: Solomatov (2000); Hon et al. (1994); Flynn et al. (1993); Spampinato et al. (2008); docs/credits.md.
#pragma once

#include "three-band-terrain/UnifiedArchetypeMagmaLattice.slang"

struct UnifiedMagmaConvectiveRegime {
    float upwellingIntensity;
    float upwellingPoolMask;
    float compressionIntensity;
    float mediumBreakupWeight;
    float smallFounderWeight;
    float3 macroWarpMeters;
    float3 convectiveFlowDirectionWorld;
    float3 macroNoise;
};

struct UnifiedMagmaHierarchySample {
    float slabElevationFactor;
    float subductionOverflowMask;
    float primaryInsetMeters;
    float secondaryInsetMeters;
    float secondaryEdgeDistanceMeters;
    float secondaryCrackActivation;
    float slabAgeUnit;
    float cliffRimBand;
    float upwellingIntensity;
    float upwellingPoolMask;
    float compressionIntensity;
    float3 wallDirectionWorldUnit;
    float3 plateTiltSlopeWorld;
    float3 convectiveFlowDirectionWorld;
};

float evaluateUnifiedCellHashUnit(uint2 cellHash, uint2 salt) {
    return magmaHashToUnitFloat(advanceMagmaSplitMix64(cellHash ^ salt));
}

UnifiedMagmaConvectiveRegime evaluateUnifiedMagmaConvectiveRegime(
    int3 anchorCellBase, float3 anchorFractionBase, float3 deltaWorldMeters, float3 radialUpWorldUnit, uint2 planetSeed,
    float elapsedSeconds, float clampedFootprint
) {
    const float megaVisibility = 1.0 - smoothstep(140.0, 420.0, clampedFootprint);
    const float macroVisibility = 1.0 - smoothstep(65.0, 210.0, clampedFootprint);
    const float mesoVisibility = 1.0 - smoothstep(32.0, 105.0, clampedFootprint);

    float3 megaNoise = float3(0.0, 0.0, 0.0), macroNoise = float3(0.0, 0.0, 0.0), mesoNoise = float3(0.0, 0.0, 0.0);
    if (megaVisibility > 1.0e-3) {
        megaNoise = evaluateUnifiedMagmaVectorNoiseThreeDimensional(
            anchorCellBase, anchorFractionBase, deltaWorldMeters, 1, 64, 672.0,
            planetSeed ^ uint2(0x454E4333u, 0x4D4F4C54u)) * megaVisibility;
    }
    const float3 warpedMacroDelta = deltaWorldMeters + 38.0 * megaNoise;
    if (macroVisibility > 1.0e-3) {
        macroNoise = evaluateUnifiedMagmaVectorNoiseThreeDimensional(
            anchorCellBase, anchorFractionBase, warpedMacroDelta, 1, 32, 336.0,
            planetSeed ^ uint2(0x454E4331u, 0x4D4F4C54u)) * macroVisibility;
    }
    if (mesoVisibility > 1.0e-3) {
        mesoNoise = evaluateUnifiedMagmaVectorNoiseThreeDimensional(
            anchorCellBase, anchorFractionBase, warpedMacroDelta, 1, 16, 168.0,
            planetSeed ^ uint2(0x454E4332u, 0x4D4F4C54u)) * mesoVisibility;
    }

    const float convectivePulse =
        0.048 * sin(elapsedSeconds * 0.24 + (macroNoise.y - mesoNoise.z) * 4.5) * macroVisibility;
    const float convectiveDomeSignal =
        0.52 * macroNoise.x + 0.34 * mesoNoise.y + 0.14 * megaNoise.x + convectivePulse;
    const float spreadingLeadDistance = abs(macroNoise.z + 0.42 * mesoNoise.x);
    const float spreadingLeadBand =
        (1.0 - smoothstep(0.03, 0.21, spreadingLeadDistance)) *
        smoothstep(-0.22, 0.35, macroNoise.y + 0.35 * megaNoise.z);

    const float upwellingIntensity =
        saturate(max(smoothstep(0.14, 0.62, convectiveDomeSignal), 0.88 * spreadingLeadBand));
    const float3 rawFlow = cross(macroNoise + 0.45 * mesoNoise + float3(0.25, -0.15, 0.35), radialUpWorldUnit);
    const float flowLength = length(rawFlow);

    UnifiedMagmaConvectiveRegime regime;
    regime.upwellingIntensity = upwellingIntensity;
    regime.upwellingPoolMask = saturate(max(
        smoothstep(0.38, 0.72, convectiveDomeSignal), 0.90 * smoothstep(0.66, 0.94, spreadingLeadBand)));
    regime.compressionIntensity =
        (1.0 - smoothstep(-0.36, 0.16, convectiveDomeSignal)) * (1.0 - 0.85 * spreadingLeadBand);
    regime.mediumBreakupWeight = smoothstep(-0.18, 0.22, convectiveDomeSignal + 0.46 * spreadingLeadBand);
    regime.smallFounderWeight = smoothstep(0.24, 0.62, upwellingIntensity);
    regime.macroWarpMeters = 5.40 * mesoNoise;
    regime.convectiveFlowDirectionWorld = flowLength > 1.0e-4 ? (rawFlow / flowLength) : float3(1.0, 0.0, 0.0);
    regime.macroNoise = macroNoise;
    return regime;
}

float evaluateUnifiedRigidSlabTilt(
    float3 localCellOffsetMeters, float3 radialUpWorldUnit, uint2 cellHash, float maximumSlopeTangent,
    float plateRadiusReferenceMeters, float elapsedSeconds, out float3 tiltSlopeWorldOut
) {
    const float3 rawTilt = magmaHashToSignedTriple(advanceMagmaSplitMix64(cellHash ^ uint2(0xD192ED03u, 0xD1B54A32u)));
    const float3 tangentTilt = rawTilt - radialUpWorldUnit * dot(rawTilt, radialUpWorldUnit);
    const float tangentLength = length(tangentTilt);
    if (tangentLength <= 1.0e-5) {
        tiltSlopeWorldOut = float3(0.0, 0.0, 0.0);
        return 0.0;
    }
    const float3 tiltDirectionUnit = tangentTilt / tangentLength;
    const float baseMagnitude = 0.52 + 0.48 * evaluateUnifiedCellHashUnit(cellHash, uint2(0x7F4A7C15u, 0x9E3779B9u));
    const float phaseRadians = 6.2831853 * evaluateUnifiedCellHashUnit(cellHash, uint2(0xA24BAED4u, 0x963EE407u));
    const float effectiveSlope =
        maximumSlopeTangent * baseMagnitude * (1.0 + 0.16 * sin(elapsedSeconds * 0.42 + phaseRadians));
    tiltSlopeWorldOut = tiltDirectionUnit * effectiveSlope;
    const float signedProjectionMeters =
        clamp(dot(localCellOffsetMeters, tiltDirectionUnit), -plateRadiusReferenceMeters, plateRadiusReferenceMeters);
    return clamp(signedProjectionMeters * effectiveSlope, -1.65, 1.55);
}

UnifiedMagmaHierarchySample evaluateUnifiedMagmaHierarchy(
    int3 anchorCellBase, float3 anchorFractionBase, float3 deltaWorldMeters, float3 radialUpWorldUnit,
    UnifiedMagmaConvectiveRegime regime, float3 domainWarp, float3 roughnessNoise, uint2 planetSeed,
    float elapsedSeconds, float riftOpenness, float clampedFootprint, float mediumVisibility, float founderVisibility
) {
    const uint2 buoyancySalt = uint2(0xA24BAED4u, 0x963EE407u);
    const uint2 ageSalt = uint2(0x27220A95u, 0x517CC1B7u);
    const UnifiedMagmaVoronoiCellHit shieldHit = evaluateUnifiedMagmaVoronoiCell(
        anchorCellBase, anchorFractionBase, deltaWorldMeters + regime.macroWarpMeters + 1.40 * domainWarp, 1, 6, 63.0,
        planetSeed ^ uint2(0x54454E30u, 0x004D4F4Cu));
    const float shieldFractureBias = evaluateUnifiedCellHashUnit(shieldHit.cellHash, uint2(0x963EE407u, 0xA24BAED4u));
    const float effectiveMediumBreakup =
        saturate(smoothstep(0.16, 0.60, regime.mediumBreakupWeight + 0.24 * (shieldFractureBias - 0.5))) *
        mediumVisibility;

    const float riftModulation = 0.78 + 0.44 * (0.5 + 0.5 * roughnessNoise.z);
    const float shieldPhase = 6.2831853 * evaluateUnifiedCellHashUnit(shieldHit.cellHash, buoyancySalt);
    const float riftBreath = 1.0 + (0.14 + 0.22 * regime.upwellingIntensity) * sin(elapsedSeconds * 0.46 + shieldPhase);
    const float regimeRiftMultiplier = lerp(0.58, 1.38, regime.upwellingIntensity) * riftModulation;
    const float poolErosionMeters = 7.8 * regime.upwellingPoolMask * riftOpenness *
                                    (1.0 + 0.14 * sin(elapsedSeconds * 0.36 + regime.macroNoise.x * 5.0));

    const float shieldInsetMeters =
        shieldHit.edgeDistanceMeters - (1.15 * 1.08 * regimeRiftMultiplier * riftOpenness * riftBreath + poolErosionMeters);
    const float shieldSlabFactor = smoothstep(0.0, max(0.72, 1.40 * clampedFootprint), shieldInsetMeters);
    float3 shieldTiltSlopeWorld = float3(0.0, 0.0, 0.0);
    const float shieldTiltMeters = evaluateUnifiedRigidSlabTilt(
        shieldHit.localCellOffsetMeters, radialUpWorldUnit, shieldHit.cellHash, 0.195, 26.46, elapsedSeconds,
        shieldTiltSlopeWorld);
    const float shieldBuoyancyUnit = 2.0 * evaluateUnifiedCellHashUnit(shieldHit.cellHash, buoyancySalt) - 1.0;
    const float shieldAgeUnit = saturate(0.55 + 0.45 * evaluateUnifiedCellHashUnit(shieldHit.cellHash, ageSalt));

    float carvedMediumSlabFactor = 1.0, raftInsetMeters = shieldInsetMeters, raftTiltMeters = shieldTiltMeters;
    float raftBuoyancyUnit = shieldBuoyancyUnit, raftAgeUnit = shieldAgeUnit;
    float3 raftTiltSlopeWorld = shieldTiltSlopeWorld, activeWallDirectionWorld = shieldHit.wallDirectionWorldUnit;
    if (effectiveMediumBreakup > 1.0e-3) {
        const UnifiedMagmaVoronoiCellHit raftHit = evaluateUnifiedMagmaVoronoiCell(
            anchorCellBase, anchorFractionBase, deltaWorldMeters + 1.85 * domainWarp, 3, 8, 28.0,
            planetSeed ^ uint2(0x54454E31u, 0x004D4F4Cu));
        const float raftPhase = 6.2831853 * evaluateUnifiedCellHashUnit(raftHit.cellHash, buoyancySalt);
        raftInsetMeters =
            raftHit.edgeDistanceMeters -
            (1.15 * regimeRiftMultiplier * riftOpenness * (1.0 + 0.22 * sin(elapsedSeconds * 0.54 + raftPhase)) +
             0.80 * poolErosionMeters);
        carvedMediumSlabFactor =
            1.0 - effectiveMediumBreakup * (1.0 - smoothstep(0.0, max(0.58, 1.35 * clampedFootprint), raftInsetMeters));
        raftTiltMeters = evaluateUnifiedRigidSlabTilt(
            raftHit.localCellOffsetMeters, radialUpWorldUnit, raftHit.cellHash, 0.285, 13.44, elapsedSeconds,
            raftTiltSlopeWorld);
        raftBuoyancyUnit = 2.0 * evaluateUnifiedCellHashUnit(raftHit.cellHash, buoyancySalt) - 1.0;
        raftAgeUnit = saturate(0.22 + 0.72 * evaluateUnifiedCellHashUnit(raftHit.cellHash, ageSalt));
        if (raftInsetMeters < shieldInsetMeters) {
            activeWallDirectionWorld =
                normalize(lerp(activeWallDirectionWorld, raftHit.wallDirectionWorldUnit, effectiveMediumBreakup));
        }
    }

    float founderSlabFactor = 1.0, founderTiltMeters = 0.0, founderBuoyancyUnit = 0.0, founderAgeUnit = 0.24;
    float3 founderTiltSlopeWorld = float3(0.0, 0.0, 0.0);
    float secondaryEdgeDistanceMeters = 10.0, secondaryInsetMeters = 10.0;
    const float founderActivation = saturate(regime.smallFounderWeight * founderVisibility);
    if (founderVisibility > 1.0e-3) {
        const UnifiedMagmaVoronoiCellHit founderHit = evaluateUnifiedMagmaVoronoiCell(
            anchorCellBase, anchorFractionBase, deltaWorldMeters + 0.55 * domainWarp, 1, 1, 10.5,
            planetSeed ^ uint2(0x54454E32u, 0x004D4F4Cu));
        secondaryEdgeDistanceMeters = founderHit.edgeDistanceMeters;
        const float founderPhase = 6.2831853 * evaluateUnifiedCellHashUnit(founderHit.cellHash, buoyancySalt);
        secondaryInsetMeters =
            founderHit.edgeDistanceMeters -
            (1.15 * 0.70 * riftModulation * riftOpenness * (1.0 + 0.26 * sin(elapsedSeconds * 0.64 + founderPhase)) +
             0.32 * poolErosionMeters);
        founderSlabFactor =
            1.0 - founderActivation * (1.0 - smoothstep(0.0, max(0.40, 1.30 * clampedFootprint), secondaryInsetMeters));
        founderTiltMeters = evaluateUnifiedRigidSlabTilt(
            founderHit.localCellOffsetMeters, radialUpWorldUnit, founderHit.cellHash, 0.30, 5.775, elapsedSeconds,
            founderTiltSlopeWorld);
        founderBuoyancyUnit = 2.0 * evaluateUnifiedCellHashUnit(founderHit.cellHash, buoyancySalt) - 1.0;
        founderAgeUnit = saturate(0.14 + 0.40 * evaluateUnifiedCellHashUnit(founderHit.cellHash, ageSalt));
        if (founderActivation > 0.25 && secondaryInsetMeters < min(shieldInsetMeters, raftInsetMeters)) {
            activeWallDirectionWorld =
                normalize(lerp(activeWallDirectionWorld, founderHit.wallDirectionWorldUnit, founderActivation));
        }
    }

    const float combinedBuoyancy =
        lerp(lerp(shieldBuoyancyUnit, raftBuoyancyUnit, effectiveMediumBreakup), founderBuoyancyUnit, founderActivation);
    const float combinedTiltMeters =
        lerp(lerp(shieldTiltMeters, raftTiltMeters, effectiveMediumBreakup), founderTiltMeters, founderActivation);
    const float3 combinedTiltSlope =
        lerp(lerp(shieldTiltSlopeWorld, raftTiltSlopeWorld, effectiveMediumBreakup), founderTiltSlopeWorld, founderActivation);
    const float slabAgeUnit = saturate(
        lerp(lerp(shieldAgeUnit, raftAgeUnit, effectiveMediumBreakup), founderAgeUnit, founderActivation) *
            (1.0 - 0.30 * regime.upwellingIntensity) +
        0.18 * regime.compressionIntensity + 0.08 * sin(elapsedSeconds * 0.38 + shieldPhase));

    const float activeInset = lerp(shieldInsetMeters, min(shieldInsetMeters, raftInsetMeters), effectiveMediumBreakup);
    const float resolvedInset = lerp(activeInset, min(activeInset, secondaryInsetMeters), founderActivation);
    const float rimNormalized = (resolvedInset - 1.98) / 2.00;
    const float rimPressureRidge =
        abs(rimNormalized) < 1.0 ? ((1.0 - rimNormalized * rimNormalized) * (1.0 - rimNormalized * rimNormalized)) : 0.0;
    const float liveHeaveOffset = 0.36 * sin(elapsedSeconds * 0.52 + shieldPhase + regime.macroNoise.y * 4.0);
    const float rawTiltedSlabTop =
        lerp(lerp(1.90, 1.45, effectiveMediumBreakup), 0.72, founderActivation) + 0.46 * combinedBuoyancy +
        combinedTiltMeters + liveHeaveOffset - 0.52 * regime.upwellingIntensity - 0.65 * regime.upwellingPoolMask +
        0.78 * regime.compressionIntensity * (0.45 + 0.55 * rimPressureRidge) +
        0.36 * roughnessNoise.x + 0.48 * rimPressureRidge;

    const float poolMeltoutSuppression = 1.0 - smoothstep(0.60, 0.92, regime.upwellingPoolMask) * riftOpenness;
    const float subductionOverflowMask = (1.0 - smoothstep(-0.82, 0.24, rawTiltedSlabTop)) * riftOpenness;
    const float slabElevationFactor = saturate(
        shieldSlabFactor * carvedMediumSlabFactor * founderSlabFactor * poolMeltoutSuppression *
        (1.0 - 0.88 * subductionOverflowMask));

    UnifiedMagmaHierarchySample sample;
    sample.slabElevationFactor = slabElevationFactor;
    sample.subductionOverflowMask = subductionOverflowMask;
    sample.primaryInsetMeters = resolvedInset;
    sample.secondaryInsetMeters = secondaryInsetMeters;
    sample.secondaryEdgeDistanceMeters = secondaryEdgeDistanceMeters;
    sample.secondaryCrackActivation =
        max(founderActivation, smoothstep(0.10, 0.55, roughnessNoise.z) * (0.45 + 0.55 * (1.0 - slabAgeUnit)));
    sample.slabAgeUnit = slabAgeUnit;
    sample.cliffRimBand = 4.0 * slabElevationFactor * (1.0 - slabElevationFactor);
    sample.upwellingIntensity = regime.upwellingIntensity;
    sample.upwellingPoolMask = regime.upwellingPoolMask;
    sample.compressionIntensity = regime.compressionIntensity;
    sample.wallDirectionWorldUnit = activeWallDirectionWorld;
    sample.plateTiltSlopeWorld = combinedTiltSlope;
    sample.convectiveFlowDirectionWorld = regime.convectiveFlowDirectionWorld;
    return sample;
}
