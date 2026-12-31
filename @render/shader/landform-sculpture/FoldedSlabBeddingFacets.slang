// Clean, goosebump-free directional structural strata ledges for close-up pure-geometry Clay Mode rendering.
// Intentionally excludes isotropic pitted high-frequency micro-noise so exposed faces read as crisp sweeping
// geological planes, tilted structural benches, and silky-smooth concave debris aprons.
#pragma once

#include "landform-sculpture/FoldedSlabNoiseCommon.slang"

// Non-periodic variable-thickness directional bedding shelf transfer in [-1, 1] aligned to local dipping plane.
float evaluateCoherentStrataBench(float dippingPlaneMeters, float alongStrikeMeters, float meanBedThicknessMeters,
                                  uint seedSalt) {
    const float scaledCoordinate = dippingPlaneMeters / max(meanBedThicknessMeters, 2.0);
    const float thicknessWarp =
        evaluateSculptureValueNoise2D(float2(scaledCoordinate * 0.28, alongStrikeMeters * 0.00065), seedSalt) * 0.48;
    const float layerSignal =
        evaluateSculptureValueNoise2D(float2(scaledCoordinate + thicknessWarp, alongStrikeMeters * 0.00042),
                                      seedSalt ^ 0x51F3u);
    const float steppedShelf = layerSignal + 0.30 * sin(layerSignal * 3.8);
    return clamp(steppedShelf, -1.0, 1.0);
}

// Evaluates band-limited coherent structural bedding shelves strictly on steep exposed faces.
// Regime 0 (dendritic crest massif): tilted structural ledges + broad planar ribs on steep faces.
// Regime 1 (diffusive upland massif): restrained weathered bedding only on steep headwalls; broad uplands stay clean.
// Regime 2 (stepped block escarpments): crisp bold nearly-horizontal strata ledges along escarpment cliffs.
float evaluateCleanStructuralBeddingMeters(float2 domainHorizontalMeters, float macroElevationMeters,
                                           float rockExposure, float dipTangent, uint reliefRegimeIndex,
                                           float filterWidthMeters, out float strataPhaseOut) {
    const float rotatedAlong = domainHorizontalMeters.x * 0.8829476 + domainHorizontalMeters.y * 0.4694716;
    const float rotatedAcross = -domainHorizontalMeters.x * 0.4694716 + domainHorizontalMeters.y * 0.8829476;

    // Very broad gentle tectonic flexure keeps strata coherent over hundreds of meters without wavy clutter.
    const float flexureScale = (reliefRegimeIndex == 2u) ? 14.0 : 28.0;
    const float strataFlexureMeters =
        evaluateSculptureValueNoise2D(float2(rotatedAlong, rotatedAcross) * 0.00095, 21011u) * flexureScale;

    const float effectiveDipFactor = (reliefRegimeIndex == 2u) ? 0.08 : (dipTangent * 0.38);
    const float dippingPlaneMeters =
        macroElevationMeters * 0.62 - rotatedAcross * effectiveDipFactor + strataFlexureMeters;

    const float primaryThicknessMeters = (reliefRegimeIndex == 2u) ? 24.0 : 34.0;
    const float primaryBedding =
        evaluateCoherentStrataBench(dippingPlaneMeters, rotatedAlong, primaryThicknessMeters, 22109u);
    strataPhaseOut = primaryBedding * 0.5 + 0.5;

    const float cleanRockMask = smoothstep(0.18, 0.70, rockExposure);
    const float mesoFade = 1.0 - smoothstep(2.6, 9.5, filterWidthMeters);
    const float fineFade = 1.0 - smoothstep(0.40, 2.4, filterWidthMeters);
    if (cleanRockMask <= 0.005 || (mesoFade <= 0.001 && fineFade <= 0.001)) {
        return 0.0;
    }

    const float regimeMesoAmplitude = (reliefRegimeIndex == 2u) ? 5.6 : ((reliefRegimeIndex == 1u) ? 1.85 : 4.5);
    const float regimeFineAmplitude = (reliefRegimeIndex == 2u) ? 1.55 : ((reliefRegimeIndex == 1u) ? 0.45 : 1.15);

    float detailOffsetMeters = 0.0;
    if (mesoFade > 0.001) {
        detailOffsetMeters += primaryBedding * regimeMesoAmplitude * cleanRockMask * mesoFade;
    }
    if (fineFade > 0.001) {
        const float secondaryThicknessMeters = (reliefRegimeIndex == 2u) ? 11.5 : 15.0;
        const float secondaryBedding =
            evaluateCoherentStrataBench(dippingPlaneMeters, rotatedAlong, secondaryThicknessMeters, 24809u);
        detailOffsetMeters += secondaryBedding * regimeFineAmplitude * cleanRockMask * fineFade;
    }

    return detailOffsetMeters;
}
