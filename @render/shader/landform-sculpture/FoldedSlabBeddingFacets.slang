// Pure-geometry band-limited structural rock strata benches and irregular angular rock fracture facets (3 m .. 90 m).
// Uses non-periodic variable-thickness inclined bedding layers + golden-angle rotated ridged planar facets so rock
// faces read like natural fractured stone from 10 m close-up to 10 km overview with ZERO waffle/grid repetition.
#pragma once

#include "landform-sculpture/FoldedSlabNoiseCommon.slang"

struct FoldedSlabDomainFrame {
    float alongStrikeMeters;
    float acrossStrikeMeters;
    float2 strikeAxisUnit;
    float2 dipAxisUnit;
    float perimeterEnvelopeWeight;
};

// Sharp ridged planar rock facet primitive in [0, 1] with crisp angular bevel (zero orthogonal periodicity).
float evaluateAngularRockFacet(float2 coordinates, float ridgeBevel, uint seedSalt) {
    const float signedNoise = evaluateSculptureValueNoise2D(coordinates, seedSalt);
    return 1.0 - evaluateBeveledAbsolute(signedNoise, ridgeBevel);
}

// Non-periodic variable-thickness geological strata shelf signal in [-1, 1] aligned to local dip plane.
float evaluateIrregularBeddingBench(float dippingPlaneMeters, float alongStrikeMeters, float meanBedThicknessMeters,
                                    uint seedSalt) {
    const float scaledCoordinate = dippingPlaneMeters / max(meanBedThicknessMeters, 1.0);
    // Warp bed thickness irregularly along the stratigraphic column so beds alternate thick resistant & thin recessed.
    const float thicknessWarp =
        evaluateSculptureValueNoise2D(float2(scaledCoordinate * 0.42, alongStrikeMeters * 0.0018), seedSalt) * 0.65;
    const float layerSignal =
        evaluateSculptureValueNoise2D(float2(scaledCoordinate + thicknessWarp, alongStrikeMeters * 0.0009),
                                      seedSalt ^ 0x51F3u);
    // Stepped soft-clamp shelf transfer turns smooth irregular beds into flat protruding rock ledges & recessed breaks.
    const float stepped = layerSignal + 0.34 * sin(layerSignal * 4.2);
    return clamp(stepped, -1.0, 1.0);
}

// Evaluates crisp tilted structural strata ledges and irregular angular rock cleavage facets strictly on exposed rock.
float evaluateFineStructuralDetailMeters(float2 domainHorizontalMeters, float macroElevationMeters, float rockExposure,
                                         float dipTangent, float filterWidthMeters, out float strataPhaseOut) {
    const float rotatedAlong = domainHorizontalMeters.x * 0.8829476 + domainHorizontalMeters.y * 0.4694716;
    const float rotatedAcross = -domainHorizontalMeters.x * 0.4694716 + domainHorizontalMeters.y * 0.8829476;

    // Gentle tectonic strata flexure keeps bedding lines coherent across cliffs without artificial straight bands.
    const float strataFlexureMeters =
        evaluateSculptureValueNoise2D(float2(rotatedAlong, rotatedAcross) * 0.0022, 21011u) * 32.0 +
        evaluateSculptureValueNoise2D(float2(rotatedAlong, rotatedAcross) * 0.0068, 21613u) * 9.0;
    const float dippingPlaneMeters =
        macroElevationMeters * 0.44 - rotatedAcross * dipTangent * 0.50 + strataFlexureMeters;

    const float mesoBedding = evaluateIrregularBeddingBench(dippingPlaneMeters, rotatedAlong, 34.0, 22109u);
    strataPhaseOut = mesoBedding * 0.5 + 0.5;

    const float mesoFade = 1.0 - smoothstep(2.6, 10.5, filterWidthMeters);
    const float fineFade = 1.0 - smoothstep(0.40, 2.8, filterWidthMeters);
    const float microFade = 1.0 - smoothstep(0.08, 0.72, filterWidthMeters);
    if ((rockExposure <= 0.01 && fineFade <= 0.001) || (mesoFade <= 0.001 && fineFade <= 0.001)) {
        return 0.0;
    }

    float detailOffsetMeters = 0.0;

    if (rockExposure > 0.01 && mesoFade > 0.001) {
        // Broad irregular 34 m inclined strata shelves + 52 m rotated angular cliff ribs/buttress facets.
        const float2 facetCoordinatesPrimary =
            float2(rotatedAlong * 0.016, rotatedAcross * 0.022 + macroElevationMeters * 0.010);
        const float2 facetCoordinatesSecondary = float2(
            rotatedAlong * 0.024 + rotatedAcross * 0.018,
            -rotatedAlong * 0.014 + rotatedAcross * 0.028 + macroElevationMeters * 0.014);
        const float ribFacetPrimary = evaluateAngularRockFacet(facetCoordinatesPrimary, 0.06, 22993u);
        const float ribFacetSecondary = evaluateAngularRockFacet(facetCoordinatesSecondary, 0.07, 23801u);
        const float chiseledFace = evaluateSmoothMinimum(ribFacetPrimary, ribFacetSecondary, 0.14);

        detailOffsetMeters += (mesoBedding * 4.8 + (chiseledFace - 0.52) * 8.5) * rockExposure * mesoFade;
    }

    if (rockExposure > 0.01 && fineFade > 0.001) {
        // Fine 11 m irregular strata ledges + 16 m golden-angle rotated fractured stone planes (zero waffle grid!).
        const float fineBedding = evaluateIrregularBeddingBench(dippingPlaneMeters, rotatedAlong, 11.5, 24809u);
        const float2 fineCoordinatesPrimary = float2(
            rotatedAlong * 0.052 - rotatedAcross * 0.031,
            rotatedAlong * 0.026 + rotatedAcross * 0.058 + macroElevationMeters * 0.034);
        const float2 fineCoordinatesSecondary = float2(
            rotatedAlong * 0.074 + rotatedAcross * 0.062,
            -rotatedAlong * 0.055 + rotatedAcross * 0.078 - macroElevationMeters * 0.042);
        const float stonePlanePrimary = evaluateAngularRockFacet(fineCoordinatesPrimary, 0.055, 25601u);
        const float stonePlaneSecondary = evaluateAngularRockFacet(fineCoordinatesSecondary, 0.065, 26393u);
        // Domain-warped sharp cleavage intersection gives realistic chiseled rock ledges and angular spall scars.
        const float stoneBlock = evaluateSmoothMinimum(stonePlanePrimary, stonePlaneSecondary * 1.08, 0.12);

        detailOffsetMeters += (fineBedding * 1.85 + (stoneBlock - 0.50) * 3.4) * rockExposure * fineFade;
    }

    if (rockExposure > 0.01 && microFade > 0.001) {
        // 3.6 m crisp micro rock laminations & sharp angular fracture facets visible at 15-75 m rock-face close-up.
        const float microBedding = evaluateIrregularBeddingBench(dippingPlaneMeters, rotatedAlong, 3.6, 27407u);
        const float2 microCoordinates = float2(
            rotatedAlong * 0.19 + rotatedAcross * 0.13,
            -rotatedAlong * 0.14 + rotatedAcross * 0.21 + macroElevationMeters * 0.12);
        const float microFacet = evaluateAngularRockFacet(microCoordinates, 0.06, 28603u);

        detailOffsetMeters += (microBedding * 0.55 + (microFacet - 0.52) * 0.95) * rockExposure * microFade;
    }

    // Velvety smooth concave talus aprons with ultra-subtle gravitational scree flow lines only at close inspection.
    const float talusWeight = 1.0 - rockExposure;
    if (talusWeight > 0.02 && fineFade > 0.001) {
        const float apronRills =
            evaluateSculptureValueNoise2D(float2(rotatedAlong * 0.045, rotatedAcross * 0.010), 29501u);
        detailOffsetMeters += apronRills * 0.22 * talusWeight * fineFade;
    }

    return detailOffsetMeters;
}
