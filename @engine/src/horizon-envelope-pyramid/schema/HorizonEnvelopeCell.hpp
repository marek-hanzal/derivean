#pragma once

namespace derivean::engine::horizonEnvelopePyramid {

// One multi-resolution Band C spherical pyramid cell retaining exact ridge-crest maxima, trough minima, breakline
// relief contrast, signed ridge/trough convexity, and sub-cell peak offsets without box-filter attenuation.
struct HorizonEnvelopeCell {
    float maximumElevationMeters = 0.0f;
    float minimumElevationMeters = 0.0f;
    float meanElevationMeters = 0.0f;
    float dominantElevationMeters = 0.0f;
    float maximumBreaklineReliefMeters = 0.0f;
    float signedFeatureCurvatureMeters = 0.0f;
    float peakOffsetEastMeters = 0.0f;
    float peakOffsetSouthMeters = 0.0f;
};

} // namespace derivean::engine::horizonEnvelopePyramid
