#pragma once

namespace derivean::application::ui {

inline constexpr double elasticSampleAgeSeconds = 600.0;
inline constexpr double elasticSampleSideMeters = 0.01;
inline constexpr double elasticSampleCrossSectionSquareMeters = elasticSampleSideMeters * elasticSampleSideMeters;
inline constexpr double elasticSampleReferenceStressPascals = 1e6;
inline constexpr double elasticSampleReferenceForceNewtons =
    elasticSampleReferenceStressPascals * elasticSampleCrossSectionSquareMeters;

} // namespace derivean::application::ui
