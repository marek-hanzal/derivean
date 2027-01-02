#pragma once

#include <cstddef>
#include <cstdint>
#include <string_view>

namespace derivean::application::planetTour {

inline constexpr std::uint32_t planetTourReportSchemaVersion = 1U;
inline constexpr std::string_view planetTourCanonicalName = "seed42-planet-tour-10-stops";

inline constexpr std::size_t planetTourStopCount = 10U;
inline constexpr std::uint32_t planetTourGridColumnCount = 5U;
inline constexpr std::uint32_t planetTourGridRowCount = 2U;

inline constexpr std::uint64_t planetTourDefaultSeed = 42U;
inline constexpr unsigned planetTourDefaultSurfaceRefinements = 6U;
inline constexpr std::uint64_t planetTourPlanetStepCount = 4'568U;
inline constexpr std::uint64_t planetTourPlanetTargetStep = 4'568U;
inline constexpr double planetTourMantlePotentialTemperatureKelvin = 1'620.0;

inline constexpr std::uint32_t planetTourDefaultTileWidthPixels = 640U;
inline constexpr std::uint32_t planetTourDefaultTileHeightPixels = 360U;
inline constexpr std::uint32_t planetTourDefaultWarmupFrameCount = 12U;
inline constexpr std::uint32_t planetTourMaximumWarmupFrameCount = 96U;
inline constexpr std::uint32_t planetTourLiveTimeWarmupFrameCount = 4U;
inline constexpr double planetTourStepDeltaSeconds = 1.0 / 60.0;

// Deterministic Jolt collision grounding, jump-catch, and short-walk fall-through probe thresholds.
inline constexpr std::uint32_t joltProbeMaximumBubbleWaitFrames = 16U;
inline constexpr std::uint32_t joltProbeMaximumSettleStepCount = 150U;
inline constexpr std::uint32_t joltProbeSettleConfirmGroundedSteps = 6U;
inline constexpr std::uint32_t joltProbeInitialDepenetrationGraceSteps = 6U;
inline constexpr std::uint32_t joltProbeJumpLandingStepCount = 54U;
inline constexpr std::uint32_t joltProbeMicroWalkStepCount = 24U;
inline constexpr std::uint32_t joltProbePostWalkSettleStepCount = 30U;
inline constexpr std::uint32_t joltProbeWalkRenderRefreshIntervalSteps = 8U;
inline constexpr double joltProbeMinimumAllowedSignedDistanceMeters = -0.50;
inline constexpr double joltProbeMinimumAllowedDropBelowSettledMeters = -3.50;
inline constexpr double joltProbeMinimumAllowedPostSettleRadialVelocityMetersPerSecond = -14.0;
inline constexpr double joltProbeMaximumAllowedSettledVerticalSpeedMetersPerSecond = 0.35;
inline constexpr double joltProbeBubbleBottomSafetyMarginMeters = 0.75;

// Contact-sheet composition geometry in pixels.
inline constexpr std::uint32_t contactSheetOuterMarginPixels = 20U;
inline constexpr std::uint32_t contactSheetTileGapPixels = 16U;
inline constexpr std::uint32_t contactSheetHeaderBannerHeightPixels = 56U;
inline constexpr std::uint32_t contactSheetTileCaptionHeightPixels = 44U;
inline constexpr std::uint32_t contactSheetTileBorderPixels = 2U;

static_assert(planetTourGridColumnCount * planetTourGridRowCount == planetTourStopCount);

} // namespace derivean::application::planetTour
