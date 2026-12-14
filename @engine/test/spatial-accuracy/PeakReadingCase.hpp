#pragma once

#include "material-geometry/schema/SpaceBox.hpp"
#include "matter/schema/MaterialPointInput.hpp"
#include "spatial-index/fn/SpatialIndex.hpp"
#include "spatial-index/schema/SpatialLayout.hpp"
#include "world-vector/schema/Vector3Double.hpp"
#include <cstdint>
#include <vector>

namespace derivean::engine::test::spatialAccuracy::fixtures {
inline constexpr std::uint32_t peakComponent = 1;
inline constexpr std::uint32_t backgroundComponent = 2;
inline constexpr std::uint64_t peakRevision = 504;
inline constexpr double peakCoordinateMeters = 0.35;
inline constexpr double peakHalfWidthMeters = 0.05;
inline constexpr double peakSlopeKilogramsPerFourthPowerMeter = 40;
inline constexpr double peakDensityToleranceKilogramsPerCubicMeter = 1e-10;
inline constexpr double peakMassToleranceKilograms = 1e-10;

[[nodiscard]] world::SpaceBox peakBox(double left, double right, world::Vector3Double translation = {});
[[nodiscard]] world::SpatialLayout peakLayout(double cellWidthMeters, world::Vector3Double translation = {});
[[nodiscard]] std::vector<world::MaterialPointInput> peakInputs(double peakMeters, world::Vector3Double translation);
[[nodiscard]] double expectedPeakMassKilograms(double leftMeters, double rightMeters, double peakMeters);
void checkPeakIndexBoundary();
void checkSpatialReadingNumerics();
void checkPeakReadStability(const world::MatterView& source);
void checkPeakAcceptance(const world::MatterView& source, double peakMeters);

} // namespace derivean::engine::test::spatialAccuracy::fixtures
