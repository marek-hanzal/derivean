#pragma once
#include "material-geometry/schema/SpaceBox.hpp"
#include "spatial-index/fn/SpatialIndex.hpp"
#include <cstddef>
#include <cstdint>

namespace derivean::engine::test::spatialAccuracy {
inline constexpr world::Vector3Double thinContactOriginMeters{-2'496'000, 1'872'000, 2'340'000};
inline constexpr std::uint32_t lowerLayerComponent = 1;
inline constexpr std::uint32_t upperLayerComponent = 2;
inline constexpr double lowerDensityKilogramsPerCubicMeter = 2048;
inline constexpr double upperDensityKilogramsPerCubicMeter = 4096;
inline constexpr double lowerEnergyJoulesPerCubicMeter = 102400;
inline constexpr double upperEnergyJoulesPerCubicMeter = 204800;
inline constexpr double lowerThicknessMeters = 0.046875;
inline constexpr double thinWidthMeters = 0.10;
inline constexpr double thinThicknessMeters = 0.05;

struct ThinContactBody {
    world::MatterView matter;
    world::SpaceBox lower;
    world::SpaceBox upper;
};

void checkThinContactStability();
std::size_t checkThinContactReadings(const ThinContactBody& body);
} // namespace derivean::engine::test::spatialAccuracy
