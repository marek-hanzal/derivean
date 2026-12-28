#pragma once

#include "stratified-daytime-coupling/constant/StratifiedDaytimeCouplingConstants.hpp"

#include <compare>
#include <cstdint>
#include <vector>

namespace derivean::engine::stratifiedDaytimeCoupling {

// Integer coordinate of one dirty 3D volumetric terrain brick impacted by a DayTime edit.
struct StratifiedDirtyBrickCoordinate {
    std::int32_t brickEastIndex = 0;
    std::int32_t brickElevationIndex = 0;
    std::int32_t brickNorthIndex = 0;

    [[nodiscard]] friend bool operator==(const StratifiedDirtyBrickCoordinate&,
                                         const StratifiedDirtyBrickCoordinate&) noexcept = default;
    [[nodiscard]] friend auto operator<=>(const StratifiedDirtyBrickCoordinate&,
                                          const StratifiedDirtyBrickCoordinate&) noexcept = default;
};

// Integer coordinate of one dirty 2D Jolt collision tile impacted by a DayTime edit.
struct StratifiedDirtyCollisionTileCoordinate {
    std::int32_t tileEastIndex = 0;
    std::int32_t tileNorthIndex = 0;

    [[nodiscard]] friend bool operator==(const StratifiedDirtyCollisionTileCoordinate&,
                                         const StratifiedDirtyCollisionTileCoordinate&) noexcept = default;
    [[nodiscard]] friend auto operator<=>(const StratifiedDirtyCollisionTileCoordinate&,
                                          const StratifiedDirtyCollisionTileCoordinate&) noexcept = default;
};

// Selective 2D column mask, aggregate 3D AABB, and deduplicated brick/collision-tile invalidation sets
// capturing only regions modified during one DayTime coupled evolution step.
struct StratifiedDirtyRegionMask {
    std::uint32_t columnCountEast = 0U;
    std::uint32_t columnCountNorth = 0U;
    double columnSpacingMeters = 1.0;
    double originEastMeters = 0.0;
    double originNorthMeters = 0.0;
    std::uint32_t volumetricBrickEdgeMeters = defaultDirtyVolumetricBrickEdgeMeters;
    std::uint32_t collisionTileEdgeMeters = defaultDirtyCollisionTileEdgeMeters;

    bool hasAnyDirtyRegion = false;
    std::uint32_t dirtyColumnCount = 0U;
    double dirtyColumnFraction = 0.0;

    double minimumEastMeters = 0.0;
    double maximumEastMeters = 0.0;
    double minimumNorthMeters = 0.0;
    double maximumNorthMeters = 0.0;
    double minimumElevationMeters = 0.0;
    double maximumElevationMeters = 0.0;

    std::vector<std::uint8_t> dirtyColumnFlags{};
    std::vector<double> dirtyColumnMinimumElevationMeters{};
    std::vector<double> dirtyColumnMaximumElevationMeters{};
    std::vector<StratifiedDirtyBrickCoordinate> dirtyVolumetricBricks{};
    std::vector<StratifiedDirtyCollisionTileCoordinate> dirtyCollisionTiles{};
};

} // namespace derivean::engine::stratifiedDaytimeCoupling
