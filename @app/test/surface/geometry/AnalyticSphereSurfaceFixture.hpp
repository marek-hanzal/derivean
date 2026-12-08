#pragma once

#include "GeometryProbe.hpp"

#include "gpu/fn/SplitGpuDoubleSingle.hpp"
#include "math/fn/Vector3DoubleOperations.hpp"
#include "surface/geometry/constant/SphereSurfaceFaceFrames.hpp"
#include "surface/geometry/fn/BuildGpuSphereSurfaceTile.hpp"
#include "surface/geometry/fn/SphereSurfaceGrid.hpp"

#include <numbers>

namespace derivean::application::test {

constexpr double kEarthRadiusMeters = 6371000.0;
constexpr std::uint32_t kEarthTilesPerFace = 1U << 20;
constexpr std::uint32_t kLocalHalfCellWidth = 2 * simulation::surface::kSphereSurfaceCellsPerTile;

inline double readSplit(float high, float low) {
    return static_cast<double>(high) + low;
}

inline double fixtureFaceAngle(std::uint32_t tileCoordinate, std::uint32_t halfCellCoordinate, std::uint32_t tilesPerFace) {
    return (std::numbers::pi / 2.0) *
        ((kLocalHalfCellWidth * static_cast<double>(tileCoordinate) + halfCellCoordinate) /
            (kLocalHalfCellWidth * static_cast<double>(tilesPerFace)) - 0.5);
}

inline simulation::math::Vector3Double fixtureEarthFixedDirection(
    simulation::surface::SphereSurfaceTileKey key, std::uint32_t tilesPerFace, std::uint32_t halfCellU, std::uint32_t halfCellV
) {
    using namespace simulation::math;
    const auto& [normal, axisU, axisV] = simulation::surface::kSphereSurfaceFaceFrames[key.cubeFaceIndex];
    const double tangentU = std::tan(fixtureFaceAngle(key.tileCoordinateU, halfCellU, tilesPerFace));
    const double tangentV = std::tan(fixtureFaceAngle(key.tileCoordinateV, halfCellV, tilesPerFace));
    return normalizeVector(addVectors(normal, addVectors(scaleVector(axisU, tangentU), scaleVector(axisV, tangentV))));
}

inline GeometryProbe makeGeometryProbe(
    simulation::surface::SphereSurfaceTileKey key, std::uint32_t tilesPerFace,
    std::array<std::uint32_t, 4> bounds
) {
    return {
        .tile = engine::gpu::buildGpuSphereSurfaceTile(key, tilesPerFace).value(),
        .bounds = bounds,
        .radiusMeters = engine::gpu::splitGpuDoubleSingle(kEarthRadiusMeters),
    };
}

} // namespace derivean::application::test
