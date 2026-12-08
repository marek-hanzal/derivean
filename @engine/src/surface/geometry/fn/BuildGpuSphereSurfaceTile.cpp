#include "surface/geometry/fn/BuildGpuSphereSurfaceTile.hpp"

#include "gpu/fn/SplitGpuDoubleSingle.hpp"
#include "surface/geometry/constant/SphereSurfaceBoundaryBits.inc"
#include "surface/geometry/fn/SphereSurfaceGrid.hpp"

#include <cmath>
#include <numbers>

namespace derivean::engine::gpu {

std::optional<GpuSphereSurfaceTile> buildGpuSphereSurfaceTile(
    simulation::surface::SphereSurfaceTileKey key, std::uint32_t tilesPerFace
) noexcept {
    if (!simulation::surface::isSphereSurfaceTileKey(key, tilesPerFace)) {
        return std::nullopt;
    }
    constexpr double faceAngleRadians = std::numbers::pi / 2.0;
    const auto centerTangent = [tilesPerFace](std::uint32_t tileCoordinate) {
        const double relativeFaceAngle = (static_cast<double>(tileCoordinate) + 0.5) / tilesPerFace - 0.5;
        return splitGpuDoubleSingle(std::tan(relativeFaceAngle * faceAngleRadians));
    };
    const auto centerU = centerTangent(key.tileCoordinateU);
    const auto centerV = centerTangent(key.tileCoordinateV);
    const std::uint32_t faceBoundaryMask =
        (key.tileCoordinateU == 0 ? DERIVEAN_SPHERE_SURFACE_MINIMUM_U : 0U) |
        (key.tileCoordinateU == tilesPerFace - 1 ? DERIVEAN_SPHERE_SURFACE_MAXIMUM_U : 0U) |
        (key.tileCoordinateV == 0 ? DERIVEAN_SPHERE_SURFACE_MINIMUM_V : 0U) |
        (key.tileCoordinateV == tilesPerFace - 1 ? DERIVEAN_SPHERE_SURFACE_MAXIMUM_V : 0U);
    return GpuSphereSurfaceTile{
        {centerU[0], centerU[1], centerV[0], centerV[1]},
        splitGpuDoubleSingle(faceAngleRadians / (2.0 * tilesPerFace * simulation::surface::kSphereSurfaceCellsPerTile)),
        key.cubeFaceIndex,
        faceBoundaryMask,
    };
}

} // namespace derivean::engine::gpu
