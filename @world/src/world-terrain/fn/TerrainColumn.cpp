#include "world-terrain/fn/TerrainColumn.hpp"

#include "world-lava/fn/LavaRelief.hpp"
#include "world-terrain-base/fn/TerrainBase.hpp"
#include "world-terrain/fn/BuildTerrain.hpp"
#include "world-terrain/fn/EquivalentHeight.hpp"
#include "world-terrain/fn/RiftSection.hpp"
#include "world-vector/fn/Vector3DoubleOperations.hpp"

namespace derivean::world {

TerrainColumn terrainColumn(const Terrain& terrain, Vector3Double direction) noexcept {
    const double radius = terrain.radiusMeters;
    std::uint32_t cell{};
    double bed = terrainBaseThicknessMeters(terrain.base, direction, cell);
    if (!std::isfinite(bed)) {
        return {.surfaceHeightMeters = bed};
    }
    const double sheet = lavaThicknessMeters(terrain.lava, cell, direction, radius);
    bed += sheet;
    for (const auto index : terrainRiftIndices(terrain, cell)) {
        const auto& rift = terrain.rifts[index];
        const auto& axes = rift.frame.axes;
        const double across = radius * computeDotProduct(direction, axes[0]);
        if (std::abs(across) >= riftHalfWidthMeters(rift)) {
            continue;
        }
        // The spherical cylindrical equal-area coordinates are aligned
        // with the carried fracture. The two planar area factors cancel.
        const double along =
            radius * std::atan2(computeDotProduct(direction, axes[1]), computeDotProduct(direction, axes[2]));
        const double scale = riftSectionScale(rift, along);
        if (scale <= 0. || std::abs(across) >= scale * riftHalfWidthMeters(rift)) {
            continue;
        }
        const bool central = std::abs(along) < rift.halfLengthMeters - rift.tipLengthMeters;
        auto section = central ? riftSection(rift, across, rift.lava) : riftSection(rift, across / scale);
        section.surfaceHeightMeters *= scale;
        section.floorHeightMeters *= scale;
        section.ceilingHeightMeters *= scale;
        section.surfaceHeightMeters = radialHeightMeters(radius, bed + section.surfaceHeightMeters);
        section.surfaceLavaThicknessMeters += sheet;
        if (hasTerrainGap(section) || section.undercutLavaThicknessMeters > 0.) {
            section.floorHeightMeters = radialHeightMeters(radius, bed + section.floorHeightMeters);
            section.ceilingHeightMeters = radialHeightMeters(radius, bed + section.ceilingHeightMeters);
        }
        return section;
    }
    return {.surfaceHeightMeters = radialHeightMeters(radius, bed), .surfaceLavaThicknessMeters = sheet};
}

} // namespace derivean::world
