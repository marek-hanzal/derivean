#include "voxel-render/fn/PrepareVoxelTerrain.hpp"

#include "planet-run/service/MaterialColumn.hpp"
#include "terrain-light/fn/LightSurfaces.hpp"
#include "thermodynamic-graph/fn/UniformThermodynamicInput.hpp"
#include "thermodynamic-graph/schema/ThermodynamicReading.hpp"
#include "voxel-grid/fn/ConnectedVolumePoints.hpp"
#include "voxel-material/fn/SelectVoxelMaterial.hpp"
#include "voxel-render/fn/VoxelAtlas.hpp"
#include <algorithm>
#include <bit>
#include <limits>

namespace derivean::render {
namespace {
using namespace engine::voxelGrid;

constexpr std::uint8_t exposedFaceMask = (1U << 6U) - 1U;
constexpr std::uint64_t maximumLocalVoxels = std::uint64_t{1} << 20U;

bool validRegionBox(VoxelBox box, VoxelIndex origin) {
    const auto validAxis = [](std::int64_t lower, std::int64_t upper, std::int64_t anchor) {
        const auto span = static_cast<std::uint64_t>(upper) - static_cast<std::uint64_t>(anchor);
        return lower < upper && span <= maximumLocalVoxels;
    };
    return validAxis(box.lower.coordinateX, box.upper.coordinateX, origin.coordinateX) &&
           validAxis(box.lower.coordinateY, box.upper.coordinateY, origin.coordinateY) &&
           validAxis(box.lower.coordinateZ, box.upper.coordinateZ, origin.coordinateZ);
}

// Both callers verify that the S04 states belong to the first region before preparing terrain.
std::expected<std::shared_ptr<const VoxelTerrain>, std::string> prepareTerrain(
    std::span<const GeometryView> regions, std::span<const simulation::thermodynamics::ThermodynamicState> states,
    VoxelBinding binding = VoxelBinding::appearance) {
    auto terrain = std::make_shared<VoxelTerrain>();
    if (regions.empty()) {
        return terrain;
    }
    const auto& matter = regions.front()->matter;
    terrain->origin = regions.front()->box.lower;
    terrain->upper = regions.front()->box.upper;
    std::size_t expectedFaces = 0;
    for (const auto& region : regions) {
        if (!region || region->matter != matter) {
            return std::unexpected("All native voxel regions must belong to the same committed matter");
        }
        const auto lower = region->box.lower;
        auto& origin = terrain->origin;
        origin.coordinateX = std::min(origin.coordinateX, lower.coordinateX);
        origin.coordinateY = std::min(origin.coordinateY, lower.coordinateY);
        origin.coordinateZ = std::min(origin.coordinateZ, lower.coordinateZ);
        auto& upper = terrain->upper;
        upper.coordinateX = std::max(upper.coordinateX, region->box.upper.coordinateX);
        upper.coordinateY = std::max(upper.coordinateY, region->box.upper.coordinateY);
        upper.coordinateZ = std::max(upper.coordinateZ, region->box.upper.coordinateZ);
        for (const auto& voxel : region->voxels) {
            expectedFaces += std::popcount(static_cast<unsigned>(voxel.exposedFaces));
        }
    }
    if (expectedFaces > std::numeric_limits<std::uint32_t>::max() / sizeof(VoxelFaceInstance)) {
        return std::unexpected("Native voxel terrain exceeds the graphics vertex buffer limit");
    }

    terrain->faces.reserve(expectedFaces);
    VoxelTextureSlots textureSlots;
    VolumeContactScratch contacts{};
    for (std::size_t regionIndex = 0; regionIndex < regions.size(); ++regionIndex) {
        const auto& region = *regions[regionIndex];
        if (!validRegionBox(region.box, terrain->origin) ||
            std::ranges::any_of(regions.first(regionIndex), [&](const auto& previous) {
                return boxesOverlap(region.box, previous->box);
            })) {
            return std::unexpected("Native voxel region boxes must be valid, local and disjoint");
        }
        for (const auto& voxel : region.voxels) {
            if (voxel.exposedFaces == 0) {
                continue;
            }
            if (voxel.exposedFaces > exposedFaceMask || !containsVoxel(region.box, voxel.index)) {
                return std::unexpected("Native voxel face lies outside its region or has an invalid orientation");
            }
            const auto exposures = exposedContributions(region, voxel);
            const auto appearance = selectVoxelMaterial(exposures, states);
            if (!appearance) {
                return std::unexpected(appearance.error());
            }
            if (!*appearance || !validTexture((**appearance).texture)) {
                return std::unexpected("Exposed native voxel has no representable material texture");
            }
            std::optional<std::uint32_t> ownerWord;
            std::span<const std::uint16_t> connected;
            if (binding == VoxelBinding::flight) {
                const auto points = connectedVolumePoints(region, voxel, contacts);
                if (!points) {
                    return std::unexpected(points.error());
                }
                ownerWord = points->size() == 1 ? points->front() + 1U : 0U;
                if (points->size() > 1) {
                    connected = *points;
                }
            }
            const auto textureSlot = assignTexture(*terrain, textureSlots, **appearance, ownerWord, connected);
            if (!textureSlot) {
                return std::unexpected("Native voxel material texture atlas is full");
            }
            addExposedFaces(*terrain, voxel, *textureSlot);
        }
    }
    finishAtlas(*terrain, textureSlots);
    if (binding == VoxelBinding::appearance && !terrain->faces.empty()) {
        auto surfaces = lightSurfaces(regions, states);
        if (!surfaces) {
            return std::unexpected(surfaces.error());
        }
        terrain->lightSurfaces = std::move(*surfaces);
    }
    return terrain;
}
} // namespace

std::expected<std::shared_ptr<const VoxelTerrain>, std::string> prepareVoxelTerrain(
    std::span<const engine::voxelGrid::GeometryView> regions, const engine::planetRun::MaterialColumn& material,
    VoxelBinding binding) {
    if (regions.empty()) {
        return prepareTerrain(regions, {});
    }
    if (!regions.front() || !regions.front()->matter || !material.belongsTo(regions.front()->matter->fields)) {
        return std::unexpected("Native voxel terrain requires the committed matter and its S04 material column");
    }
    return prepareTerrain(regions, material, binding);
}

std::expected<std::shared_ptr<const VoxelTerrain>, std::string> prepareVoxelTerrain(
    std::span<const engine::voxelGrid::GeometryView> regions, const simulation::thermal::ThermodynamicView& material) {
    if (!material || !material->fields || !material->states.value ||
        material->states.value->size() != material->fields->extents.size()) {
        return std::unexpected("Native voxel terrain requires complete S04 readings");
    }
    if (simulation::thermal::hasThermodynamicFieldGradients(material->fields->fieldGradients)) {
        return std::unexpected("Native voxel terrain requires uniform component and internal energy densities");
    }
    if (!regions.empty() &&
        (!regions.front() || !regions.front()->matter || regions.front()->matter->fields != material->fields)) {
        return std::unexpected("Native voxel terrain requires S04 readings from its committed S01 fields");
    }
    return prepareTerrain(regions, *material->states.value);
}

} // namespace derivean::render
