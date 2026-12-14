#include "voxel-render/fn/PrepareVoxelTerrain.hpp"

#include "planet-run/service/MaterialColumn.hpp"
#include "thermodynamic-graph/fn/UniformThermodynamicInput.hpp"
#include "thermodynamic-graph/schema/ThermodynamicReading.hpp"
#include "voxel-material/fn/SelectVoxelMaterial.hpp"
#include "voxel-render/constant/VoxelTextureLayout.hpp"
#include <algorithm>
#include <bit>
#include <cmath>
#include <limits>
#include <unordered_map>

namespace derivean::render {
namespace {
using namespace engine::voxelGrid;

constexpr std::array facesByOrdinal{
    VoxelFace::negativeX, VoxelFace::positiveX, VoxelFace::negativeY,
    VoxelFace::positiveY, VoxelFace::negativeZ, VoxelFace::positiveZ,
};
constexpr std::uint8_t exposedFaceMask = (1U << facesByOrdinal.size()) - 1U;
constexpr std::uint64_t maximumLocalVoxels = std::uint64_t{1} << 20U;
constexpr std::size_t channelsPerMaterial = TexelsPerVoxelMaterial * ChannelsPerVoxelTexel;

std::array<float, 3> localCorner(VoxelIndex voxel, VoxelIndex origin) {
    // All coordinates are at or above the shared origin. Unsigned subtraction keeps their
    // exact separation even when one global coordinate is negative and the other is positive.
    const auto offsetMeters = [](std::int64_t coordinate, std::int64_t anchor) {
        const auto offset = static_cast<std::uint64_t>(coordinate) - static_cast<std::uint64_t>(anchor);
        return static_cast<float>(offset * VoxelEdgeMeters);
    };
    return {offsetMeters(voxel.coordinateX, origin.coordinateX), offsetMeters(voxel.coordinateY, origin.coordinateY),
            offsetMeters(voxel.coordinateZ, origin.coordinateZ)};
}

bool boxesOverlap(VoxelBox first, VoxelBox second) {
    return first.lower.coordinateX < second.upper.coordinateX && second.lower.coordinateX < first.upper.coordinateX &&
           first.lower.coordinateY < second.upper.coordinateY && second.lower.coordinateY < first.upper.coordinateY &&
           first.lower.coordinateZ < second.upper.coordinateZ && second.lower.coordinateZ < first.upper.coordinateZ;
}

bool validRegionBox(VoxelBox box, VoxelIndex origin) {
    const auto validAxis = [](std::int64_t lower, std::int64_t upper, std::int64_t anchor) {
        const auto span = static_cast<std::uint64_t>(upper) - static_cast<std::uint64_t>(anchor);
        return lower < upper && span <= maximumLocalVoxels;
    };
    return validAxis(box.lower.coordinateX, box.upper.coordinateX, origin.coordinateX) &&
           validAxis(box.lower.coordinateY, box.upper.coordinateY, origin.coordinateY) &&
           validAxis(box.lower.coordinateZ, box.upper.coordinateZ, origin.coordinateZ);
}

bool validTexture(const VoxelMaterialTexture& texture) {
    const auto unitChannel = [](float channel) {
        return channel >= 0 && channel <= 1;
    };
    const auto finiteRadiance = [](float channel) {
        return std::abs(channel) <= std::numeric_limits<float>::max() / 2;
    };
    return std::ranges::all_of(texture.reflectanceAndRoughness, unitChannel) &&
           std::ranges::all_of(std::span(texture.emissionAndGloss).first<3>(), finiteRadiance) &&
           unitChannel(texture.emissionAndGloss[3]);
}

std::optional<std::uint32_t> assignTexture(VoxelTerrain& terrain,
                                           std::unordered_multimap<std::uint64_t, std::uint32_t>& slots,
                                           const VoxelMaterial& material) {
    const auto& [reflectanceAndRoughness, emissionAndGloss] = material.texture;
    const auto [first, last] = slots.equal_range(material.textureIdentifier);
    for (auto match = first; match != last; ++match) {
        const auto firstChannel = terrain.materialTexels.begin() + match->second * channelsPerMaterial;
        if (std::equal(reflectanceAndRoughness.begin(), reflectanceAndRoughness.end(), firstChannel) &&
            std::equal(emissionAndGloss.begin(), emissionAndGloss.end(), firstChannel + ChannelsPerVoxelTexel)) {
            return match->second;
        }
    }

    const auto slot = terrain.materialTexels.size() / channelsPerMaterial;
    if (slot >= MaximumVoxelMaterials) {
        return std::nullopt;
    }
    terrain.materialTexels.insert(terrain.materialTexels.end(), reflectanceAndRoughness.begin(),
                                  reflectanceAndRoughness.end());
    terrain.materialTexels.insert(terrain.materialTexels.end(), emissionAndGloss.begin(), emissionAndGloss.end());
    return slots.emplace(material.textureIdentifier, static_cast<std::uint32_t>(slot))->second;
}

void addExposedFaces(VoxelTerrain& terrain, const Voxel& voxel, std::uint32_t textureSlot) {
    const auto lower = localCorner(voxel.index, terrain.origin);
    for (std::uint32_t faceOrdinal = 0; faceOrdinal < facesByOrdinal.size(); ++faceOrdinal) {
        if (hasFace(voxel, facesByOrdinal[faceOrdinal])) {
            terrain.faces.push_back({lower, (textureSlot << VoxelFaceBits) | faceOrdinal});
        }
    }
}

// Both callers verify that the S04 states belong to the first region before preparing terrain.
std::expected<std::shared_ptr<const VoxelTerrain>, std::string> prepareTerrain(
    std::span<const GeometryView> regions, std::span<const simulation::thermodynamics::ThermodynamicState> states) {
    auto terrain = std::make_shared<VoxelTerrain>();
    if (regions.empty()) {
        return terrain;
    }
    const auto& matter = regions.front()->matter;
    terrain->origin = regions.front()->box.lower;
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
        for (const auto& voxel : region->voxels) {
            expectedFaces += std::popcount(static_cast<unsigned>(voxel.exposedFaces));
        }
    }
    if (expectedFaces > std::numeric_limits<std::uint32_t>::max() / sizeof(VoxelFaceInstance)) {
        return std::unexpected("Native voxel terrain exceeds the graphics vertex buffer limit");
    }

    terrain->faces.reserve(expectedFaces);
    std::unordered_multimap<std::uint64_t, std::uint32_t> textureSlots;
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
            const auto appearance = selectVoxelMaterial(exposedContributions(region, voxel), states);
            if (!appearance) {
                return std::unexpected(appearance.error());
            }
            if (!*appearance || !validTexture((**appearance).texture)) {
                return std::unexpected("Exposed native voxel has no representable material texture");
            }
            const auto textureSlot = assignTexture(*terrain, textureSlots, **appearance);
            if (!textureSlot) {
                return std::unexpected("Native voxel material texture atlas is full");
            }
            addExposedFaces(*terrain, voxel, *textureSlot);
        }
    }
    constexpr auto channelsPerRow = VoxelTextureWidth * ChannelsPerVoxelTexel;
    terrain->materialTextureHeight =
        static_cast<std::uint32_t>((terrain->materialTexels.size() + channelsPerRow - 1) / channelsPerRow);
    terrain->materialTexels.resize(terrain->materialTextureHeight * channelsPerRow);
    return terrain;
}
} // namespace

std::expected<std::shared_ptr<const VoxelTerrain>, std::string> prepareVoxelTerrain(
    std::span<const engine::voxelGrid::GeometryView> regions, const engine::planetRun::MaterialColumn& material) {
    if (regions.empty()) {
        return prepareTerrain(regions, {});
    }
    if (!regions.front() || !regions.front()->matter || !material.belongsTo(regions.front()->matter->fields)) {
        return std::unexpected("Native voxel terrain requires the committed matter and its S04 material column");
    }
    return prepareTerrain(regions, material);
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
