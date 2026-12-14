#include "voxel-material/fn/ProjectVoxelMaterial.hpp"
#include "material/fn/BlackbodyRadiation.hpp"
#include "planet-run/service/MaterialColumn.hpp"
#include "thermodynamic-graph/fn/UniformThermodynamicInput.hpp"
#include "thermodynamic-graph/schema/ThermodynamicReading.hpp"
#include "voxel-grid/fn/VoxelGrid.hpp"
#include "voxel-material/constant/VoxelAppearance.hpp"
#include "voxel-material/fn/SelectVoxelMaterial.hpp"
#include <algorithm>
#include <bit>
#include <cmath>
#include <format>
#include <limits>

namespace derivean::render {
namespace {
std::uint64_t textureIdentifier(const VoxelMaterialTexture& texture) {
    // RFC 9923 sections 2 and 5, with a fixed little-endian serialization of each channel.
    std::uint64_t identifier = 14695981039346656037ull;
    for (const auto& texel : {texture.reflectanceAndRoughness, texture.emissionAndGloss}) {
        for (const float channel : texel) {
            const auto bits = std::bit_cast<std::uint32_t>(channel == 0 ? 0.0f : channel);
            for (unsigned shift = 0; shift < 32; shift += 8) {
                identifier = (identifier ^ ((bits >> shift) & 0xffu)) * 1099511628211ull;
            }
        }
    }
    return identifier;
}

std::expected<VoxelMaterialTexture, std::string> materialTexture(const VoxelMaterialSource& source) {
    const auto profile = std::ranges::find(voxelAppearances, source.component, &VoxelComponentAppearance::component);
    const auto& appearance = profile == voxelAppearances.end() ? neutralVoxelAppearance : *profile;
    const auto liquid = static_cast<float>(source.liquidVolumeFraction);
    const auto reflectance = [&](std::size_t channel) {
        return std::lerp(appearance.solid.reflectanceAndRoughness[channel],
                         appearance.liquid.reflectanceAndRoughness[channel], liquid);
    };
    const auto blackbody = simulation::material::blackbodyRadiance(source.temperatureKelvin);
    if (!blackbody) {
        return std::unexpected(std::format("voxel material point {} at {} K: {}", source.point,
                                           source.temperatureKelvin, blackbody.error()));
    }
    const double emissivity =
        std::lerp(appearance.solid.emissivity, appearance.liquid.emissivity, source.liquidVolumeFraction);
    const std::array emitted{blackbody->redChannel * emissivity, blackbody->greenChannel * emissivity,
                             blackbody->blueChannel * emissivity};
    if (!std::ranges::all_of(emitted, [](double channel) {
            return std::abs(channel) <= std::numeric_limits<float>::max();
        })) {
        return std::unexpected(std::format("voxel material point {} has unrepresentable emission", source.point));
    }
    return VoxelMaterialTexture{{reflectance(0), reflectance(1), reflectance(2), reflectance(3)},
                                {static_cast<float>(emitted[0]), static_cast<float>(emitted[1]),
                                 static_cast<float>(emitted[2]),
                                 std::lerp(appearance.solid.gloss, appearance.liquid.gloss, liquid)}};
}

std::expected<std::optional<VoxelMaterial>, std::string> project(
    const engine::voxelGrid::Geometry& geometry, const engine::voxelGrid::Voxel& voxel,
    std::span<const simulation::thermodynamics::ThermodynamicState> states) {
    auto source = selectVoxelMaterial(engine::voxelGrid::exposedContributions(geometry, voxel), states);
    if (!source) {
        return std::unexpected(std::move(source.error()));
    }
    if (!*source) {
        return std::nullopt;
    }
    auto texture = materialTexture(**source);
    if (!texture) {
        return std::unexpected(std::move(texture.error()));
    }
    return VoxelMaterial{*texture,         textureIdentifier(*texture),  (*source)->component,
                         (*source)->point, (*source)->temperatureKelvin, (*source)->liquidVolumeFraction};
}
} // namespace

std::expected<std::optional<VoxelMaterial>, std::string> projectVoxelMaterial(
    const engine::voxelGrid::Geometry& geometry, const engine::voxelGrid::Voxel& voxel,
    const simulation::thermal::ThermodynamicView& readings) {
    if (!geometry.matter || !geometry.matter->fields || !readings || readings->fields != geometry.matter->fields ||
        !readings->states.value || readings->states.value->size() != readings->fields->extents.size()) {
        return std::unexpected("voxel material needs S04 readings from its committed S01 fields");
    }
    if (simulation::thermal::hasThermodynamicFieldGradients(readings->fields->fieldGradients)) {
        return std::unexpected("Voxel material needs uniform component and internal energy densities");
    }
    return project(geometry, voxel, *readings->states.value);
}

std::expected<std::optional<VoxelMaterial>, std::string> projectVoxelMaterial(
    const engine::voxelGrid::Geometry& geometry, const engine::voxelGrid::Voxel& voxel,
    const engine::planetRun::MaterialColumn& readings) {
    if (!geometry.matter || !readings.belongsTo(geometry.matter->fields)) {
        return std::unexpected("voxel material needs the S04 column from its committed S01 fields");
    }
    return project(geometry, voxel, std::span(readings));
}
} // namespace derivean::render
