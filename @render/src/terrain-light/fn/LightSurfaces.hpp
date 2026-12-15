#pragma once
#include "terrain-light/schema/LightSurface.hpp"
#include "thermodynamics/schema/ThermodynamicState.hpp"
#include "voxel-render/fn/VoxelAtlas.hpp"
#include <expected>
#include <span>
#include <string>
#include <vector>

namespace derivean::engine::terrainDetail {
struct Coverage;
}

namespace derivean::render {
[[nodiscard]] std::expected<std::vector<LightSurface>, std::string> lightSurfaces(
    const engine::terrainDetail::Coverage& coverage, SurfaceMaterials& materials);
[[nodiscard]] std::expected<std::vector<LightSurface>, std::string> lightSurfaces(
    std::span<const engine::voxelGrid::GeometryView> regions,
    std::span<const simulation::thermodynamics::ThermodynamicState> states);
} // namespace derivean::render
