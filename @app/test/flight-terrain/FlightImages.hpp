#pragma once
#include "flight-terrain/FlightControls.hpp"
#include "terrain-surface/fn/BuildSurfaceTile.hpp"
#include "voxel-render/fn/DrawFlightVoxels.hpp"
#include "voxel-render/fn/FlightPass.hpp"

namespace derivean::application::test::flightTerrain {
render::FlightTerrain unpackPage(const render::FlightTerrain& packed);

inline render::FlightTile surfaceTile(const Coverage& coverage, engine::voxelGrid::VoxelIndex lower = {}) {
    return std::make_shared<const engine::terrainDetail::SurfaceTile>(
        checked(engine::terrainDetail::buildSurfaceTile(coverage, lower)));
}

inline Image nativeImage(GraphicsDevice& graphics, const FlightView& view, const Terrain& terrain,
                         const render::VoxelLighting& lighting, unsigned width, unsigned height) {
    return readGpuImage(graphics, width, height, {0, 0, 0, 1}, [&](auto* commands, auto* target) {
        return render::drawFlightVoxels(graphics, commands, target, width, height, view, terrain, lighting);
    });
}

inline Image nativeImage(GraphicsDevice& graphics, const FlightView& view, const Terrain& terrain,
                         const render::VoxelLighting& lighting) {
    const auto [left, top, width, height] = view.viewport;
    require(!left && !top, "native control requires a full drawable");
    return nativeImage(graphics, view, terrain, lighting, width, height);
}

// readGpuImage guarantees RGB24. Use each surface's pitch, including for offset viewports.
inline void comparePixels(const FlightView& view, const Image& first, const Image& second, auto compare) {
    const auto area = render::flightViewport(view, first->w, first->h);
    require(area && first->w == second->w && first->h == second->h, "invalid flight comparison viewport");
    for (int row = area->y; row < area->y + area->h; ++row) {
        const auto* left = static_cast<const std::uint8_t*>(first->pixels) + row * first->pitch;
        const auto* right = static_cast<const std::uint8_t*>(second->pixels) + row * second->pitch;
        for (int column = area->x; column < area->x + area->w; ++column) {
            const auto offset = column * 3;
            compare(column, row, Color{left[offset], left[offset + 1], left[offset + 2]},
                    Color{right[offset], right[offset + 1], right[offset + 2]});
        }
    }
}
} // namespace derivean::application::test::flightTerrain
