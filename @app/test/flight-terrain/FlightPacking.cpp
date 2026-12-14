#include "flight-terrain/FlightControls.hpp"
#include "terrain-surface/fn/BuildSurfaceTile.hpp"
#include "voxel-stream/schema/Frame.hpp"
#include <algorithm>
#include <cstdio>

namespace derivean::application::test::flightTerrain {
void comparePacking(GraphicsDevice& graphics, const Coverage& coverage, const engine::voxelStream::Frame& frame,
                    const render::FlightTile& tile, const FlightView& view, const render::VoxelLighting& lighting) {
    namespace detail = engine::terrainDetail;
    // Both tiles occupy a single page. Only the first tile intersects the native exclusion.
    const auto adjacent = std::make_shared<const detail::SurfaceTile>(
        checked(detail::buildSurfaceTile(coverage, {detail::surfaceEdgeVoxels, 0, 0})));
    const std::array originals{tile, adjacent};
    const auto pack = [&](bool expand) {
        auto tiles = originals;
        for (auto& source : tiles) {
            require(source->geometry->exposures.size() == 1 && source->geometry->cells.size() > 1,
                    "expected shared surface exposure");
            auto copy = std::make_shared<detail::SurfaceTile>(*source);
            copy->singlePlane = false;
            if (expand) {
                auto geometry = std::make_shared<detail::SurfaceGeometry>(*source->geometry);
                geometry->exposures.assign(geometry->cells.size(), source->geometry->exposures.front());
                std::uint32_t next = 0;
                for (auto& cell : geometry->cells) {
                    cell.firstExposure = next++;
                }
                copy->geometry = std::move(geometry);
            }
            source = std::move(copy);
        }
        return checked(render::prepareFlightTerrain(coverage, {}, &frame, nullptr, tiles));
    };
    const auto shared = pack(false);
    const auto expanded = pack(true);
    require(shared->pages.size() == 1 && expanded->pages.size() == 1, "adjacent cells did not share a page");
    const auto& first = *shared->pages.front().appearance;
    const auto& second = *expanded->pages.front().appearance;
    const auto bytes = [](const auto& items) {
        return std::as_bytes(std::span(items));
    };
    require(first.origin == second.origin && first.materialTextureHeight == second.materialTextureHeight &&
                std::ranges::equal(bytes(first.faces), bytes(second.faces)) &&
                std::ranges::equal(bytes(first.materialTexels), bytes(second.materialTexels)) &&
                first.faces.size() + shared->native->faces.size() == tile->faceCount + adjacent->faceCount,
            "shared and per-cell exposure produced different face or texture bytes");
    requireSameImage(renderImage(graphics, view, *shared, lighting), renderImage(graphics, view, *expanded, lighting));
    std::printf("[flight-terrain] adjacent tiles | %zu faces | identical packed faces, atlas and pixels\n",
                first.faces.size());
}
} // namespace derivean::application::test::flightTerrain
