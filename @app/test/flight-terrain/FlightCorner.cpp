#include "flight-terrain/FlightControls.hpp"
#include "terrain-surface/fn/BuildSurfaceTile.hpp"
#include "voxel-render/fn/DrawFlightVoxels.hpp"
#include "voxel-render/fn/PrepareVoxelTerrain.hpp"
#include "voxel-render/fn/VoxelFaceStorage.hpp"
#include <cstdio>

namespace derivean::application::test::flightTerrain {
void checkPageCorner(GraphicsDevice& graphics) {
    namespace grid = engine::voxelGrid;
    namespace detail = engine::terrainDetail;
    constexpr render::VoxelLighting fromAbove{200000, {0, 0, 1}};
    // At 8 m the three eye coordinates are just below opposite half-ULPs. The upper corner
    // projects to x + 1719.41, z = 0.01563514 m. A 0.13 px shift crosses a sample centre.
    ControlPoints points;
    addBox(points, {7.875, 7.875, 7.875}, {8, 8, 8});
    const auto coverage = checked(buildCoverage(makeSource(points, 1)));
    const grid::VoxelIndex lower{32, 32, 32};
    const auto tile = std::make_shared<const detail::SurfaceTile>(checked(detail::buildSurfaceTile(coverage, lower)));
    const auto terrain = checked(render::prepareFlightTerrain(coverage, {}, nullptr, nullptr, std::array{tile}));
    require(render::faceCount(*terrain->pages.front().appearance) == 6, "missing native page corner");
    const auto geometry = checked(grid::buildGeometry(coverage.source.matter, {{63, 63, 63}, {64, 64, 64}}));
    const auto reference = checked(render::prepareVoxelTerrain(std::array{geometry}, *coverage.source.material));
    auto view = side(coverage, {8.008818148612976, 8.008818148612976, 8.0176348695755});
    view.viewport = {0, 0, 3456, 2168};
    view.forward = {-0.6938550012475744, -0.6938550012475744, -0.19269269443198223};
    view.right = {0.13625431091796192, 0.13625431091796192, -0.9812591530847206};
    view.up = world::computeCrossProduct(view.right, view.forward);
    const auto position = engine::camera::clipPosition(view, {8, 8, 8}).value();
    // The production field of view is 1.082104f radians. With that stored
    // value the double-precision projection differs from exactly 62° by 0.000328 px.
    requireNear(position.coordinateX * 1728, 1719.410328265, 1e-6, "page corner projection (px)");
    // For this zero-origin page a narrowed anchor-to-eye vector is equivalent
    // to moving the eye to its nearest binary32 position. Replay that perturbation
    // using the same production draw and unchanged physical corner.
    auto shifted = view;
    shifted.eyeMeters = {static_cast<float>(view.eyeMeters.coordinateX), static_cast<float>(view.eyeMeters.coordinateY),
                         static_cast<float>(view.eyeMeters.coordinateZ)};
    const auto previous = engine::camera::clipPosition(shifted, {8, 8, 8}).value();
    requireNear(previous.coordinateX * 1728, 1719.541717122, 1e-6, "narrowed page offset (px)");
    const auto displaced = renderImage(graphics, shifted, *terrain, fromAbove);
    const auto page = renderImage(graphics, view, *terrain, fromAbove);
    const auto native = readGpuImage(graphics, page->w, page->h, {0, 0, 0, 1}, [&](auto* commands, auto* target) {
        return render::drawFlightVoxels(graphics, commands, target, page->w, page->h, view, reference, fromAbove);
    });
    unsigned moved = 0;
    unsigned changed = 0;
    int maximum = 0;
    for (int row = 0; row < page->h; ++row) {
        const auto* first = static_cast<const std::uint8_t*>(page->pixels) + row * page->pitch;
        const auto* initial = static_cast<const std::uint8_t*>(displaced->pixels) + row * displaced->pitch;
        const auto* second = static_cast<const std::uint8_t*>(native->pixels) + row * native->pitch;
        for (int column = 0; column < page->w * 3; column += 3) {
            moved += initial[column] != second[column];
            changed += first[column] != second[column];
            maximum = std::max(maximum, std::abs(first[column] - second[column]));
        }
    }
    std::printf("[flight-terrain] page corner 3456x2168 | red changes from narrowing %u | corrected %u | max %d\n",
                moved, changed, maximum);
    require(moved != 0, "near-plane control lost sensitivity to anchor rounding");
    requireSameImage(native, page);
}

} // namespace derivean::application::test::flightTerrain
