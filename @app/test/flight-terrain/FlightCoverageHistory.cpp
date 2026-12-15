#include "flight-terrain/FlightSubpixel.hpp"
#include <cstdio>

namespace derivean::application::test::flightTerrain {
void checkCoverageHistory(GraphicsDevice& graphics) {
    auto& resources = graphics.voxelTerrainResources().flight();
    const auto observe = [&](const FlightView& view, const render::FlightTerrain& terrain) {
        const auto first = renderImage(graphics, view, terrain, subpixel::emissionOnly);
        if (view.revision.revision != 2) {
            return;
        }
        constexpr auto offset = 149 * drawable.widthPixels + 260;
        const auto initial = readCoverage(graphics, view).at(offset);
        const auto departed = resources.coverage().plan.departedTiles;
        require(initial == 12 && !departed.empty(), "missing 75 percent history control before map");
        // Prepare a different projection but switch to the map before publishing it.
        auto proposed = view;
        proposed.eyeMeters.coordinateX += 0.125;
        require(render::prepareFlightDraw(graphics, first->w, first->h, proposed, terrain),
                "rejected abandoned proposal");
        resources.publishCoverage(false);
        const auto returned = renderImage(graphics, view, terrain, subpixel::emissionOnly);
        const auto after = readCoverage(graphics, view).at(offset);
        std::printf("[flight-terrain] map return (273,168) | samples %u -> %u of 16, red %d -> %d\n",
                    static_cast<unsigned>(initial), static_cast<unsigned>(after), pixel(first, 273, 168)[0],
                    pixel(returned, 273, 168)[0]);
        require(initial == after && resources.coverage().plan.departedTiles == departed,
                "map changed the last published flight footprint");
        requireSameImage(first, returned);
    };
    // Move the 0.6 px cube within tile 304, then repeat across its boundary.
    subpixel::checkSpeedHistory(64, observe);
    subpixel::checkSpeedHistory(192, observe);
}
} // namespace derivean::application::test::flightTerrain
