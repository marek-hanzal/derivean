#include "flight-terrain/FlightSubpixel.hpp"
#include <cstdio>

namespace derivean::application::test::flightTerrain {
void checkReturnCoverage(GraphicsDevice& graphics, const FlightView& view, const Image& cold, const Image& returned) {
    const auto& plan = graphics.voxelTerrainResources().flight().coverage().plan;
    const auto coverage = readCoverage(graphics, view);
    std::size_t changes = 0;
    int peak = 0;
    for (int row = 0; row < cold->h; ++row) {
        for (int column = 0; column < cold->w; ++column) {
            const auto first = pixel(cold, column, row);
            const auto last = pixel(returned, column, row);
            if (first == last) {
                continue;
            }
            const auto localColumn = column - view.viewport.leftPixels;
            const auto localRow = row - view.viewport.topPixels;
            const auto changedSupport = std::ranges::any_of(plan.departedTiles, [&](const auto& crop) {
                return localColumn - crop.leftPixels < crop.widthPixels &&
                       localRow - crop.topPixels < crop.heightPixels;
            });
            require(changedSupport && subpixel::covers(plan, column, row),
                    "flight return changed outside the preceding footprint");
            ++changes;
            for (std::size_t channel = 0; channel < first.size(); ++channel) {
                peak = std::max(peak, std::abs(first[channel] - last[channel]));
            }
            if (changes == 1) {
                std::printf("[flight-terrain] return crop (%d,%d) | red %d -> %d, covered %u/16\n", column, row,
                            first[0], last[0],
                            static_cast<unsigned>(coverage.at(localRow * view.viewport.widthPixels + localColumn)));
            }
        }
    }
    std::printf("[flight-terrain] cold vs returned | %zu changed inside departed support, peak %d RGB8\n", changes,
                peak);
}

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
