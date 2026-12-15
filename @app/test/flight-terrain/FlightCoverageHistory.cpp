#include "flight-coverage/schema/FlightCoverageBudget.hpp"
#include "flight-coverage/schema/FlightCoveragePlan.hpp"
#include "flight-terrain/FlightSubpixel.hpp"
#include "surface-height/fn/SurfaceHeight.hpp"
#include <algorithm>
#include <cmath>
#include <cstdio>

namespace derivean::application::test::flightTerrain {
namespace {
// With a 256 px focal length the box spans ±x/640 in [128,192) from image centre.
// The tetrahedron spans ±|x|/32 in [-16,-8). Both miss every centre before and after the shift.
void checkMovingSilhouettes(GraphicsDevice& graphics) {
    double worstError = 0;
    for (bool tapered : {false, true}) {
        for (unsigned revision : {1U, 2U, 3U}) {
            const double shift = revision == 2 ? (tapered ? 16. : 4.) : 0.;
            ControlPoints points;
            if (tapered) {
                const world::MaterialVolume shape{{Vector3Double{-1280, 8192, shift - 40}, {-1280, 8192, shift + 40},
                                                   {0, 8192, shift}, {-1267.5, 8320, shift}}};
                points.push_back(engine::test::voxelControl::uniformMatter(shape, 0));
            } else {
                addBox(points, {1280, -10, shift - 2}, {1408, 4096, shift + 2});
            }
            const auto coverage = checked(buildCoverage(makeSource(points, revision, 2700)));
            auto view = side(coverage, {});
            view.tangentHalfVertical = drawable.heightPixels / 512.;
            const auto image = renderImage(graphics, view, *prepare(coverage), emissionOnly);
            const auto samples = readCoverage(graphics, view);
            double area = 0;
            for (int column = tapered ? 240 : 384; column < (tapered ? 248 : 448); ++column) {
                for (int row = 159; row <= 160; ++row) {
                    if (pixel(image, drawable.leftPixels + column, drawable.topPixels + row) != Color{}) {
                        area += samples.at(row * drawable.widthPixels + column) / 16.;
                    }
                }
            }
            // At shift 4 the box spans [x/704, 3x/640]. On the 4×4 grid the .625 and .875
            // rows together contribute one row across the strip, in addition to the .375 row.
            const double expected = tapered ? 6 : 32;
            std::printf("[flight-terrain] %s revision %u area %.4f expected %.0f px^2\n",
                        tapered ? "tapered" : "eye crossing", revision, area, expected);
            worstError = std::max(worstError, std::abs(area - expected));
        }
    }
    // A one-column raster shift at each of two quarter-row crossings changes the area by 0.5 px².
    requireNear(worstError, 0, 0.5, "moving silhouette coverage (px^2)");
}
} // namespace

void checkReturnCoverage(GraphicsDevice& graphics, const FlightView& view, const Coverage& source,
                         const render::FlightTerrain&, const Image& cold, const Image& returned) {
    const auto& plan = graphics.voxelTerrainResources().flight().coverage().plan;
    const auto coverage = readCoverage(graphics, view);
    for (int row = 0; row < cold->h; ++row) {
        for (int column = 0; column < cold->w; ++column) {
            const auto first = pixel(cold, column, row);
            const auto last = pixel(returned, column, row);
            if (first == last) {
                continue;
            }
            const auto horizontal = column - view.viewport.leftPixels;
            const auto vertical = row - view.viewport.topPixels;
            // The one crop in this cell spans both the prior and the current support.
            constexpr auto edge = render::FlightCoverageBudget::tileEdgePixels;
            const auto prior = std::ranges::any_of(plan.departedTiles, [&](const auto& crop) {
                return horizontal / edge == crop.leftPixels / edge && vertical / edge == crop.topPixels / edge;
            });
            require(prior && std::ranges::any_of(plan.rectangles,
                                                 [&](const auto& crop) {
                                                     const auto [left, top, width, height] = crop.drawable;
                                                     return column - left < width && row - top < height;
                                                 }),
                    "flight return changed outside a refined history cell");
            require(coverage.at(vertical * view.viewport.widthPixels + horizontal) == 16, "front lost coverage");
            const auto ray = checked(engine::camera::pixelRay(view, horizontal, vertical));
            const auto reading = checked(world::readSurfaceRay(source.source.matter, ray.originMeters, ray.direction));
            require(!reading.crossings.empty(), "return missed the front");
            requireNear(reading.crossings.front().positionMeters.coordinateY, 8192, 1e-8, "return plane (m)");
            // At this fully illuminated plane the binary16 spacing is at most 2^-11.
            // A centre value and its pixel average may straddle one RGB8 quantizer boundary.
            requireSameColor(first, last, 1, "return changed the illuminated plane");
        }
    }
}

void checkCoverageHistory(GraphicsDevice& graphics) {
    auto& resources = graphics.voxelTerrainResources().flight();
    // A 0.6 px cube uncovers the edge of a wide plate.
    for (unsigned revision : {1U, 2U}) {
        ControlPoints points;
        addBox(points, {136, 4096, 136}, {776, 8192, 776});
        const double offset = (revision - 1) * 192.;
        addBox(points, {33.6 + offset, 2048, 81.6}, {38.4 + offset, 2052.8, 86.4});
        const auto coverage = checked(buildCoverage(makeSource(points, revision, 2700)));
        auto view = side(coverage, {});
        view.tangentHalfVertical = drawable.heightPixels / 512.;
        const auto terrain = prepare(coverage);
        const auto first = renderImage(graphics, view, *terrain, emissionOnly);
        if (revision == 1) {
            continue;
        }
        constexpr auto sample = 149 * drawable.widthPixels + 260;
        int hits = 0;
        for (int index = 0; index < 400; ++index) {
            const int row = index / 20;
            const auto ray =
                checked(engine::camera::cameraRay(view, (260 + (index % 20 + 0.5) / 20) / drawable.widthPixels,
                                                  (149 + (row + 0.5) / 20) / drawable.heightPixels));
            hits += !checked(world::readSurfaceRay(coverage.source.matter, ray.originMeters, ray.direction))
                         .crossings.empty();
        }
        const auto count = readCoverage(graphics, view).at(sample);
        require(hits == 300 && count == 12, "uncovered plate must fill three quarters of its pixel");
        // Abandon an unsubmitted projection, then change speed without moving.
        auto proposed = view;
        proposed.eyeMeters.coordinateX += 0.125;
        require(render::prepareFlightDraw(graphics, first->w, first->h, proposed, *terrain), "abandoned proposal");
        resources.publishCoverage(false);
        view.speedMetersPerSecond *= 2;
        const auto returned = renderImage(graphics, view, *terrain, emissionOnly);
        require(readCoverage(graphics, view).at(sample) == count, "map return lost uncovered plate");
        requireSameImage(first, returned);
        std::printf("[flight-terrain] return plate (273,168) S01 %d/400 GPU %u/16\n", hits,
                    static_cast<unsigned>(count));
    }
    checkMovingSilhouettes(graphics);
}
} // namespace derivean::application::test::flightTerrain
