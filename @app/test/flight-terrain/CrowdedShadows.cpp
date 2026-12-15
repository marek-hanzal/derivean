#include "flight-terrain/FlightImages.hpp"
#include "flight-terrain/SampleCorner.hpp"
#include "flight-terrain/TerrainLightReference.hpp"
#include <cstdio>

namespace derivean::application::test::flightTerrain {
namespace {
enum class Neighbours { ring, stack, diagonal, closeRing };

void checkCrowdedShadow(GraphicsDevice& graphics, Neighbours arrangement) {
    const bool closeRing = arrangement == Neighbours::closeRing;
    const bool stacked = arrangement == Neighbours::stack || arrangement == Neighbours::diagonal;
    const bool diagonal = arrangement == Neighbours::diagonal;
    const Vector3Double eye =
        (diagonal || closeRing) ? Vector3Double{0.0625, -0.5, 0.09375} : Vector3Double{0, -0.5, 0.125};
    constexpr render::VoxelLighting beam{160000, {0, -1, 0}, 10000};
    ControlPoints points;
    addBox(points, {-0.25, 0, 0}, {0.25, 0.125, 0.5});
    if (stacked) {
        // Both stacks are outside local reach. In the diagonal case each separate gap is only
        // 0.875 m, so a one-metre expansion along each axis includes the whole stack.
        for (int layer = 0; layer < 16; ++layer) {
            const double depth = -2. - layer * 0.25;
            if (diagonal) {
                addBox(points, {-1.5, depth, -1.25}, {-1.125, depth + 0.125, -0.875});
            } else {
                addBox(points, {1.3125, depth, 0}, {1.6875, depth + 0.125, 0.375});
            }
        }
    } else {
        // Eight small neighbouring boxes enter the local visibility budget, all outside the central beam.
        for (double across : {-0.75, 0., 0.75}) {
            for (double up : {-0.75, 0., 0.75}) {
                if (across != 0 || up != 0) {
                    addBox(points, {across - 0.0625, -0.25, up + 0.0625}, {across + 0.0625, -0.125, up + 0.1875});
                }
            }
        }
    }
    const auto open = checked(buildCoverage(makeSource(points, 1, 1200)));
    if (stacked) {
        addBox(points, {-0.125, -8, -0.0625}, {0.125, -7.875, 0.1875});
    } else if (closeRing) {
        addBox(points, {-1, -0.75, -1}, {1, -0.625, 1});
    } else {
        addBox(points, {-1, -8, -1}, {1, -7.875, 1});
    }
    const auto closed = checked(buildCoverage(makeSource(points, 2, 1200), &open));
    const auto ray = checked(
        world::readSurfaceRay(closed.source.matter, {eye.coordinateX, -0.03125, eye.coordinateZ}, beam.towardLight));
    require(!ray.crossings.empty() && ray.crossings.front().entering, "missing S01 shadow caster");
    requireNear(ray.crossings.front().distanceMeters, closeRing ? 0.59375 : 7.84375, 1e-10,
                "crowded S01 stellar ray (m)");
    const auto lit = sampleCorner(graphics, open, beam, false, false, eye);
    const auto shadow = sampleCorner(graphics, closed, beam, false, false, eye);
    const auto cropped = sampleCorner(graphics, closed, beam, false, true, eye);
    const auto native = sampleCorner(graphics, closed, beam, true, false, eye);
    const auto view =
        checked(engine::camera::projectFlight({eye, {1, 0, 0}, {0, 0, 1}}, closed.source.revision, {0, 0, 257, 257}));
    const auto tiled =
        checked(render::prepareFlightTerrain(closed, {}, nullptr, nullptr, std::array{surfaceTile(closed)}));
    const auto page = pixel(renderImage(graphics, view, *tiled, beam), 128, 128);
    require(readNativeDistance(graphics, view, 128, 128) > 0, "missing page receiver");
    std::printf("[terrain-lighting] %s | red codes lit %d shadow %d cropped %d native %d page %d\n",
                closeRing  ? "close ring"
                : diagonal ? "diagonal"
                : stacked  ? "stacked"
                           : "crowded",
                lit[0], shadow[0], cropped[0], native[0], page[0]);
    require(lit[0] > 30, "unlit crowded control");
    requireSameColor(shadow, expectedCorner(closed, 0), 1, "local candidates displaced the stellar blocker");
    requireSameColor(cropped, shadow, 0, "rebasing or cropping moved the shadow");
    requireSameColor(native, shadow, 1, "native lost the shadow in a crowd");
    requireSameColor(page, shadow, 1, "page lost the shadow in a crowd");
}

} // namespace

void checkCrowdedShadows(GraphicsDevice& graphics) {
    for (auto arrangement : {Neighbours::ring, Neighbours::stack, Neighbours::diagonal, Neighbours::closeRing}) {
        checkCrowdedShadow(graphics, arrangement);
    }
}
} // namespace derivean::application::test::flightTerrain
