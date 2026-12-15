#include "GpuContractTests.hpp"
#include "flight-terrain/FlightImages.hpp"
#include "flight-terrain/TerrainLightReference.hpp"
#include "voxel-render/fn/PrepareVoxelTerrain.hpp"
#include <cmath>
#include <cstdio>
#include <numbers>

namespace derivean::application::test {
namespace flightTerrain {
namespace {
constexpr render::VoxelLighting night{0, {0, -1, 0}, 10000};
constexpr render::VoxelLighting grazing{160000, {0, -1, -1}, 10000};
constexpr render::VoxelLighting overhead{160000, {0, 0, 1}, 10000};

Coverage corner(double shelfKelvin, unsigned revision, bool screen = false, double wallKelvin = 1200,
                unsigned blockers = 0) {
    ControlPoints wall, shelf;
    addBox(wall, {-0.25, 0, 0}, {0.25, 0.125, 0.5});
    for (unsigned layer = 0; layer < blockers; ++layer) {
        const double depth = -2. - layer * 0.25;
        addBox(wall, {-0.5, depth, -0.5}, {0.5, depth + 0.125, 0.625});
    }
    if (screen) {
        addBox(wall, {-0.25, -0.25, 0.03125}, {0.25, 0, 0.0625});
    }
    if (shelfKelvin > 0) {
        addBox(shelf, {-0.25, -0.25, -0.125}, {0.25, 0, 0});
    }
    return checked(buildCoverage(
        layers(std::move(wall), std::move(shelf), wallKelvin, shelfKelvin > 0 ? shelfKelvin : wallKelvin, revision)));
}

Color sampleCorner(GraphicsDevice& graphics, const Coverage& coverage, const render::VoxelLighting& lighting,
                   bool native = false, bool offscreen = false, Vector3Double eye = {0, -0.5, 0.125}) {
    auto view =
        checked(engine::camera::projectFlight({eye, {1, 0, 0}, {0, 0, 1}}, coverage.source.revision, {0, 0, 257, 257}));
    if (offscreen) {
        view.tangentHalfVertical = 0.125;
        view.originMeters = {-3, 5, -2};
    }
    auto terrain = prepare(coverage);
    if (native) {
        const auto frame = nativeFrame(coverage.source, {{-3, -3, -2}, {3, 2, 5}});
        terrain = prepare(coverage, &frame, terrain.get());
    }
    const auto image = renderImage(graphics, view, *terrain, lighting);
    if (native) {
        require(readNativeDistance(graphics, view, 128, 128) > 0, "missing native receiver");
    }
    return pixel(image, 128, 128);
}

enum class Neighbours { ring, stack, diagonal };

void checkCrowdedShadow(GraphicsDevice& graphics, Neighbours arrangement) {
    const bool stacked = arrangement != Neighbours::ring;
    const bool diagonal = arrangement == Neighbours::diagonal;
    const Vector3Double eye = diagonal ? Vector3Double{0.0625, -0.5, 0.09375} : Vector3Double{0, -0.5, 0.125};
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
    } else {
        addBox(points, {-1, -8, -1}, {1, -7.875, 1});
    }
    const auto closed = checked(buildCoverage(makeSource(points, 2, 1200), &open));
    const auto ray = checked(
        world::readSurfaceRay(closed.source.matter, {eye.coordinateX, -0.03125, eye.coordinateZ}, beam.towardLight));
    require(!ray.crossings.empty() && ray.crossings.front().entering, "missing S01 shadow caster");
    requireNear(ray.crossings.front().distanceMeters, 7.84375, 1e-10, "crowded S01 stellar ray (m)");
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
                diagonal  ? "diagonal"
                : stacked ? "stacked"
                          : "crowded",
                lit[0], shadow[0], cropped[0], native[0], page[0]);
    require(lit[0] > 30, "unlit crowded control");
    requireSameColor(shadow, expectedCorner(closed, 0), 1, "local candidates displaced the stellar blocker");
    requireSameColor(cropped, shadow, 0, "rebasing or cropping moved the shadow");
    requireSameColor(native, shadow, 1, "native lost the shadow in a crowd");
    requireSameColor(page, shadow, 1, "page lost the shadow in a crowd");
}

void checkMovingShadow(GraphicsDevice& graphics) {
    constexpr render::VoxelLighting beam{160000, {1, -1, 0}, 10000};
    std::shared_ptr<const render::FlightTerrain> previous;
    std::optional<Coverage> coverage;
    Color open{};
    // The camera is stationary. A detached block 1 km from the wall crosses only the stellar ray.
    for (unsigned revision = 1; revision <= 3; ++revision) {
        ControlPoints wall, block;
        const double left = revision == 2 ? 896 : 2048;
        addBox(wall, {-4096, 8192, -4096}, {4096, 8256, 4096});
        addBox(block, {left, 7168, -128}, {left + 256, 7184, 128});
        const auto source = layers(wall, block, 1200, 2700, revision);
        coverage = checked(buildCoverage(source, coverage ? &*coverage : nullptr));
        previous = prepare(*coverage, nullptr, previous.get());
        const auto view =
            checked(engine::camera::projectFlight({{}, {1, 0, 0}, {0, 0, 1}}, source.revision, {0, 0, 257, 257}));
        const auto actual = pixel(renderImage(graphics, view, *previous, beam), 128, 128);
        if (revision == 1) {
            open = actual;
            require(open[0] > 30, "unlit distant control");
        } else if (revision == 2) {
            requireSameColor(actual, expectedCorner(*coverage, 0), 1, "distant blocker did not cast its shadow");
        } else {
            requireSameColor(actual, open, 0, "stale distant shadow after the blocker moved away");
        }
    }
}

void checkHorizon(GraphicsDevice& graphics) {
    ControlPoints wall;
    addBox(wall, {-4096, 0, -4096}, {4096, 64, 4096});
    const auto coverage = checked(buildCoverage(makeSource(wall, 1, 2700)));
    const auto terrain = prepare(coverage);
    for (double angle : {0., std::numbers::pi / 3}) {
        const Vector3Double right{std::cos(angle), std::sin(angle), 0};
        const Vector3Double eye{1e7 * std::sin(angle), -1e7 * std::cos(angle), 0};
        auto view = checked(engine::camera::projectFlight({eye, right, {0, 0, 1}}, coverage.source.revision,
                                                          {0, 0, 257, 257}, Vector3Double{}));
        view.tangentHalfVertical = 0.001;
        requireSameColor(pixel(renderImage(graphics, view, *terrain, night), 128, 128), expectedCorner(coverage, 0), 1,
                         "thermal emission at 10000 km under a different anchor angle");
    }
}

void checkCorner(GraphicsDevice& graphics) {
    const auto open = corner(0, 1);
    const auto hot = corner(0, 2, false, 2700);
    const auto coldStep = corner(1200, 3);
    const auto hotStep = corner(2700, 4);
    const auto screened = corner(2700, 5, true);
    const auto blockedHot = corner(1200, 6, false, 2700);
    const double factor = viewFactor(256);
    requireNear(factor, viewFactor(128), 5e-6, "refined perpendicular view factor");
    const auto cold = sampleCorner(graphics, open, night);
    const auto glowing = sampleCorner(graphics, hot, night);
    const auto lit = sampleCorner(graphics, open, grazing);
    const auto shadow = sampleCorner(graphics, coldStep, grazing);
    const auto bounce = sampleCorner(graphics, coldStep, overhead);
    const auto neighbor = sampleCorner(graphics, hotStep, night);
    const auto hidden = sampleCorner(graphics, screened, night);
    std::printf("[terrain-lighting] view factor %.8f | red codes cold %d hot %d lit %d shadow %d bounce %d "
                "hot shelf %d screened %d\n",
                factor, cold[0], glowing[0], lit[0], shadow[0], bounce[0], neighbor[0], hidden[0]);
    requireSameColor(cold, expectedCorner(open, 0), 1, "cold face in darkness");
    requireSameColor(glowing, expectedCorner(hot, 0), 1, "hot face in darkness");
    requireSameColor(sampleCorner(graphics, blockedHot, grazing), glowing, 1, "shadow attenuated self emission");
    requireSameColor(shadow, cold, 1, "shelf failed to shadow the center ray");
    requireSameColor(lit, expectedCorner(open, 0, grazing), 1, "direct reflection on an open wall");
    require(lit[0] > shadow[0] + 30, "missing open stellar beam");
    // The projected shelf occupies 0.24854 of the cosine-weighted hemisphere. 4/16 differs by <0.0015.
    // For these materials this is under one code, plus one for display quantization.
    requireSameColor(neighbor, expectedCorner(hotStep, factor), 2, "thermal transfer to unlit wall");
    requireSameColor(bounce, expectedCorner(coldStep, factor, overhead), 2, "single diffuse stellar bounce");
    require(neighbor[0] > cold[0] + 10 && bounce[0] > cold[0] + 10, "indirect controls too dark");
    auto boosted = night;
    boosted.reflectionExposure = 256;
    requireSameColor(sampleCorner(graphics, hotStep, boosted), neighbor, 0, "stellar gain amplified a thermal path");
    boosted.emissionOnly = true;
    requireSameColor(sampleCorner(graphics, hotStep, boosted), cold, 0, "emission diagnostic included a reflection");
    requireSameColor(hidden, cold, 1, "hot shelf leaked through an opaque 31.25 mm layer");
    requireSameColor(sampleCorner(graphics, hotStep, night, false, true), neighbor, 0,
                     "cropping out the emitter or rebasing changed incident light");
    requireSameColor(sampleCorner(graphics, hotStep, night, true), neighbor, 1, "native thermal reflection");
    requireSameColor(sampleCorner(graphics, coldStep, grazing, true), shadow, 1, "native shadow");
    requireSameColor(sampleCorner(graphics, open, grazing), lit, 0, "old shadow survived removal");
    const auto projection = controlProjection({0, 0, 0.125}, 0.5);
    const auto geometry = checked(grid::buildGeometry(hotStep.source.matter, {{-3, -3, -2}, {3, 2, 5}}));
    const auto local = checked(render::prepareVoxelTerrain(std::array{geometry}, *hotStep.source.material));
    requireSameColor(pixelAt(draw(graphics, local, projection, night), projection, {0, 0, 0.125}), neighbor, 1,
                     "orthographic thermal reflection");
    auto previous = prepare(coldStep);
    auto previousCoverage = coldStep;
    for (bool heated : {true, false}) {
        const auto source = heated ? hotStep.source : corner(1200, 5).source;
        previousCoverage = checked(buildCoverage(source, &previousCoverage));
        previous = prepare(previousCoverage, nullptr, previous.get());
        const auto view = checked(
            engine::camera::projectFlight({{0, -0.5, 0.125}, {1, 0, 0}, {0, 0, 1}}, source.revision, {0, 0, 257, 257}));
        requireSameColor(pixel(renderImage(graphics, view, *previous, night), 128, 128), heated ? neighbor : cold, 1,
                         "stale thermal reflection on stationary receiver");
    }
    measureTerrainLighting(graphics, hotStep);
    // The first cold plate covers the entire beam. Identical plates behind it cannot affect this corner.
    constexpr render::VoxelLighting beam{160000, {0, -1, 0}, 10000};
    for (unsigned count : {1u, 16u}) {
        const auto covered = corner(2700, 7, false, 1200, count);
        const auto exterior = sampleCorner(graphics, covered, beam);
        const auto native = sampleCorner(graphics, covered, beam, true);
        std::printf("[terrain-lighting] %u plates | thermal red %d exterior %d native %d\n", count, neighbor[0],
                    exterior[0], native[0]);
        requireSameColor(exterior, neighbor, 1, "hidden stellar blockers displaced thermal reflection");
        requireSameColor(native, neighbor, 1, "native lost thermal reflection behind a stellar blocker");
    }
}
} // namespace
} // namespace flightTerrain

bool verifyTerrainLighting(render::device::GraphicsDevice& graphics) {
    try {
        flightTerrain::checkCorner(graphics);
        flightTerrain::checkMovingShadow(graphics);
        flightTerrain::checkHorizon(graphics);
        flightTerrain::checkCrowdedShadow(graphics, flightTerrain::Neighbours::ring);
        flightTerrain::checkCrowdedShadow(graphics, flightTerrain::Neighbours::stack);
        const bool stationary = flightTerrain::checkOrthographicShadow(graphics);
        flightTerrain::checkCrowdedShadow(graphics, flightTerrain::Neighbours::diagonal);
        voxelTerrain::require(stationary, "a local shelf removed the remote stellar shadow");
        return true;
    } catch (const std::exception& failure) {
        std::fprintf(stderr, "[terrain-lighting] FAIL | %s\n", failure.what());
        return false;
    }
}
} // namespace derivean::application::test
