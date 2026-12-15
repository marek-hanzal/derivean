#include "GpuContractTests.hpp"
#include "flight-terrain/SampleCorner.hpp"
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
        const bool stationary = flightTerrain::checkOrthographicShadow(graphics);
        flightTerrain::checkCrowdedShadows(graphics);
        voxelTerrain::require(stationary, "orthographic shadow changed with a local shelf or missed a stellar bounce");
        return true;
    } catch (const std::exception& failure) {
        std::fprintf(stderr, "[terrain-lighting] FAIL | %s\n", failure.what());
        return false;
    }
}
} // namespace derivean::application::test
