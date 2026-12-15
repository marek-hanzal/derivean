#include "GpuContractTests.hpp"
#include "flight-terrain/FlightWalls.hpp"
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <numbers>

namespace derivean::application::test {
namespace flightTerrain {
namespace {
constexpr render::VoxelLighting night{0, {0, -1, 0}, 10000};
constexpr render::VoxelLighting grazing{160000, {0, -1, -1}, 10000};
constexpr render::VoxelLighting overhead{160000, {0, 0, 1}, 10000};

Coverage corner(double shelfKelvin, unsigned revision, bool screen = false, double wallKelvin = 1200) {
    ControlPoints wall, shelf;
    addBox(wall, {-0.25, 0, 0}, {0.25, 0.125, 0.5});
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
                   bool native = false) {
    const auto view = checked(engine::camera::projectFlight({{0, -0.5, 0.125}, {1, 0, 0}, {0, 0, 1}},
                                                            coverage.source.revision, {0, 0, 257, 257}));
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

// Integrate cos(receiver) cos(source) dA / (pi distance²) from the centre pixel to the 0.5 × 0.25 m shelf.
// Coordinates in units of the receiver's 0.125 m height. Independent of direction sampling in the shader.
double viewFactor(int divisions) {
    const double spacing = 2. / divisions;
    double sum = 0;
    for (int row = 0; row < divisions; ++row) {
        for (int column = -divisions; column < divisions; ++column) {
            const double across = (column + 0.5) * spacing;
            const double depth = (row + 0.5) * spacing;
            const double squared = 1 + across * across + depth * depth;
            sum += depth / (squared * squared);
        }
    }
    return sum * spacing * spacing / std::numbers::pi;
}

render::VoxelMaterialTexture texture(const Coverage& coverage, std::uint32_t point) {
    const grid::ExposedContribution exposed{point, 1};
    return checked(render::selectVoxelMaterial({&exposed, 1}, *coverage.source.material)).value().texture;
}

Color expectedCorner(const Coverage& coverage, double factor, double overheadWattsPerSquareMeter = 0) {
    const auto wall = texture(coverage, 0);
    const auto shelf = texture(coverage, static_cast<std::uint32_t>(coverage.source.material->size() - 1));
    std::array<double, 3> radiance{};
    for (unsigned channel = 0; channel < 3; ++channel) {
        const auto diffuse = [channel](const auto& material) {
            return (1. - material.emissionAndGloss[3]) * material.reflectanceAndRoughness[channel];
        };
        const double incident =
            shelf.emissionAndGloss[channel] + diffuse(shelf) * overheadWattsPerSquareMeter / std::numbers::pi;
        radiance[channel] = std::max(0., wall.emissionAndGloss[channel] + diffuse(wall) * incident * factor);
    }
    Color expected{};
    for (unsigned channel = 0; channel < 3; ++channel) {
        const double linear =
            radiance[channel] / (night.halfResponseWattsPerSquareMeterSteradian + std::ranges::max(radiance));
        const auto encoded = linear <= 0.0031308 ? 12.92 * linear : 1.055 * std::pow(linear, 1 / 2.4) - 0.055;
        expected[channel] = static_cast<int>(std::lround(255 * encoded));
    }
    return expected;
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
    require(lit[0] > shadow[0] + 30, "missing open stellar beam");
    // The projected shelf occupies 0.24854 of the cosine-weighted hemisphere. 4/16 differs by <0.0015.
    // For these materials this is under one code, plus one for display quantization.
    requireSameColor(neighbor, expectedCorner(hotStep, factor), 2, "thermal transfer to unlit wall");
    requireSameColor(bounce, expectedCorner(coldStep, factor, overhead.irradianceWattsPerSquareMeter), 2,
                     "single diffuse stellar bounce");
    require(neighbor[0] > cold[0] + 10 && bounce[0] > cold[0] + 10, "indirect controls too dark");
    requireSameColor(hidden, cold, 1, "hot shelf leaked through an opaque 31.25 mm layer");
    requireSameColor(sampleCorner(graphics, hotStep, night, true), neighbor, 1, "native heat transfer");
    requireSameColor(sampleCorner(graphics, coldStep, grazing, true), shadow, 1, "native shadow");
    requireSameColor(sampleCorner(graphics, open, grazing), lit, 0, "old shadow survived removal");
}
} // namespace
} // namespace flightTerrain

bool verifyTerrainLighting(render::device::GraphicsDevice& graphics) {
    try {
        flightTerrain::checkCorner(graphics);
        return true;
    } catch (const std::exception& failure) {
        std::fprintf(stderr, "[terrain-lighting] FAIL | %s\n", failure.what());
        return false;
    }
}
} // namespace derivean::application::test
