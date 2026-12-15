#include "../../../@simulation/test/matter/ControlVolumes.hpp"
#include "GpuContractTests.hpp"
#include "globe/Readback.hpp"
#include "globe/StellarTests.hpp"
#include <algorithm>
#include <cstdio>

namespace derivean::application::test {
namespace globe {
namespace {
using namespace engine::planetView;
constexpr engine::planetaryLight::PlanetaryLight lamp{{-1, 0, 0}, 149'597'870'700., 1361};

void checkSurfaceVaryings(Graphics& graphics) {
    const render::OpaqueSurface triangle{
        {0, 0, 8, 8},
        {
            {{-1, 1, 0.5f}, {1, 0, 0, 1}},
            {{1, 1, 0.5f}, {0, 1, 0, 1}},
            {{-1, -1, 0.5f}, {0, 0, 1, 1}},
        },
    };
    const auto image = draw(graphics, triangle);
    // At pixel center (1.5, 2.5) the red, green and blue weights are 8/16, 3/16 and 5/16.
    comparePixel(image, 1, 2, {128, 48, 80});
    comparePixel(image, 2, 1, {128, 80, 48});
}

void checkSurface(Graphics& graphics, const Source& source, std::vector<State>& material) {
    render::GlobeCache cache;
    constexpr SDL_Rect viewport{17, 15, 301, 201};
    constexpr int centerColumn = viewport.x + viewport.w / 2;
    constexpr int centerRow = viewport.y + viewport.h / 2;
    constexpr Color emission{168, 124, 78}; // S08 readback, docs/seeded-display.md
    Projection projection{};
    projection.fields = source.matter->fields;
    projection.camera = {{0.5, 0.5, 0.5}, {0, 0, 1}, {1, 0, 0}, {0, 1, 0}, 3.01, 2.01, 3};
    const auto prepare = [&](bool daylight = false) {
        return checked(render::prepareGlobe(source, projection, viewport, daylight ? &lamp : nullptr, 1, cache));
    };
    auto surface = prepare();
    const auto first = draw(graphics, surface);
    comparePixel(first, centerColumn, centerRow, emission);
    comparePixel(first, centerColumn - 49, centerRow + 49, emission);
    comparePixel(first, centerColumn - 51, centerRow, {});
    std::ranges::reverse(surface.triangles);
    compareImages(first, draw(graphics, surface));

    // The rear layer is 6000 K. Turning the camera exposes it, changing the lamp alone cannot.
    projection.camera.towardCamera = {0, 0, -1};
    projection.camera.right = {-1, 0, 0};
    const auto rear = draw(graphics, prepare());
    require(pixel(rear, centerColumn, centerRow)[2] > 200, "expected hot rear face");
    projection.camera.towardCamera = {-1, 0, 0};
    projection.camera.up = {0, 0, 1};
    projection.camera.right = {0, -1, 0};
    const auto dark = draw(graphics, prepare());
    const auto lit = draw(graphics, prepare(true));
    comparePixel(dark, centerColumn, centerRow - 35, emission);
    comparePixel(lit, centerColumn, centerRow, {});
    require(pixel(lit, centerColumn, centerRow - 35)[2] > 140, "missing reflection from the −X face");
    compareImages(dark, draw(graphics, prepare()));

    // Zoom into the gap, switch inventory at the same revision, then invalidate the optical state.
    projection.camera.heightMeters *= 0.25;
    projection.camera.widthMeters *= 0.25;
    const auto zoomed = draw(graphics, prepare());
    comparePixel(zoomed, centerColumn, centerRow - 35, {});
    projection.fields =
        checked(world::makeMatterView(simulation::test::separatedLayers(), 1, simulation::test::controlLayout))->fields;
    require(!render::prepareGlobe(source, projection, viewport, nullptr, 1, cache), "accepted foreign inventory");
    projection.fields = source.matter->fields;
    material.front().purpose = simulation::thermodynamics::EvaluationPurpose::condensedReference;
    require(!render::prepareGlobe(source, projection, viewport, nullptr, 1, cache), "reused invalid optical state");
    material.front().purpose = simulation::thermodynamics::EvaluationPurpose::occupiedVolume;
    for (auto& state : material) {
        state.temperatureKelvin = 3206.33;
    }
    projection.camera.heightMeters *= 4;
    projection.camera.widthMeters *= 4;
    comparePixel(draw(graphics, prepare()), centerColumn, centerRow + 35, emission);
}

void checkSection(Graphics& graphics, const Source& source) {
    render::GlobeCache cache;
    Projection projection{};
    projection.fields = source.matter->fields;
    projection.section = checked(world::readSection(source.matter, simulation::test::frontSection(1, 0.5)));
    projection.scale = {Layer::iron, 29.75, 30.25, "%"};
    for (const auto& extent : projection.fields->extents) {
        projection.valuesByPoint.push_back(world::volumeCentroid(extent).coordinateZ > 0.5 ? 30.0625 : 29.75);
    }
    projection.marker = world::SectionCoordinate{0.5, 0.125};
    constexpr SDL_Rect viewport{19, 11, 400, 400};
    const auto cut = [&](bool daylight) {
        return draw(graphics,
                    checked(render::prepareGlobe(source, projection, viewport, daylight ? &lamp : nullptr, 2, cache)));
    };
    const auto image = cut(false);
    compareImages(image, cut(true));
    comparePixel(image, 219, 61, {222, 144, 126}); // Halfway from ivory to red after square-root weighting.
    comparePixel(image, 234, 61, {255, 255, 255});
    comparePixel(image, 219, 211, {});
    comparePixel(image, 219, 361, {28, 91, 188});
    comparePixel(image, 18, 361, {});
    projection.scale = {Layer::pressure, 0, 160, "GPa"};
    std::ranges::fill(projection.valuesByPoint, 0);
    comparePixel(cut(false), 219, 361, {43, 27, 85});
    projection.valuesByPoint.clear();
    require(!render::prepareGlobe(source, projection, viewport, nullptr, 2, cache),
            "missing section values shown as zero");
}
} // namespace
} // namespace globe

bool verifyGlobe(render::device::GraphicsDevice& graphics) try {
    using namespace globe;
    checkSurfaceVaryings(graphics);
    const auto matter =
        checked(world::makeMatterView(simulation::test::separatedLayers(), 1, simulation::test::controlLayout));
    // Optical inputs only. No equilibrium or gravity is inferred from this S01 test inventory.
    std::vector<State> material;
    for (const auto& extent : matter->fields->extents) {
        State state{};
        state.temperatureKelvin = world::volumeCentroid(extent).coordinateZ > 0.5 ? 3206.33 : 6000;
        material.push_back(std::move(state));
    }
    const simulation::gravity::GravityMechanics mechanics{};
    const engine::planetView::Source source{matter, material, mechanics, {{}, 1, matter->fields}};
    checkSurface(graphics, source, material);
    checkSection(graphics, source);
    checkStellarSky(graphics, source);
    return true;
} catch (const std::exception& failure) {
    std::fprintf(stderr, "[globe] %s\n", failure.what());
    return false;
}
} // namespace derivean::application::test
