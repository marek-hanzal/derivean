#include "Report.hpp"
#include "../GravityReport.hpp"
#include "../SectionImage.hpp"
#include "Layout.hpp"
#include "Panel.hpp"
#include "calculation-acceptance/Expect.hpp"
#include "hydrostatic/fn/InitializePlanet.hpp"
#include "thermodynamics/constant/ComponentKeys.hpp"
#include <chrono>
#include <cstdio>
#include <limits>

namespace derivean::application::test {
namespace hydrostatic {
using engine::test::compare;
using engine::test::require;
using gravity::checked;
using Clock = std::chrono::steady_clock;

namespace {
engine::hydrostatic::Initialization initializeIron(double temperatureKelvin, unsigned refinements) {
    using namespace simulation::hydrostatic;
    constexpr auto iron = simulation::thermodynamics::ironComponent;
    constexpr double massKilograms = 1e22;
    const double limit = refinements == 1 ? 1.0 / 6 : 1.0 / 12;
    RadialInput input{{{iron, massKilograms}},
                      {{1, 4, {{iron, 1}}, temperatureKelvin, {}, {}, ShellSpacing::uniformCubeRootMass}},
                      evaluateMaterial,
                      4e9,
                      128,
                      1e-12};
    engine::WorkQueue queue{1};
    engine::hydrostatic::Store store;
    auto result =
        engine::hydrostatic::initializePlanet(store, store.read(), queue, 1, std::move(input), refinements, 0, limit);
    if (!result) {
        throw std::runtime_error(
            std::format("S06 Fe {} K, refinement {}: {}", temperatureKelvin, refinements, result.error().reason));
    }
    const auto& sample = result->sample;
    require(sample && store.read() == sample && sample->time.elapsedSeconds == 0 && sample->time.step == 0,
            "S06 expected an accepted sample at time zero");
    for (const auto& state : result->material) {
        require(state.components.size() == 1 && state.components.front().component == iron, "S06 expected pure Fe");
        compare(std::round(state.temperatureKelvin), temperatureKelvin, "S06 displayed temperature K");
    }
    return std::move(*result);
}

void addViews(SectionImage& image, const Panel& panel, std::size_t index, double metersPerPixel,
              double arrowScaleSecondsSquared) {
    const auto surface = surfaceViewport(index);
    const render::OrthographicView camera{
        {}, {9, -12, 20}, {0, 0, 1}, surface.h * metersPerPixel, 2 * surface.h * metersPerPixel};
    image.surfaces.push_back(
        checked(render::projectThermalSurface(panel.projection, gravity::gravityLighting, camera, surface)));
    const auto viewport = sectionViewport(index);
    const double width = viewport.w * metersPerPixel;
    const double height = viewport.h * metersPerPixel;
    const world::SectionPlane plane{{-width / 2, -height / 2, 0}, {width, 0, 0}, {0, height, 0}, false};
    const auto section = checked(world::readSection(panel.matter, plane));
    require(!section.patches.empty(), "S06 empty XY section");
    image.triangles.append_range(
        checked(render::projectGravitySection(panel.projection, gravity::gravityLighting, section, viewport,
                                              panel.observations.back().gravity, arrowScaleSecondsSquared)));
}

void compareBodies(const std::array<Panel, 2>& panels) {
    const auto& [cooler, hotter] = panels;
    require(cooler.matter->fields != hotter.matter->fields &&
                cooler.matter->fields->extents.size() == hotter.matter->fields->extents.size(),
            "S06 expected two independent runs with the same mesh resolution");
    compare(cooler.massKilograms, hotter.massKilograms, "S06 equal iron mass kg",
            8 * std::numeric_limits<double>::epsilon() * cooler.massKilograms);
    for (std::size_t ray = 0; ray < directions.size(); ++ray) {
        const auto [across, above] = directions[ray];
        // At fixed angular resolution the same outer triangles scale with the cube root of occupied volume.
        const double ratio = hotter.surfaceMeters[ray] / cooler.surfaceMeters[ray];
        const double volumeRatio = hotter.volumeRadiusMeters / cooler.volumeRadiusMeters;
        const auto direction = std::format("S06 ({},{})", across, above);
        compare(ratio, volumeRatio, direction + " surface radius ratio", 32 * std::numeric_limits<double>::epsilon());
        std::puts(std::format("{} | local change {:+.6f} m, volume radius change {:+.6f} m", direction,
                              hotter.surfaceMeters[ray] - cooler.surfaceMeters[ray],
                              hotter.volumeRadiusMeters - cooler.volumeRadiusMeters)
                      .c_str());
    }
}
} // namespace
} // namespace hydrostatic

bool saveHydrostaticReport(const char* destination, unsigned surfaceRefinements) {
    using namespace hydrostatic;
    // Independent stores at time zero. Limit the entire comparison to two workers, including the caller.
    constexpr std::array temperaturesKelvin{1500., 2400.};
    std::array<engine::hydrostatic::Initialization, temperaturesKelvin.size()> bodies{};
    const auto initializationStart = Clock::now();
    engine::WorkQueue{bodies.size()}.runBatch(bodies.size(), [&](std::size_t index) {
        bodies[index] = initializeIron(temperaturesKelvin[index], surfaceRefinements);
    });
    const auto start = Clock::now();
    auto& [cooler, hotter] = bodies;
    std::puts(std::format("S06 pair | refinement {}, maximum relative force residuals {:.8g}, {:.8g} | {:.3f} s",
                          surfaceRefinements, cooler.balance.diagnostics.maximumRelativeForceResidual,
                          hotter.balance.diagnostics.maximumRelativeForceResidual,
                          std::chrono::duration<double>(start - initializationStart).count())
                  .c_str());
    const double extent = std::max(framingRadiusMeters(cooler), framingRadiusMeters(hotter));
    // Keep the outermost vertex between pixel centers, including on an axis-aligned mesh.
    const double scale = extent / (framingRadiusPixels - 0.5);
    const std::array panels{inspectBody(std::move(cooler), scale), inspectBody(std::move(hotter), scale)};
    compareBodies(panels);
    const double arrowScale = 40 * scale / panels.front().observations.back().gravity.magnitudeMetersPerSecondSquared;
    std::puts(std::format("S06 {:.12g} m/pixel, arrow scale {:.12g} s²", scale, arrowScale).c_str());
    SectionImage image;
    image.labels = panelLabels(panels, scale);
    for (std::size_t index = 0; index < panels.size(); ++index) {
        addViews(image, panels[index], index, scale, arrowScale);
    }
    image.verifyPixels = [&](SDL_Surface* pixels) {
        for (std::size_t index = 0; index < panels.size(); ++index) {
            checkPixels(pixels, panels[index], index, scale, arrowScale);
        }
    };
    const bool saved = saveSectionImage(image, destination);
    std::puts(std::format("S06 probes, projection, readback and PNG | {:.3f} s",
                          std::chrono::duration<double>(Clock::now() - start).count())
                  .c_str());
    return saved;
}
} // namespace derivean::application::test
