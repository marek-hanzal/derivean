#include "Report.hpp"
#include "../GravityReport.hpp"
#include "../SectionImage.hpp"
#include "../hydrostatic/Projection.hpp"
#include "Layout.hpp"
#include "Panel.hpp"
#include "calculation-acceptance/Expect.hpp"
#include "hydrostatic-balance/fn/Balance.hpp"
#include "hydrostatic-geometry/constant/LayerVolumeTolerance.hpp"
#include "initial-planet/ControlInputs.hpp"
#include "initial-planet/fn/InitializePlanet.hpp"
#include "matter-section/fn/ReadSection.hpp"
#include "section/fn/ProjectThermalSurface.hpp"
#include <chrono>
#include <cmath>
#include <cstdio>

namespace derivean::application::test {
namespace initialPlanet {
namespace {
using engine::test::compare;
using engine::test::require;
using gravity::checked;
using Clock = std::chrono::steady_clock;

std::array<engine::initialPlanet::Initialization, 2> initializePair(unsigned surfaceRefinements,
                                                                    std::optional<double> originalMassFactor) {
    require(surfaceRefinements == 1 || surfaceRefinements == 2, "S07 expected one or two refinements");
    using simulation::test::initialControls::shellCount;
    const double limit = simulation::hydrostatic::coarseForceResidualLimit(surfaceRefinements);
    simulation::initialPlanet::Parameters baseline{};
    if (originalMassFactor) {
        baseline.massKilograms = simulation::test::initialControls::original.massKilograms * *originalMassFactor;
    }
    std::array controls{baseline, baseline};
    controls.back().potentialTemperatureKelvin += 100;
    std::array<engine::initialPlanet::Initialization, 2> bodies{};
    std::array<std::string, 2> errors;
    // One worker per independent store, including the caller. Report both failures before any rendering.
    engine::WorkQueue{bodies.size()}.runBatch(bodies.size(), [&](std::size_t index) {
        engine::initialPlanet::Store store;
        engine::WorkQueue queue{1};
        const auto parameters = controls[index];
        auto result = engine::initialPlanet::initializePlanet(store, store.read(), queue, 1, parameters, shellCount,
                                                              surfaceRefinements, 0, limit);
        if (!result) {
            require(!store.read(), "S07 failed initialization published a sample");
            errors[index] = std::format("\nS07 {} kg, {} K, {} shells, {} refinements, limit {}: {}",
                                        parameters.massKilograms, parameters.potentialTemperatureKelvin, shellCount,
                                        surfaceRefinements, limit, result.error().reason);
            return;
        }
        const auto& sample = result->planet.sample;
        require(result->parameters == parameters && sample && sample == store.read() && sample->time.step == 0 &&
                    sample->time.elapsedSeconds == 0,
                "S07 expected the requested sample at time zero");
        bodies[index] = std::move(*result);
    });
    require(errors.front().empty() && errors.back().empty(),
            "S07 no comparison written" + errors.front() + errors.back());
    return bodies;
}

void addViews(SectionImage& image, const Panel& panel, std::size_t index, double scale) {
    const auto surface = [&](int column, world::Vector3Double towardCamera) {
        const auto rectangle = viewport(column, index);
        const double height = rectangle.h * scale;
        const render::OrthographicView camera{{}, towardCamera, {0, 0, 1}, height, 2 * height};
        image.surfaces.push_back(checked(render::projectThermalSurface(panel.projection, lighting, camera, rectangle)));
    };
    surface(surfaceColumn, {-3, -4, 0});
    surface(nightColumn, {1, 0, 0});
    const auto cut = viewport(sectionColumn, index);
    const double span = cut.w * scale;
    const world::SectionPlane plane{{-span / 2, -span / 2, 0}, {span, 0, 0}, {0, span, 0}, false};
    const auto section = checked(world::readSection(panel.matter, plane));
    require(!section.patches.empty(), "S07 empty XY section");
    const SDL_FRect rectangle{float(cut.x), float(cut.y), float(cut.w), float(cut.h)};
    image.triangles.append_range(
        checked(render::projectThermalSection(panel.projection, lighting, section, rectangle)));
}

void comparePanels(const Panel& reference, const Panel& warmer) {
    require(reference.matter->fields != warmer.matter->fields &&
                reference.matter->fields->extents.size() == warmer.matter->fields->extents.size(),
            "S07 expected independent stores with identical resolution");
    const auto& first = reference.balance;
    const auto& second = warmer.balance;
    constexpr double tolerance = 2 * simulation::hydrostatic::relativeLayerVolumeTolerance;
    compare(first.ironMassKilograms, second.ironMassKilograms, "S07 equal Fe kg", tolerance * first.ironMassKilograms);
    compare(first.silicateMassKilograms, second.silicateMassKilograms, "S07 equal Mg2SiO4 kg",
            tolerance * first.silicateMassKilograms);
    std::puts(std::format("S07 change | equivalent radius {:+.9g} m, +X surface {:+.9g} m, internal {:+.12g} J, "
                          "gravity {:+.12g} J",
                          warmer.volumeRadiusMeters - reference.volumeRadiusMeters,
                          warmer.probes.back().distanceMeters - reference.probes.back().distanceMeters,
                          second.internalEnergyJoules - first.internalEnergyJoules,
                          second.gravitationalEnergyJoules - first.gravitationalEnergyJoules)
                  .c_str());
}
} // namespace
} // namespace initialPlanet

bool saveInitialPlanetReport(const char* destination, unsigned surfaceRefinements,
                             std::optional<double> originalMassFactor) {
    using namespace initialPlanet;
    const auto start = Clock::now();
    auto [reference, warmer] = initializePair(surfaceRefinements, originalMassFactor);
    const auto initialized = Clock::now();
    // Five-kilometre increments keep the diagnostic cameras fixed across angular refinements.
    const double scale = 5000 * std::ceil(hydrostatic::commonMetersPerPixel(reference.planet, warmer.planet) / 5000);
    std::puts(std::format("S07 pair | {} refinements, {:.3f} s initialization, {} m/pixel", surfaceRefinements,
                          std::chrono::duration<double>(initialized - start).count(), scale)
                  .c_str());
    const std::array panels{inspect(std::move(reference), scale), inspect(std::move(warmer), scale)};
    comparePanels(panels.front(), panels.back());
    SectionImage image;
    image.labels = labelsForPair(panels, scale, originalMassFactor);
    for (std::size_t index = 0; index < panels.size(); ++index) {
        addViews(image, panels[index], index, scale);
    }
    image.verifyPixels = [&](SDL_Surface* pixels) {
        checkPixels(pixels, panels, scale);
    };
    const bool saved = saveSectionImage(image, destination);
    std::puts(std::format("S07 probes, projection, readback and PNG | {:.3f} s",
                          std::chrono::duration<double>(Clock::now() - initialized).count())
                  .c_str());
    return saved;
}
} // namespace derivean::application::test
