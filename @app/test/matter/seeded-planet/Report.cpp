#include "Report.hpp"
#include "../GravityReport.hpp"
#include "../SectionImage.hpp"
#include "../initial-planet/Layout.hpp"
#include "Panel.hpp"
#include "Scale.hpp"
#include "calculation-acceptance/Expect.hpp"
#include "hydrostatic-balance/fn/Balance.hpp"
#include "initial-planet/ControlInputs.hpp"
#include "initial-planet/fn/InitializePlanet.hpp"
#include "matter-section/fn/ReadSection.hpp"
#include "section/fn/ProjectThermalSurface.hpp"
#include "seeded-planet/fn/InitializePlanet.hpp"
#include <chrono>
#include <cstdio>

namespace derivean::application::test {
namespace seededPlanet {
namespace {
using engine::test::require;
using gravity::checked;
using Clock = std::chrono::steady_clock;

Panel initialize(unsigned refinements, std::size_t index, double& seconds) {
    using simulation::test::initialControls::shellCount;
    const simulation::initialPlanet::Parameters parameters{};
    const double limit = simulation::hydrostatic::coarseForceResidualLimit(refinements);
    engine::initialPlanet::Store store;
    engine::WorkQueue queue{1};
    const auto start = Clock::now();
    const auto accept = [&](auto& body, const auto& mechanics) {
        seconds = std::chrono::duration<double>(Clock::now() - start).count();
        const auto& sample = body.sample;
        require(sample && store.read() == sample && sample->time.step == 0 && sample->time.elapsedSeconds == 0 &&
                    sample->matter && sample->matter->fields && mechanics.field &&
                    mechanics.field->fields == sample->matter->fields,
                "S08 comparison requires a committed sample with matching gravity at time zero");
        return inspect(sample->matter, std::move(body.material));
    };
    if (index == 0) {
        auto result = engine::initialPlanet::initializePlanet(store, store.read(), queue, 1, parameters, shellCount,
                                                              refinements, 0, limit);
        if (!result) {
            throw std::runtime_error("S07 control failed: " + result.error().reason);
        }
        require(result->parameters == parameters, "S07 control scenario changed");
        return accept(result->planet, result->planet.balance.mechanics);
    }

    const simulation::initialMixing::Settings settings{seeds.at(index - 1)};
    auto result = engine::seededPlanet::initializePlanet(store, store.read(), queue, 1, parameters, shellCount,
                                                         refinements, 0, limit, settings);
    if (!result) {
        throw std::runtime_error(std::format("S08 seed {} failed: {}", settings.seed, result.error().reason));
    }
    require(result->parameters == parameters && result->settings.seed == settings.seed &&
                result->settings.amplitude == settings.amplitude &&
                result->settings.lengthMeters == settings.lengthMeters &&
                result->version == simulation::initialMixing::algorithmVersion && result->shellCount == shellCount &&
                result->surfaceRefinements == refinements,
            "S08 reproduction parameters changed");
    return accept(*result, result->mechanics);
}

void addViews(SectionImage& image, const Panel& panel, const Panel& control, std::size_t index) {
    const render::OrthographicView camera{{}, towardCamera, up, spanMeters, 2 * spanMeters};
    image.surfaces.push_back(checked(render::projectThermalSurface(panel.projection, initialPlanet::lighting, camera,
                                                                   viewport(surfaceColumn, index))));
    std::array<std::vector<SDL_FColor>, scales.size()> colors;
    const auto& fields = *panel.matter->fields;
    // The legend covers the cut. Unexposed points stay transparent and cannot pass field projection.
    for (auto& field : colors) {
        field.resize(fields.extents.size());
    }
    for (const auto& patch : panel.section.patches) {
        const auto readings = values(panel, control, patch.point);
        for (std::size_t field = 0; field < scales.size(); ++field) {
            const auto [redChannel, greenChannel, blueChannel] = colorFor(scales[field], readings[field]);
            colors[field].at(patch.point) = {redChannel / 255.0f, greenChannel / 255.0f, blueChannel / 255.0f, 1};
        }
    }
    for (std::size_t field = 0; field < scales.size(); ++field) {
        const auto rectangle = viewport(fieldColumns[field], index);
        const SDL_FRect area{float(rectangle.x), float(rectangle.y), float(rectangle.w), float(rectangle.h)};
        image.triangles.append_range(checked(render::projectFieldSection(panel.section, area, fields, colors[field])));
    }
}
} // namespace
} // namespace seededPlanet

bool saveSeededPlanetReport(const char* destination, unsigned surfaceRefinements) {
    using namespace seededPlanet;
    require(surfaceRefinements == 1 || surfaceRefinements == 2, "S08 expected one or two refinements");
    Comparison panels{};
    std::array<double, std::tuple_size_v<Comparison>> seconds{};
    const auto start = Clock::now();
    engine::WorkQueue{panels.size()}.runBatch(panels.size(), [&](std::size_t index) {
        panels[index] = initialize(surfaceRefinements, index, seconds[index]);
    });
    const auto prepared = Clock::now();
    std::puts(std::format("S08 | {} refinements, {} workers, initialization S07 {:.3f} s, seeds {} {:.3f} s, "
                          "{} {:.3f} s, with probes and projections {:.3f} s",
                          surfaceRefinements, panels.size(), seconds[0], seeds[0], seconds[1], seeds[1], seconds[2],
                          std::chrono::duration<double>(prepared - start).count())
                  .c_str());
    verifyComparison(panels);
    SectionImage image;
    image.labels = comparisonLabels(panels);
    for (std::size_t index = 0; index < panels.size(); ++index) {
        addViews(image, panels[index], panels.front(), index);
    }
    image.verifyPixels = [&](SDL_Surface* pixels) {
        checkPixels(pixels, panels);
    };
    const bool saved = saveSectionImage(image, destination);
    std::puts(std::format("S08 comparison, rendering, readback and PNG | {:.3f} s",
                          std::chrono::duration<double>(Clock::now() - prepared).count())
                  .c_str());
    return saved;
}
} // namespace derivean::application::test
