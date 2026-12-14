#include "GravityReport.hpp"
#include "SectionImage.hpp"
#include "calculation-acceptance/Expect.hpp"
#include "gravity-graph/GravityCycle.hpp"
#include "matter-query/fn/ReadMatter.hpp"
#include "matter/fn/MaterialTotals.hpp"
#include "section/fn/ThermalColor.hpp"
#include "thermodynamics/constant/ComponentKeys.hpp"
#include "world-vector/fn/Vector3DoubleOperations.hpp"
#include <cstdio>
#include <limits>

namespace derivean::application::test {
namespace {
using engine::test::compare;
using engine::test::compareMatter;
using engine::test::require;
using namespace gravity;

Panel inspectFrame(const engine::test::GravityFrame& frame, world::Vector3Double position) {
    const auto probe = checked(render::readGravityProbe(frame.field, position));
    const auto& fields = probe.field->fields;
    const auto location = checked(world::readPosition(frame.matter, position));
    require(location.fields == fields && !location.material, "expected the fixed probe in vacuum in this revision");
    engine::test::gravityControl::compareReading(probe.sample, frame.reading);

    const std::size_t count = fields->extents.size();
    require(count > 0 && count % 2 == 0, "expected two equally resolved bodies");
    std::array<world::CompensatedSum, 2> masses{};
    double temperature = 0;
    for (std::size_t point = 0; point < count; ++point) {
        const auto* state = simulation::thermal::stateAt(frame.readings, fields, point);
        require(state && state->components.size() == 1 &&
                    state->components.front().component == simulation::thermodynamics::ironComponent,
                "gravity panel requires committed iron temperatures for its own material fields");
        if (point == 0) {
            temperature = state->temperatureKelvin;
        }
        compare(std::round(state->temperatureKelvin), std::round(temperature), "displayed iron temperature K");
        world::accumulate(masses[point / (count / 2)], probe.field->massesKilograms.at(point));
    }
    const double mass = world::combined(masses[0]);
    compare(world::combined(masses[1]), mass, "equal sphere masses kg",
            8 * std::numeric_limits<double>::epsilon() * mass);
    const auto& acceleration = probe.sample.accelerationMetersPerSecondSquared;
    compare(probe.magnitudeMetersPerSecondSquared, world::computeVectorLength(acceleration), "full gravity norm m/s²",
            8 * std::numeric_limits<double>::epsilon() * probe.magnitudeMetersPerSecondSquared);
    std::puts(std::format("S05 revision {} | {} tetrahedra per body, {:.12g} kg each body, {:.12g} K | "
                          "gravity ({:.17g}, {:.17g}, {:.17g}) m/s², magnitude {:.17g} m/s²",
                          fields->revision, count / 2, mass, temperature, acceleration.coordinateX,
                          acceleration.coordinateY, acceleration.coordinateZ, probe.magnitudeMetersPerSecondSquared)
                  .c_str());
    return {probe, mass, temperature, count / 2};
}

void comparePanels(const std::array<Panel, 2>& panels) {
    const auto& [first, second] = panels;
    require(first.probe.field->fields->revision < second.probe.field->fields->revision &&
                first.probe.positionMeters == second.probe.positionMeters &&
                first.volumesPerBody == second.volumesPerBody,
            "expected one probe and fixed resolution across two committed revisions");
    compare(first.massPerBodyKilograms, second.massPerBodyKilograms, "mass after turning both bodies kg");
    compare(std::round(first.temperatureKelvin), std::round(second.temperatureKelvin), "displayed temperature K");
    const auto& before = first.probe.sample.accelerationMetersPerSecondSquared;
    const auto& after = second.probe.sample.accelerationMetersPerSecondSquared;
    require(before.coordinateY < before.coordinateX && before.coordinateX < 0 &&
                after.coordinateX < after.coordinateY && after.coordinateY < 0,
            "expected the larger negative component along Y then X");
    // Agreement at half of the last displayed decimal. The physical accuracy check is independent.
    constexpr double tolerance = 0.5e-6;
    compare(before.coordinateX, after.coordinateY, "swapped X to Y m/s²", tolerance);
    compare(before.coordinateY, after.coordinateX, "swapped Y to X m/s²", tolerance);
    compare(before.coordinateZ, 0, "first Z m/s²", tolerance);
    compare(after.coordinateZ, 0, "second Z m/s²", tolerance);
    compare(first.probe.magnitudeMetersPerSecondSquared, second.probe.magnitudeMetersPerSecondSquared,
            "gravity magnitude m/s²", tolerance);
}

void addViews(SectionImage& image, const engine::test::GravityFrame& frame, const render::GravityProbe& probe,
              double separationHalfMeters, double arrowScaleSecondsSquared, std::size_t index) {
    const double metersPerPixel = separationHalfMeters / pixelsPerHalfSeparation;
    const double width = viewportWidth * metersPerPixel;
    const double height = viewportHeight * metersPerPixel;
    const auto projection = checked(render::projectTemperatures(frame.readings));
    const render::OrthographicView camera{{}, {9, -12, 20}, {0, 0, 1}, height, 4 * separationHalfMeters};
    const SDL_Rect surface{surfaceLeft, rowTop(index), viewportWidth, viewportHeight};
    image.surfaces.push_back(checked(
        render::projectGravitySurface(projection, gravityLighting, camera, surface, probe, arrowScaleSecondsSquared)));
    const world::SectionPlane plane{{-width / 2, -height / 2, 0}, {width, 0, 0}, {0, height, 0}, false};
    const auto section = checked(world::readSection(frame.matter, plane));
    const SDL_Rect rectangle{sectionLeft, rowTop(index), viewportWidth, viewportHeight};
    image.triangles.append_range(checked(render::projectGravitySection(projection, gravityLighting, section, rectangle,
                                                                       probe, arrowScaleSecondsSquared)));
    if (index == 0) {
        checkGravityControls(frame.matter, projection, section, probe, separationHalfMeters, arrowScaleSecondsSquared);
    }

    // Uniform iron in the XY cut. Both bodies must move, with empty space between them.
    const auto color = checked(render::thermalColor(projection.blackbodyRadiances.front(), gravityLighting, {0, 0, 1}));
    const auto channel = [](float encoded) {
        return static_cast<int>(std::lround(255 * encoded));
    };
    const int centerColumn = sectionLeft + viewportWidth / 2;
    const int centerRow = rowTop(index) + viewportHeight / 2;
    image.witnesses.push_back({centerColumn, centerRow, 12, 16, 21});
    for (const int offset : {-pixelsPerHalfSeparation, pixelsPerHalfSeparation}) {
        const int horizontal = index == 0 ? offset : 0;
        const int vertical = index == 0 ? 0 : offset;
        image.witnesses.push_back(
            {centerColumn + horizontal, centerRow - vertical, channel(color.r), channel(color.g), channel(color.b)});
        image.witnesses.push_back({centerColumn + vertical, centerRow - horizontal, 12, 16, 21});
    }
}
} // namespace

bool saveGravityCycle(const char* destination) {
    const auto cycle = engine::test::runGravityCycle();
    const auto& [first, second] = cycle.frames;
    require(first.matter && first.matter->fields && second.matter && second.matter->fields,
            "missing committed gravity control");
    const std::array originals{*first.matter->fields, *second.matter->fields};
    const std::array panels{inspectFrame(first, cycle.probeMeters), inspectFrame(second, cycle.probeMeters)};
    comparePanels(panels);
    const double separation = cycle.separationHalfMeters;
    require(separation > 0 && cycle.probeMeters == world::Vector3Double{separation, separation, 0},
            "expected the fixed gravity probe at (a,a,0)");
    // Use one physical scale for both revisions, with the first arrow spanning 40 pixels in the XY cut.
    const double arrowScale = 0.4 * separation / panels.front().probe.magnitudeMetersPerSecondSquared;
    std::puts(std::format("S05 probe ({0}, {0}, 0) m | {1} m/pixel | arrow scale {2:.12g} s²", separation,
                          separation / pixelsPerHalfSeparation, arrowScale)
                  .c_str());
    SectionImage image;
    image.labels = gravityLabels(panels, separation);
    for (std::size_t index = 0; index < panels.size(); ++index) {
        addViews(image, cycle.frames[index], panels[index].probe, separation, arrowScale, index);
    }
    image.verifyPixels = [&](SDL_Surface* pixels) {
        checkGravityPixels(pixels, panels, separation, arrowScale);
    };
    const bool saved = saveSectionImage(image, destination);
    for (std::size_t index = 0; index < panels.size(); ++index) {
        const auto& frame = cycle.frames[index];
        compareMatter(*frame.matter->fields, originals[index]);
        const auto repeated = checked(render::readGravityProbe(frame.field, cycle.probeMeters));
        require(repeated.field->fields == frame.matter->fields, "camera or queries changed the source identity");
        engine::test::gravityControl::compareReading(repeated.sample, frame.reading);
    }
    return saved;
}
} // namespace derivean::application::test
