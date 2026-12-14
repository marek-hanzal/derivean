#include "../GravityReport.hpp"
#include "Panel.hpp"
#include "calculation-acceptance/Expect.hpp"
#include "material-geometry/fn/VolumeGeometry.hpp"
#include "matter-query/fn/ReadMatter.hpp"
#include "matter/fn/MaterialTotals.hpp"
#include "section/fn/ThermalColor.hpp"
#include "thermodynamic-graph/schema/ThermodynamicReading.hpp"
#include "thermodynamics/constant/ComponentKeys.hpp"
#include <cstdio>
#include <limits>
#include <numbers>
#include <numeric>

namespace derivean::application::test::hydrostatic {
namespace {
using engine::test::compare;
using engine::test::require;
using gravity::checked;

// Only for this filled, convex control. Bracket from an occupied center to known vacuum.
double findBoundaryMeters(const world::MatterView& matter, std::pair<int, int> step, double outsideMeters) {
    const auto direction = world::normalizeVector({double(step.first), double(step.second), 0});
    const auto occupied = [&](double distance) {
        return checked(world::readPosition(matter, world::scaleVector(direction, distance))).material.has_value();
    };
    double inner = 0;
    require(occupied(inner) && !occupied(outsideMeters), "S06 boundary not bracketed by center and vacuum");
    for (;;) {
        const double middle = std::midpoint(inner, outsideMeters);
        if (middle == inner || middle == outsideMeters) {
            return inner;
        }
        if (occupied(middle)) {
            inner = middle;
        } else {
            outsideMeters = middle;
        }
    }
}

// Match the S06 spatial control at the center, including residuals too small for the table.
constexpr double centerToleranceMetersPerSecondSquared = 1e-12;

bool matchesAxialGravity(double distanceMeters, const render::GravityProbe& probe) {
    return distanceMeters == 0 ? probe.magnitudeMetersPerSecondSquared <= centerToleranceMetersPerSecondSquared
                               : probe.sample.accelerationMetersPerSecondSquared.coordinateX < 0;
}

Observation observe(const engine::hydrostatic::Initialization& body,
                    const simulation::thermal::ThermodynamicView& readings, double distanceMeters,
                    std::optional<std::size_t> layer) {
    const auto& matter = body.sample->matter;
    const auto& field = body.balance.mechanics.field;
    const world::Vector3Double position{distanceMeters, 0, 0};
    const auto reading = checked(world::readPosition(matter, position));
    const auto probe = checked(render::readGravityProbe(field, position));
    const auto& acceleration = probe.sample.accelerationMetersPerSecondSquared;
    const auto location = std::format("S06 X {:.12g} m", distanceMeters);
    require(field->fields == reading.fields && reading.material.has_value() == layer.has_value(),
            location + " inconsistent sample or occupancy");
    require(matchesAxialGravity(distanceMeters, probe),
            std::format("{} | gravity X {:.12g}, magnitude {:.12g} m/s², expected center magnitude ≤ {} m/s² or inward "
                        "gravity away from center",
                        location, acceleration.coordinateX, probe.magnitudeMetersPerSecondSquared,
                        centerToleranceMetersPerSecondSquared));
    // A one-axis arrow is meaningful only if both transverse components round to zero in the table.
    compare(std::hypot(acceleration.coordinateY, acceleration.coordinateZ), 0, location + " transverse m/s²", 0.5e-4);
    std::puts(std::format("{} | gravity ({:.12g}, {:.12g}, {:.12g}) m/s², length {:.12g} m/s²", location,
                          acceleration.coordinateX, acceleration.coordinateY, acceleration.coordinateZ,
                          probe.magnitudeMetersPerSecondSquared)
                  .c_str());
    if (!reading.material) {
        return {probe, std::nullopt};
    }
    const auto& point = *reading.material;
    require(body.layerByPoint.at(point.point) == *layer, location + " expected one probe in each occupied shell");
    const auto* state = simulation::thermal::stateAt(readings, reading.fields, point.point);
    require(state && state->components.size() == 1 &&
                state->components.front().component == simulation::thermodynamics::ironComponent,
            location + " expected recovered iron");
    const auto& phase = state->components.front();
    compare(state->densityKilogramsPerCubicMeter, point.densityKilogramsPerCubicMeter, location + " kg/m³");
    compare(state->volumeCubicMeters, point.volumeCubicMeters, location + " m³");
    compare(state->internalEnergyJoules, reading.fields->internalEnergyJoules.at(point.point), location + " J");
    compare(phase.solidMassKilograms + phase.liquidMassKilograms, point.massKilograms, location + " phase mass kg",
            8 * std::numeric_limits<double>::epsilon() * point.massKilograms);
    require(state->pressurePascals > 0, location + " expected positive finite-volume pressure");
    const double liquid = phase.liquidMassKilograms / point.massKilograms;
    std::puts(std::format("  volume {} | {:.12g} kg/m³, {:.12g} Pa, {:.12g} K, {:.12g} liquid mass fraction",
                          point.point, point.densityKilogramsPerCubicMeter, state->pressurePascals,
                          state->temperatureKelvin, liquid)
                  .c_str());
    return {probe, Observation::Iron{point.densityKilogramsPerCubicMeter, state->pressurePascals,
                                     state->temperatureKelvin, liquid}};
}
} // namespace

double framingRadiusMeters(const engine::hydrostatic::Initialization& body) {
    require(body.sample && body.sample->matter && body.sample->matter->fields, "S06 missing published sample");
    double maximum = 0;
    for (const auto& extent : body.sample->matter->fields->extents) {
        for (const auto& corner : extent.cornersMeters) {
            maximum = std::max(maximum, world::computeVectorLength(corner));
        }
    }
    require(maximum > 0 && std::isfinite(maximum), "S06 invalid occupied extent");
    return maximum;
}

Panel inspectBody(engine::hydrostatic::Initialization&& body, double metersPerPixel) {
    const auto& matter = body.sample->matter;
    const auto& fields = matter->fields;
    const auto& field = body.balance.mechanics.field;
    require(field && field->fields == fields && body.material.size() == fields->extents.size(),
            "S06 material and gravity must describe the published sample");
    // These are the inverse S04 results from the accepted 3D inventory. No second solve or profile lookup.
    const simulation::thermal::BeforeTransfer states{
        std::make_shared<const decltype(body.material)>(std::move(body.material))};
    const auto readings = std::make_shared<const simulation::thermal::ThermodynamicReading>(fields, states);
    auto projection = checked(render::projectTemperatures(readings));
    world::CompensatedSum volume;
    for (const auto& extent : fields->extents) {
        world::accumulate(volume, world::materialVolumeCubicMeters(extent));
    }
    const double radius = std::cbrt(3 * world::combined(volume) / (4 * std::numbers::pi));
    // The per-shell relative volume budget also bounds relative error in its cube root.
    compare(radius, body.radial.radiusMeters, "S06 equal-volume radius m", 0x1p-40 * radius);
    const double mass = world::componentMassKilograms(fields->components);
    compare(body.radial.diagnostics.surfacePressurePascals, 0, "free boundary pressure Pa");
    std::puts(std::format("S06 {} tetrahedra, {:.12g} kg, {} iterations | radial {:.12g} m, volume {:.12g} m",
                          fields->extents.size(), mass, body.radial.diagnostics.iterations, body.radial.radiusMeters,
                          radius)
                  .c_str());

    // Neither sign of a one-metre sampling error may pass as the central reading, even if it displays as zero.
    for (double offsetMeters : {-1., 1.}) {
        const auto displaced = checked(render::readGravityProbe(field, {offsetMeters, 0, 0}));
        require(!matchesAxialGravity(0, displaced),
                std::format("S06 accepted gravity at X {} m as the center reading", offsetMeters));
    }
    const double outside = outsidePixels * metersPerPixel;
    std::array<double, directions.size()> surface{};
    for (std::size_t index = 0; index < directions.size(); ++index) {
        surface[index] = findBoundaryMeters(matter, directions[index], outside);
    }
    const auto iron = [&](double fraction, std::size_t layer) {
        return observe(body, readings, fraction * surface.front(), layer);
    };
    return {
        std::move(projection),
        matter,
        mass,
        body.radial.radiusMeters,
        radius,
        surface,
        {iron(0, 0), iron(0.375, 1), iron(0.625, 2), iron(0.875, 3), observe(body, readings, outside, std::nullopt)}};
}
} // namespace derivean::application::test::hydrostatic
