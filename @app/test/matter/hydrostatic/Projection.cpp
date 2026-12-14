#include "Projection.hpp"
#include "../GravityReport.hpp"
#include "calculation-acceptance/Expect.hpp"
#include "material-geometry/fn/VolumeGeometry.hpp"
#include "matter-query/fn/ReadMatter.hpp"
#include "matter/fn/MaterialTotals.hpp"
#include "thermodynamic-graph/schema/ThermodynamicReading.hpp"
#include "world-vector/fn/Vector3DoubleOperations.hpp"
#include <cstdio>
#include <numbers>
#include <numeric>

namespace derivean::application::test::hydrostatic {
using engine::test::compare;
using engine::test::require;
using gravity::checked;
using world::Vector3Double;

namespace {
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
} // namespace

double commonMetersPerPixel(const engine::hydrostatic::Initialization& first,
                            const engine::hydrostatic::Initialization& second) {
    const double extent = std::max(framingRadiusMeters(first), framingRadiusMeters(second));
    // Round the camera scale up to whole kilometres per pixel, with half a pixel of framing margin.
    return 1000 * std::ceil(extent / ((framingRadiusPixels - 0.5) * 1000));
}

double volumeRadiusMeters(const engine::hydrostatic::Initialization& body) {
    const auto& fields = body.sample->matter->fields;
    world::CompensatedSum volume;
    for (const auto& extent : fields->extents) {
        world::accumulate(volume, world::materialVolumeCubicMeters(extent));
    }
    const double radius = std::cbrt(3 * world::combined(volume) / (4 * std::numbers::pi));
    // The per-shell relative volume budget also bounds relative error in its cube root.
    compare(radius, body.radial.radiusMeters, "S06 equal-volume radius m", 0x1p-40 * radius);
    return radius;
}

simulation::thermal::ThermodynamicView retainedStates(engine::hydrostatic::Initialization& body) {
    const auto& fields = body.sample->matter->fields;
    const auto& field = body.balance.mechanics.field;
    require(field && field->fields == fields && body.material.size() == fields->extents.size(),
            "S06 material and gravity must describe the published sample");
    // These are the inverse S04 results from the accepted 3D inventory. No second solve or profile lookup.
    const simulation::thermal::BeforeTransfer states{
        std::make_shared<const decltype(body.material)>(std::move(body.material))};
    return std::make_shared<const simulation::thermal::ThermodynamicReading>(fields, states);
}

double findBoundaryMeters(const world::MatterView& matter, std::pair<int, int> step, double outsideMeters) {
    return findExitMeters(matter, {}, {double(step.first), double(step.second), 0}, outsideMeters);
}

// Only for filled convex controls. Bracket from an occupied position to known vacuum.
double findExitMeters(const world::MatterView& matter, Vector3Double insideMeters, Vector3Double ray,
                      double outsideMeters) {
    const auto direction = world::normalizeVector(ray);
    const auto occupied = [&](double distance) {
        const auto position = world::addVectors(insideMeters, world::scaleVector(direction, distance));
        return checked(world::readPosition(matter, position)).material.has_value();
    };
    double inner = 0;
    require(occupied(inner) && !occupied(outsideMeters), "boundary not bracketed by occupied start and vacuum");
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

std::array<int, 3> colorAt(SDL_Surface* pixels, int column, int row) {
    Uint8 red{}, green{}, blue{}, alpha{};
    if (!SDL_ReadSurfacePixel(pixels, column, row, &red, &green, &blue, &alpha)) {
        throw std::runtime_error(std::format("cannot read pixel ({},{})", column, row));
    }
    return {red, green, blue};
}

void silhouette(SDL_Surface* pixels, int centerColumn, int centerRowPixels, std::pair<int, int> step,
                double expectedMeters, double metersPerPixel, const char* view) {
    const auto [across, above] = step;
    const double spacing = std::hypot(across, above);
    const double expected = expectedMeters / metersPerPixel;
    const auto covered = [&](int offset) {
        return colorAt(pixels, centerColumn + offset * across, centerRowPixels - offset * above) !=
               std::array{12, 16, 21};
    };
    // Read through the last occupied center and require vacuum before any annotation beyond the object.
    const int limit = static_cast<int>((framingRadiusPixels + 4) / spacing);
    int last = limit;
    while (last > 0 && !covered(last)) {
        --last;
    }
    const auto label = std::format("{} ({},{})", view, across, above);
    require(last > 0 && last < limit, label + " expected both matter and vacuum");
    const double measured = (last + 0.5) * spacing;
    // The physical boundary must lie between consecutive sampling centers.
    compare(measured, expected, label + " boundary pixels", 0.5 * spacing);
    std::puts(std::format("{} | S01 {:.9f} m, GPU [{:.3f}, {:.3f}] m, offset {:+.4f} px", label, expectedMeters,
                          last * spacing * metersPerPixel, (last + 1) * spacing * metersPerPixel, measured - expected)
                  .c_str());
}

// Find where projected tetrahedron edges cross a screen axis. For a convex triangle the
// last intersection is on one of its edges. No projected vertices or camera basis from the renderer.
double projectedLimit(const world::MaterialFields& fields, Vector3Double along, Vector3Double across) {
    double maximum = 0;
    for (const auto& extent : fields.extents) {
        for (const auto& first : extent.cornersMeters) {
            const double lower = world::computeDotProduct(first, across);
            if (lower > 0) {
                continue;
            }
            for (const auto& second : extent.cornersMeters) {
                const double upper = world::computeDotProduct(second, across);
                if (upper < 0 || upper == lower) {
                    continue;
                }
                const double distance = std::lerp(world::computeDotProduct(first, along),
                                                  world::computeDotProduct(second, along), -lower / (upper - lower));
                maximum = std::max(maximum, distance);
            }
        }
    }
    return maximum;
}
} // namespace derivean::application::test::hydrostatic
