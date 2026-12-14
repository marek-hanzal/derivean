#include "matter-sphere/fn/ReadMatterSphere.hpp"
#include "material-geometry/fn/BoxBounds.hpp"
#include "material-geometry/fn/ScaledInteger.hpp"
#include "material-geometry/fn/VolumeGeometry.hpp"
#include "matter-sphere/fn/ClassifyTetrahedronInSphere.hpp"
#include <cmath>
#include <limits>
#include <new>
#include <optional>
#include <stdexcept>

namespace derivean::world {
namespace {

std::optional<double> outwardUpperBound(double centerMeters, double radiusMeters) {
    constexpr double infinity = std::numeric_limits<double>::infinity();
    const double upper = std::nextafter(centerMeters + radiusMeters, infinity);
    if (std::isfinite(upper)) {
        return upper;
    }

    // Distinguish an enclosing endpoint at the finite limit from a sphere extending past it.
    constexpr double maximum = std::numeric_limits<double>::max();
    if (rationalCoordinate(centerMeters) + rationalCoordinate(radiusMeters) <= rationalCoordinate(maximum)) {
        return maximum;
    }
    return std::nullopt;
}

std::optional<SpaceBox> sphereBounds(Vector3Double centerMeters, double radiusMeters) {
    SpaceBox bounds{};
    for (auto coordinate : coordinateAxes) {
        const auto negativeLower = outwardUpperBound(-(centerMeters.*coordinate), radiusMeters);
        const auto upper = outwardUpperBound(centerMeters.*coordinate, radiusMeters);
        if (!negativeLower || !upper) {
            return std::nullopt;
        }
        bounds.lowerMeters.*coordinate = -*negativeLower;
        bounds.upperMeters.*coordinate = *upper;
    }
    return bounds;
}

} // namespace

std::expected<MatterSphereReading, std::string> readMatterSphere(const MatterView& view, Vector3Double centerMeters,
                                                                 double radiusMeters) try {
    if (!view || !view->fields) {
        return std::unexpected("no committed matter for sphere query");
    }
    if (!finitePosition(centerMeters) || !std::isfinite(radiusMeters) || radiusMeters <= 0) {
        return std::unexpected("sphere requires a finite center and finite positive radius in meters");
    }
    const auto bounds = sphereBounds(centerMeters, radiusMeters);
    if (!bounds) {
        return std::unexpected("sphere bounds exceed the finite coordinate range in meters");
    }

    MatterSphereReading result;
    result.candidates = closedCandidates(*view, *bounds);
    const auto& volumes = view->fields->extents;
    std::erase_if(result.candidates, [&](std::uint32_t point) {
        return !boxesOverlap(volumeBounds(volumes[point]), *bounds, true);
    });
    for (auto point : result.candidates) {
        const auto intersection = classifyTetrahedronInSphere(volumes[point], centerMeters, radiusMeters);
        if (intersection != SphereIntersection::separate) {
            result.hits.push_back({point, intersection == SphereIntersection::positiveVolume});
        }
    }
    return result;
} catch (const std::bad_alloc&) {
    return std::unexpected("sphere query allocation failed");
} catch (const std::length_error&) {
    return std::unexpected("sphere query storage capacity exceeded");
}
} // namespace derivean::world
