#include "surface-height/fn/SurfaceHeight.hpp"
#include "material-geometry/fn/VolumeGeometry.hpp"
#include "matter-field/schema/MaterialFieldGradient.hpp"
#include "matter-query/fn/ReadMatter.hpp"
#include "matter/fn/MaterialTotals.hpp"
#include <algorithm>
#include <numbers>

namespace derivean::world {
std::expected<SurfaceReference, std::string> measureSurfaceReference(const MatterView& view) {
    if (!view || !view->fields || view->fields->extents.empty()) {
        return std::unexpected("surface reference requires occupied matter");
    }
    const auto& fields = *view->fields;
    if (std::ranges::contains(fields.fieldGradients, MaterialFieldQuantity::componentMass,
                              &MaterialFieldGradient::quantity)) {
        return std::unexpected("surface reference requires uniform mass density within every tetrahedron");
    }
    CompensatedSum mass, volume, momentX, momentY, momentZ;
    for (std::uint32_t point = 0; point < fields.extents.size(); ++point) {
        const auto properties = pointProperties(fields, point);
        const auto centroid = volumeCentroid(fields.extents[point]);
        accumulate(mass, properties.massKilograms);
        accumulate(volume, properties.volumeCubicMeters);
        accumulate(momentX, centroid.coordinateX * properties.massKilograms);
        accumulate(momentY, centroid.coordinateY * properties.massKilograms);
        accumulate(momentZ, centroid.coordinateZ * properties.massKilograms);
    }
    const double kilograms = combined(mass);
    const Vector3Double center{combined(momentX) / kilograms, combined(momentY) / kilograms,
                               combined(momentZ) / kilograms};
    // Same occupied-volume measure as S06, independent of the shell mapping and index margin.
    const double radiusMeters = std::cbrt(combined(volume) * (0.75 / std::numbers::pi));
    if (!finitePosition(center) || !std::isfinite(kilograms) || !std::isfinite(radiusMeters) || radiusMeters <= 0) {
        return std::unexpected("unrepresentable surface reference");
    }
    return SurfaceReference{center, radiusMeters, view->fields};
}

double signedHeightMeters(const SurfaceReference& reference, Vector3Double positionMeters) {
    const auto displacement = subtractVectors(positionMeters, reference.centerOfMassMeters);
    return std::hypot(displacement.coordinateX, displacement.coordinateY, displacement.coordinateZ) -
           reference.radiusMeters;
}

std::expected<std::optional<double>, std::string> readRadialDepth(const MatterView& view,
                                                                  const SurfaceReference& reference,
                                                                  Vector3Double positionMeters,
                                                                  Vector3Double centerDirection) {
    if (!view || !view->fields || view->fields != reference.fields || !finitePosition(reference.centerOfMassMeters)) {
        return std::unexpected("radial depth requires the reference of this inventory");
    }
    const auto reading = readPosition(view, positionMeters);
    if (!reading) {
        return std::unexpected(reading.error());
    }
    if (!reading->material) {
        return std::nullopt;
    }
    const auto outward = subtractVectors(positionMeters, reference.centerOfMassMeters);
    const auto ray = readSurfaceRay(view, positionMeters, outward == Vector3Double{} ? centerDirection : outward);
    if (!ray) {
        return std::unexpected(ray.error());
    }
    // An entry at the origin, as on the underside of an overhang, has zero depth even if matter extends outward.
    // A later first entry or no crossing leaves vacuum immediately outward from an S01-owned tangency.
    // A first exit gives the depth directly, including zero when the exit is at the origin.
    if (ray->crossings.empty() || ray->crossings.front().entering) {
        return 0.0;
    }
    return ray->crossings.front().distanceMeters;
}
} // namespace derivean::world
