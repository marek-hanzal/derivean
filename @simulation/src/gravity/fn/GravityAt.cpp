#include "gravity/fn/Gravity.hpp"
#include "gravity/fn/TetrahedronGravity.hpp"
#include "material-geometry/fn/VolumeGeometry.hpp"
#include "matter/fn/MaterialTotals.hpp"

namespace derivean::simulation::gravity {
std::expected<GravitySample, std::string> gravityAt(const GravityView& field, world::Vector3Double positionMeters) try {
    if (!field) {
        return std::unexpected("missing gravity field");
    }
    if (!world::finitePosition(positionMeters)) {
        return std::unexpected("non-finite gravity probe position in meters");
    }

    // Isolated Green's function, linear in density (docs/gravity.md). Keep a separate residual for each axis.
    world::CompensatedSum potential, accelerationX, accelerationY, accelerationZ;
    const auto& extents = field->fields->extents;
    for (std::size_t point = 0; point < extents.size(); ++point) {
        const auto sample = tetrahedronGravity(extents[point], field->massesKilograms[point], positionMeters);
        if (!sample) {
            return std::unexpected("gravity source " + std::to_string(point) + ": " + sample.error());
        }
        if (!(sample->potentialJoulesPerKilogram < 0) || !std::isfinite(sample->potentialJoulesPerKilogram) ||
            !world::finitePosition(sample->accelerationMetersPerSecondSquared)) {
            return std::unexpected("unrepresentable gravity contribution from source " + std::to_string(point));
        }
        world::accumulate(potential, sample->potentialJoulesPerKilogram);
        const auto acceleration = sample->accelerationMetersPerSecondSquared;
        world::accumulate(accelerationX, acceleration.coordinateX);
        world::accumulate(accelerationY, acceleration.coordinateY);
        world::accumulate(accelerationZ, acceleration.coordinateZ);
    }
    const GravitySample result{
        world::combined(potential),
        {world::combined(accelerationX), world::combined(accelerationY), world::combined(accelerationZ)}};
    if (!std::isfinite(result.potentialJoulesPerKilogram) ||
        !world::finitePosition(result.accelerationMetersPerSecondSquared)) {
        return std::unexpected("gravity sum exceeds the representable range");
    }
    return result;
} catch (const std::bad_alloc&) {
    return std::unexpected("gravity query allocation failed");
}
} // namespace derivean::simulation::gravity
