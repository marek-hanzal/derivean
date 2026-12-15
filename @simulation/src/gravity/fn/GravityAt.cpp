#include "gravity/constant/BarnesHutParameters.hpp"
#include "gravity/fn/BarnesHutTree.hpp"
#include "gravity/fn/Gravity.hpp"
#include "gravity/fn/SphereKernel.hpp"
#include "material-geometry/fn/VolumeGeometry.hpp"
#include "matter/fn/MaterialTotals.hpp"
#include <cmath>
#include <stdexcept>

namespace derivean::simulation::gravity {
std::expected<GravitySample, std::string> gravityAt(const GravityView& field, world::Vector3Double positionMeters) try {
    if (!field) {
        return std::unexpected("missing gravity field");
    }
    if (!world::finitePosition(positionMeters)) {
        return std::unexpected("non-finite gravity probe position in meters");
    }

    const std::size_t count = field->massesKilograms.size();
    if (count == 0) {
        return GravitySample{0.0, {0.0, 0.0, 0.0}};
    }
    if (count > directSummationVolumeLimit) {
        return evaluateTreeSample(*field, positionMeters, 0.0, std::nullopt);
    }

    world::CompensatedSum potential, accelerationX, accelerationY, accelerationZ;
    for (std::size_t point = 0; point < count; ++point) {
        GravitySample sample{};
        if (!tryEvaluateSphereSample(field->centroidsMeters[point], field->massesKilograms[point],
                                     field->equivalentRadiiMeters[point], positionMeters, sample)) {
            const auto fallback = evaluateSphereSample(field->centroidsMeters[point], field->massesKilograms[point],
                                                       field->equivalentRadiiMeters[point], positionMeters);
            if (!fallback) {
                return std::unexpected("gravity source " + std::to_string(point) + ": " + fallback.error());
            }
            sample = *fallback;
        }
        world::accumulate(potential, sample.potentialJoulesPerKilogram);
        world::accumulate(accelerationX, sample.accelerationMetersPerSecondSquared.coordinateX);
        world::accumulate(accelerationY, sample.accelerationMetersPerSecondSquared.coordinateY);
        world::accumulate(accelerationZ, sample.accelerationMetersPerSecondSquared.coordinateZ);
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
