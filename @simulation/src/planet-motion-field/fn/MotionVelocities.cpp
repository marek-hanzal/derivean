#include "planet-motion/fn/MotionVelocities.hpp"
#include "material-geometry/fn/VolumeGeometry.hpp"
#include "matter-field/fn/MaterialField.hpp"
#include "matter-field/fn/UniformComponentDensities.hpp"
#include <stdexcept>

namespace derivean::simulation::motion {
namespace {
using world::MaterialFieldQuantity;

world::Vector3Double densityDifference(std::span<const world::MaterialFieldGradient> gradients,
                                       world::Vector3Double displacementMeters) {
    const auto difference = [&](MaterialFieldQuantity quantity) {
        return computeDotProduct(fieldGradient(gradients, quantity), displacementMeters);
    };
    return {difference(MaterialFieldQuantity::momentumX), difference(MaterialFieldQuantity::momentumY),
            difference(MaterialFieldQuantity::momentumZ)};
}
} // namespace

std::expected<std::vector<CornerVectors>, MotionError> motionVelocities(const world::MaterialFields& fields) try {
    std::vector<CornerVectors> result(fields.extents.size());
    for (std::uint32_t point = 0; point < result.size(); ++point) {
        const auto gradients = pointFieldGradients(fields, point);
        const auto properties = pointProperties(fields, point);
        auto& velocities = result[point];
        if (gradients.empty()) {
            velocities.fill(properties.velocityMetersPerSecond);
            continue;
        }
        const auto& corners = fields.extents[point].cornersMeters;
        if (!world::hasOnlyNonMassGradients(gradients)) {
            for (std::size_t corner = 0; corner < 4; ++corner) {
                const auto sample = sampleMaterialField(fields, point, corners[corner]);
                if (!sample || !sample->velocityMetersPerSecond) {
                    return std::unexpected(
                        MotionError{sample ? "undefined motion at a massless corner" : sample.error(), point});
                }
                velocities[corner] = *sample->velocityMetersPerSecond;
            }
            continue;
        }
        // Form differences before centering. The centroid itself may round to a vertex at a large offset.
        CornerVectors increments{};
        world::Vector3Double average{};
        for (std::size_t corner = 1; corner < 4; ++corner) {
            increments[corner] = scaleVector(densityDifference(gradients, subtractVectors(corners[corner], corners[0])),
                                             1 / properties.densityKilogramsPerCubicMeter);
            average = addVectors(average, scaleVector(increments[corner], 0.25));
        }
        for (std::size_t corner = 0; corner < 4; ++corner) {
            velocities[corner] =
                addVectors(properties.velocityMetersPerSecond, subtractVectors(increments[corner], average));
            if (!finitePosition(velocities[corner])) {
                return std::unexpected(MotionError{"unrepresentable corner velocity", point});
            }
        }
    }
    return result;
} catch (const std::bad_alloc&) {
    return std::unexpected(MotionError{"corner velocities exhausted storage"});
} catch (const std::length_error&) {
    return std::unexpected(MotionError{"corner velocity capacity exceeded"});
}
} // namespace derivean::simulation::motion
