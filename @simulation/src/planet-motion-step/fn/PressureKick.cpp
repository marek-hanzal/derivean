#include "planet-motion-step/fn/PressureKick.hpp"
#include "material-geometry/fn/VolumeGeometry.hpp"
#include "matter/fn/MaterialTotals.hpp"
#include "motion-contact/fn/ConstrainMotionKick.hpp"
#include "world-vector/fn/Vector3DoubleOperations.hpp"

namespace derivean::simulation::motion {
std::expected<void, MotionError> pressureKick(const MotionStage& start, const MotionStage& middle,
                                              double durationSeconds, std::span<CornerVectors> finalVelocities,
                                              std::span<CornerVectors> averageVelocities, std::span<MotionWork> work,
                                              std::stop_token cancellation) {
    const auto& forces = middle.forces;
    const auto& gravity = middle.gravity;
    for (std::size_t point = 0; point < start.mesh.nodes.size(); ++point) {
        const auto& initial = start.mesh.velocities[point];
        auto& average = averageVelocities[point];
        auto& receipt = work[point];
        receipt = {};
        const double massTime = gravity.mechanics.field->massesKilograms[point] * durationSeconds;
        receipt.gravityLoadImpulseKilogramMetersPerSecond =
            scaleVector(gravity.mechanics.volumes[point].forceNewtons, durationSeconds);
        if (!finitePosition(receipt.gravityLoadImpulseKilogramMetersPerSecond)) {
            return std::unexpected(MotionError{"unrepresentable gravity load impulse in kg m/s", point});
        }
        receipt.pressureImpulseKilogramMetersPerSecond =
            scaleVector(forces.averages[point].pressureMetersPerSecondSquared, massTime);
        receipt.gravityImpulseKilogramMetersPerSecond =
            scaleVector(forces.averages[point].gravityMetersPerSecondSquared, massTime);
        for (std::size_t corner = 0; corner < 4; ++corner) {
            const auto change = scaleVector(forces.accelerationMetersPerSecondSquared[point][corner], durationSeconds);
            finalVelocities[point][corner] = addVectors(initial[corner], change);
            average[corner] = addVectors(initial[corner], scaleVector(change, 0.5));
        }
    }
    // A sliding patch may couple several owners. Its reaction must precede both work integrals.
    auto constrained =
        constrainMotionKick(start, middle, durationSeconds, finalVelocities, averageVelocities, work, cancellation);
    if (!constrained) {
        return constrained;
    }
    for (std::size_t point = 0; point < start.mesh.nodes.size(); ++point) {
        const auto& average = averageVelocities[point];
        world::CompensatedSum pressureWork;
        world::CompensatedSum gravityWork;
        for (std::size_t corner = 0; corner < 4; ++corner) {
            // Pressure does no work on uniform translation. Subtract one common velocity before summing.
            const auto relative = subtractVectors(average[corner], average.front());
            accumulate(pressureWork, -computeDotProduct(forces.pressureNewtons[point][corner], relative));
            accumulate(gravityWork, computeDotProduct(gravity.cornerForcesNewtons[point][corner], average[corner]));
        }
        work[point].pressureWorkJoules = combined(pressureWork) * durationSeconds;
        work[point].gravityWorkJoules = combined(gravityWork) * durationSeconds;
    }
    return {};
}
} // namespace derivean::simulation::motion
