#include "planet-motion-step/fn/PressureKick.hpp"
#include "matter/fn/MaterialTotals.hpp"
#include "world-vector/fn/Vector3DoubleOperations.hpp"

namespace derivean::simulation::motion {
void pressureKick(const MotionStage& start, const MotionStage& middle, double durationSeconds,
                  std::span<CornerVectors> finalVelocities, std::span<CornerVectors> averageVelocities,
                  std::span<MotionWork> work) {
    for (std::size_t point = 0; point < start.mesh.nodes.size(); ++point) {
        const auto& initial = start.mesh.velocities[point];
        const auto& forces = middle.forces;
        const auto& gravity = middle.gravity;
        auto& average = averageVelocities[point];
        auto& receipt = work[point];
        const double massTime = gravity.mechanics.field->massesKilograms[point] * durationSeconds;
        receipt.pressureImpulseKilogramMetersPerSecond =
            scaleVector(forces.averages[point].pressureMetersPerSecondSquared, massTime);
        receipt.gravityImpulseKilogramMetersPerSecond =
            scaleVector(forces.averages[point].gravityMetersPerSecondSquared, massTime);
        world::CompensatedSum pressureWork;
        world::CompensatedSum gravityWork;
        for (std::size_t corner = 0; corner < 4; ++corner) {
            const auto change = scaleVector(forces.accelerationMetersPerSecondSquared[point][corner], durationSeconds);
            finalVelocities[point][corner] = addVectors(initial[corner], change);
            average[corner] = addVectors(initial[corner], scaleVector(change, 0.5));
            // Pressure does no work on uniform translation. Subtract one common velocity before summing.
            const auto relative = subtractVectors(average[corner], average.front());
            accumulate(pressureWork, -computeDotProduct(forces.pressureNewtons[point][corner], relative));
            accumulate(gravityWork, computeDotProduct(gravity.cornerForcesNewtons[point][corner], average[corner]));
        }
        receipt.pressureWorkJoules = combined(pressureWork) * durationSeconds;
        receipt.gravityWorkJoules = combined(gravityWork) * durationSeconds;
    }
}
} // namespace derivean::simulation::motion
