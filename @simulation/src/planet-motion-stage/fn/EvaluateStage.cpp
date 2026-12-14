#include "planet-motion-stage/fn/EvaluateStage.hpp"
#include "material-geometry/fn/VolumeGeometry.hpp"
#include "motion-contact/fn/ConstrainMotionAcceleration.hpp"
#include "planet-motion-force/fn/MotionForces.hpp"
#include "planet-motion-mesh/fn/ConnectMotion.hpp"
#include "planet-motion/fn/EvaluateMotionGravity.hpp"

namespace derivean::simulation::motion {
std::expected<MotionStage, MotionError> evaluateStage(const world::MatterView& matter, MaterialProvider provider,
                                                      std::stop_token cancellation, const GravityBatch& gravityBatch) {
    if (cancellation.stop_requested()) {
        return std::unexpected(MotionError{"motion cancelled"});
    }
    if (!matter || !matter->fields || matter->fields->extents.empty() || !provider) {
        return std::unexpected(MotionError{"motion requires occupied material and a material provider"});
    }
    const auto& fields = *matter->fields;
    const auto count = fields.extents.size();
    auto mesh = connectMotion(fields);
    if (!mesh) {
        return std::unexpected(mesh.error());
    }
    auto material = provider(fields, cancellation);
    if (!material) {
        return std::unexpected(material.error());
    }
    if (material->states.size() != count || material->soundSpeedMetersPerSecond.size() != count) {
        return std::unexpected(MotionError{"motion material columns do not match the inventory"});
    }
    for (std::size_t point = 0; point < count; ++point) {
        const double pressure = material->states[point].pressurePascals;
        const double soundSpeed = material->soundSpeedMetersPerSecond[point];
        if (!std::isfinite(pressure) || pressure < 0 || !std::isfinite(soundSpeed) || soundSpeed < 0) {
            return std::unexpected(MotionError{"motion requires finite nonnegative pressure and sound speed", point});
        }
    }
    auto gravity = evaluateMotionGravity(matter->fields, cancellation, gravityBatch);
    if (!gravity) {
        return std::unexpected(gravity.error());
    }
    const auto& mechanics = gravity->mechanics;
    if (!mechanics.field || mechanics.field->fields != matter->fields ||
        mechanics.field->massesKilograms.size() != count || mechanics.volumes.size() != count ||
        gravity->cornerForcesNewtons.size() != count || !std::isfinite(mechanics.potentialEnergyJoules)) {
        return std::unexpected(MotionError{"motion gravity does not match the inventory"});
    }
    auto forces = motionForces(*mesh, *material, *gravity);
    if (!forces) {
        return std::unexpected(forces.error());
    }
    // A sliding patch at zero normal speed can already support compressive load.
    // Include its reaction at every stage, before estimating the trajectory and pressure work.
    if (auto reaction =
            constrainMotionAcceleration(matter, *mesh, mechanics.field->massesKilograms, *forces, cancellation);
        !reaction) {
        return std::unexpected(reaction.error());
    }
    return MotionStage{matter, std::move(*mesh), std::move(*material), std::move(*gravity), std::move(*forces)};
}
} // namespace derivean::simulation::motion
