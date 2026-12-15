#include "planet-motion-step/fn/PredictMiddle.hpp"
#include "material-geometry/fn/VolumeGeometry.hpp"
#include "motion-contact/fn/ConstrainMotionAcceleration.hpp"
#include "motion-contact/fn/ConstrainMotionDrift.hpp"
#include "motion-contact/fn/ConstrainMotionPredictor.hpp"
#include "planet-motion-step/fn/DisplaceMatter.hpp"
#include <algorithm>

namespace derivean::simulation::motion {
namespace {
std::expected<MotionStage, MotionError> middleStage(const MotionStage& start, std::uint64_t revision,
                                                    std::span<const world::MaterialVolume> volumes,
                                                    MaterialProvider material, std::stop_token cancellation) {
    const auto& original = start.matter->fields->extents;
    if (std::ranges::equal(original, volumes, {}, &world::MaterialVolume::cornersMeters,
                           &world::MaterialVolume::cornersMeters)) {
        // The finite contact reaction belongs only to this trial, even for an unchanged midpoint.
        return start;
    }
    std::vector<MotionWork> prediction(volumes.size());
    for (std::size_t point = 0; point < volumes.size(); ++point) {
        const double change = materialVolumeCubicMeters(volumes[point]) - materialVolumeCubicMeters(original[point]);
        prediction[point].pressureWorkJoules = -start.material.states[point].pressurePascals * change;
    }
    const auto candidate = movedInventory(start, revision, volumes, start.mesh.velocities, prediction);
    if (!candidate) {
        return std::unexpected(candidate.error());
    }
    auto stage = evaluateStage(*candidate, material, cancellation);
    if (!stage) {
        return std::unexpected(stage.error());
    }
    // With slip, the patch at the midpoint can be smaller than the patch at the start of the chord.
    // The drift must preserve unilateral support at the initial material coordinates as well.
    if (auto reaction = constrainMotionAcceleration(
            start.matter, start.mesh, stage->gravity.mechanics.field->massesKilograms, stage->forces, cancellation);
        !reaction) {
        return std::unexpected(reaction.error());
    }
    return stage;
}
} // namespace

std::expected<std::vector<world::MaterialVolume>, MotionError> predictorVolumes(const MotionStage& start,
                                                                                double halfDurationSeconds,
                                                                                std::stop_token cancellation) {
    // Constrain the predictor geometry only. Momentum and work use the initial material velocities.
    auto rates = start.mesh.velocities;
    if (auto reaction = constrainMotionPredictor(start, rates, cancellation, halfDurationSeconds); !reaction) {
        return std::unexpected(std::move(reaction.error()));
    }
    return displaceMatter(start, rates, halfDurationSeconds);
}

std::expected<MotionStage, MotionError> predictMiddle(const MotionStage& start, std::uint64_t revision,
                                                      double durationSeconds,
                                                      std::span<const world::MaterialVolume> volumes,
                                                      MaterialProvider material, std::stop_token cancellation) {
    auto stage = middleStage(start, revision, volumes, material, cancellation);
    if (!stage) {
        stage.error().elapsedSeconds = durationSeconds * 0.5;
        return std::unexpected(std::move(stage.error()));
    }
    // A rotating support can close later on the chord even with zero initial normal acceleration.
    if (auto reaction = constrainMotionDrift(start, durationSeconds, stage->forces, cancellation); !reaction) {
        reaction.error().elapsedSeconds = durationSeconds * 0.5;
        return std::unexpected(std::move(reaction.error()));
    }
    return stage;
}
} // namespace derivean::simulation::motion
