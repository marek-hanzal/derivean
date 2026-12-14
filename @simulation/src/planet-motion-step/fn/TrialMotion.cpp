#include "planet-motion-step/fn/TrialMotion.hpp"
#include "material-geometry/fn/VolumeGeometry.hpp"
#include "motion-contact/fn/ResolveMotionContact.hpp"
#include "planet-motion-stage/fn/EvaluateStage.hpp"
#include "planet-motion-stage/fn/StepResolution.hpp"
#include "planet-motion-step/fn/DisplaceMatter.hpp"
#include "planet-motion-step/fn/PressureKick.hpp"
#include "planet-motion/fn/CheckMotionBalance.hpp"
#include "planet-motion/fn/FirstMotionContact.hpp"
#include <algorithm>

namespace derivean::simulation::motion {
namespace {
using Volumes = std::vector<world::MaterialVolume>;

std::unexpected<MotionError> shorten(MotionError error, double durationSeconds) {
    if (!error.retrySeconds || !(*error.retrySeconds > 0 && *error.retrySeconds < durationSeconds)) {
        error.retrySeconds = 0.5 * durationSeconds;
    }
    return std::unexpected(std::move(error));
}

std::unexpected<MotionError> splitAtContact(const MotionContact& contact, double durationSeconds) {
    return shorten(MotionError{"motion reaches a new material contact", contact.firstPoint, 0,
                               contact.timeFraction * durationSeconds},
                   durationSeconds);
}

std::expected<std::optional<MotionStage>, MotionError> predictMiddle(const MotionStage& start, std::uint64_t revision,
                                                                     const Volumes& volumes, MaterialProvider material,
                                                                     std::stop_token cancellation) {
    const auto& original = start.matter->fields->extents;
    if (std::ranges::equal(original, volumes, {}, &world::MaterialVolume::cornersMeters,
                           &world::MaterialVolume::cornersMeters)) {
        return std::nullopt;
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
    return evaluateStage(*candidate, material, cancellation);
}

std::expected<MotionStage, MotionError> finishDrift(const MotionStage& start, std::uint64_t revision,
                                                    double durationSeconds, const Volumes& volumes,
                                                    std::vector<CornerVectors>& velocities, std::span<MotionWork> work,
                                                    MaterialProvider material, std::stop_token cancellation) {
    const auto contact = firstMotionContact(start.matter, volumes, start.mesh.components, cancellation);
    if (!contact) {
        return std::unexpected(contact.error());
    }
    if (*contact && (*contact)->timeFraction < 1) {
        return splitAtContact(**contact, durationSeconds);
    }
    auto candidate = movedInventory(start, revision, volumes, velocities, work);
    if (!candidate) {
        return std::unexpected(candidate.error());
    }
    if (*contact) {
        auto resolved = resolveMotionContact(*candidate, **contact, start.mesh,
                                             start.gravity.mechanics.field->massesKilograms, velocities, work);
        if (!resolved) {
            return std::unexpected(resolved.error());
        }
        candidate = movedInventory(start, revision, volumes, velocities, work);
        if (!candidate) {
            return std::unexpected(candidate.error());
        }
    }
    return evaluateStage(*candidate, material, cancellation);
}

std::expected<MotionStepTrial, MotionError> moveFromBoundary(const MotionStage& start, std::uint64_t revision,
                                                             double durationSeconds, MaterialProvider material,
                                                             std::stop_token cancellation, double maximumRelativeError,
                                                             const Volumes& predictor) {
    const auto predicted = predictMiddle(start, revision, predictor, material, cancellation);
    if (!predicted) {
        auto error = predicted.error();
        error.elapsedSeconds = 0.5 * durationSeconds;
        return shorten(std::move(error), durationSeconds);
    }
    const auto& middle = *predicted ? **predicted : start;
    const auto [middleLimit, middlePoint] = stableDuration(middle);
    if (durationSeconds > middleLimit) {
        return shorten(MotionError{"midpoint motion exceeds acoustic or deformation limit", middlePoint},
                       durationSeconds);
    }
    const auto count = start.mesh.nodes.size();
    std::vector<CornerVectors> finalVelocities(count);
    std::vector<CornerVectors> averageVelocities(count);
    std::vector<MotionWork> work(count);
    pressureKick(start, middle, durationSeconds, finalVelocities, averageVelocities, work);
    const auto volumes = displaceMatter(start, averageVelocities, durationSeconds);
    if (!volumes) {
        return shorten(volumes.error(), durationSeconds);
    }
    auto end = finishDrift(start, revision, durationSeconds, *volumes, finalVelocities, work, material, cancellation);
    if (!end) {
        end.error().elapsedSeconds = durationSeconds;
        return shorten(std::move(end.error()), durationSeconds);
    }
    const auto [endLimit, endPoint] = stableDuration(*end);
    if (durationSeconds > endLimit) {
        return shorten(MotionError{"endpoint motion exceeds acoustic or deformation limit", endPoint}, durationSeconds);
    }
    const auto [error, point] = motionError(start, middle, *end, durationSeconds);
    if (error > maximumRelativeError) {
        return shorten(MotionError{"motion impulse or swept volume exceeds error limit", point}, durationSeconds);
    }
    auto balance = checkMotionBalance(start.gravity.mechanics, end->gravity.mechanics, durationSeconds, work);
    if (!balance) {
        return shorten(balance.error(), durationSeconds);
    }
    return MotionStepTrial{std::move(*end), *balance, std::move(work), error};
}
} // namespace

std::expected<MotionStepTrial, MotionError> trialMotion(const MotionStage& start, std::uint64_t revision,
                                                        double durationSeconds, MaterialProvider material,
                                                        std::stop_token cancellation, double maximumRelativeError) {
    std::optional<MotionStage> afterImpact;
    std::vector<MotionWork> impulses(start.mesh.nodes.size());
    for (std::size_t events = 0; events <= 4 * start.mesh.nodes.size(); ++events) {
        const auto& active = afterImpact ? *afterImpact : start;
        const double half = durationSeconds * 0.5;
        auto predictor = displaceMatter(active, active.mesh.velocities, half);
        if (!predictor) {
            return shorten(predictor.error(), durationSeconds);
        }
        auto contact = firstMotionContact(active.matter, *predictor, active.mesh.components, cancellation);
        if (!contact) {
            return std::unexpected(contact.error());
        }
        if (!*contact) {
            auto result = moveFromBoundary(active, revision, durationSeconds, material, cancellation,
                                           maximumRelativeError, *predictor);
            if (!result || !afterImpact) {
                return result;
            }
            for (std::size_t point = 0; point < impulses.size(); ++point) {
                auto& impulse = result->work[point].pressureImpulseKilogramMetersPerSecond;
                impulse = addVectors(impulse, impulses[point].pressureImpulseKilogramMetersPerSecond);
            }
            auto balance = checkMotionBalance(start.gravity.mechanics, result->end.gravity.mechanics, durationSeconds,
                                              result->work);
            if (!balance) {
                return shorten(balance.error(), durationSeconds);
            }
            result->balance = *balance;
            return result;
        }
        std::span<const world::MaterialVolume> witness;
        if ((*contact)->timeFraction > 0) {
            // A new trial can re-enter a certified contact inside one rounding interval of the surface.
            // Keep the full predicted path so the impulse is evaluated at the swept feature.
            const std::expected<bool, MotionError> atBoundary =
                withinMotionContactResolution(active.matter, **contact, *predictor);
            if (!atBoundary) {
                return std::unexpected(atBoundary.error());
            }
            if (!*atBoundary) {
                return splitAtContact(**contact, half);
            }
            witness = *predictor;
        }
        auto velocities = active.mesh.velocities;
        auto resolved =
            resolveMotionContact(active.matter, **contact, active.mesh, active.gravity.mechanics.field->massesKilograms,
                                 velocities, impulses, witness);
        if (!resolved) {
            return std::unexpected(resolved.error());
        }
        const auto candidate = movedInventory(start, revision, start.matter->fields->extents, velocities, impulses);
        if (!candidate) {
            return std::unexpected(candidate.error());
        }
        auto updated = evaluateStage(*candidate, material, cancellation);
        if (!updated) {
            return std::unexpected(updated.error());
        }
        const auto checked = checkMotionBalance(start.gravity.mechanics, updated->gravity.mechanics, 0, impulses);
        if (!checked) {
            return std::unexpected(checked.error());
        }
        afterImpact = std::move(*updated);
    }
    return std::unexpected(MotionError{"simultaneous motion contacts did not resolve"});
}
} // namespace derivean::simulation::motion
