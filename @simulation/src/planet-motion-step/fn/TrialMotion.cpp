#include "planet-motion-step/fn/TrialMotion.hpp"
#include "motion-contact/fn/ResolveMotionContact.hpp"
#include "planet-motion-event/fn/EndpointContact.hpp"
#include "planet-motion-event/fn/RefineContactTime.hpp"
#include "planet-motion-stage/fn/EvaluateStage.hpp"
#include "planet-motion-stage/fn/StepResolution.hpp"
#include "planet-motion-step/fn/DisplaceMatter.hpp"
#include "planet-motion-step/fn/PredictMiddle.hpp"
#include "planet-motion-step/fn/PressureKick.hpp"
#include "planet-motion/fn/CanShorten.hpp"
#include "planet-motion/fn/CheckMotionBalance.hpp"
#include "planet-motion/fn/FirstMotionContact.hpp"
#include "world-vector/fn/Vector3DoubleOperations.hpp"

namespace derivean::simulation::motion {
namespace {
using Volumes = std::vector<world::MaterialVolume>;

std::unexpected<MotionError> rejectTrial(MotionError error, double durationSeconds) {
    if (canShorten(error) &&
        !(error.retrySeconds && *error.retrySeconds > 0 && *error.retrySeconds < durationSeconds)) {
        error.retrySeconds = 0.5 * durationSeconds;
    }
    return std::unexpected(std::move(error));
}

void includeImpact(std::span<MotionWork> accumulated, std::span<const MotionWork> impulses) {
    for (std::size_t point = 0; point < impulses.size(); ++point) {
        auto& total = accumulated[point];
        const auto& addition = impulses[point];
        total.pressureWorkJoules += addition.pressureWorkJoules;
        total.pressureImpulseKilogramMetersPerSecond =
            addVectors(total.pressureImpulseKilogramMetersPerSecond, addition.pressureImpulseKilogramMetersPerSecond);
    }
}

std::expected<MotionStage, MotionError> impact(const MotionStage& current, std::uint64_t revision,
                                               std::span<const MotionContact> contacts,
                                               std::span<MotionWork> accumulated, MaterialProvider material,
                                               std::stop_token cancellation,
                                               std::span<const world::MaterialVolume> witness = {}) {
    auto velocities = current.mesh.velocities;
    std::vector<MotionWork> impulses(velocities.size());
    const auto resolved =
        resolveMotionContacts(current.matter, contacts, current.mesh, current.gravity.mechanics.field->massesKilograms,
                              velocities, impulses, witness, cancellation);
    if (!resolved) {
        return std::unexpected(resolved.error());
    }
    const auto candidate = movedInventory(current, revision, current.matter->fields->extents, velocities, impulses);
    if (!candidate) {
        return std::unexpected(candidate.error());
    }
    auto updated = evaluateStage(*candidate, material, cancellation);
    if (!updated) {
        return std::unexpected(updated.error());
    }
    const auto checked = checkMotionBalance(current.gravity.mechanics, updated->gravity.mechanics, 0, impulses);
    if (!checked) {
        return std::unexpected(checked.error());
    }
    includeImpact(accumulated, impulses);
    return updated;
}

std::expected<MotionStepTrial, MotionError> moveFromBoundary(const MotionStage& start, std::uint64_t revision,
                                                             double durationSeconds, MaterialProvider material,
                                                             std::stop_token cancellation, double maximumRelativeError,
                                                             const Volumes& predictor) {
    const auto predicted = predictMiddle(start, revision, durationSeconds, predictor, material, cancellation);
    if (!predicted) {
        auto error = predicted.error();
        error.elapsedSeconds = 0.5 * durationSeconds;
        return rejectTrial(std::move(error), durationSeconds);
    }
    const auto& middle = *predicted;
    const auto [middleLimit, middlePoint] = stableDuration(middle);
    if (durationSeconds > middleLimit) {
        return std::unexpected(MotionError{"midpoint motion exceeds acoustic or deformation limit", middlePoint, 0,
                                           0.5 * durationSeconds});
    }
    const auto count = start.mesh.nodes.size();
    std::vector<CornerVectors> finalVelocities(count);
    std::vector<CornerVectors> averageVelocities(count);
    std::vector<MotionWork> work(count);
    auto kick = pressureKick(start, middle, durationSeconds, finalVelocities, averageVelocities, work, cancellation);
    if (!kick) {
        return rejectTrial(std::move(kick.error()), durationSeconds);
    }
    auto volumes = displaceMatter(start, averageVelocities, durationSeconds);
    if (!volumes) {
        return rejectTrial(volumes.error(), durationSeconds);
    }
    auto contacts = firstMotionContacts(start.matter, *volumes, start.mesh.components, cancellation);
    if (!contacts) {
        return rejectTrial(contacts.error(), durationSeconds);
    }
    Volumes witness;
    if (!contacts->empty() && contacts->front().timeFraction < 1) {
        const auto first = contacts->front();
        if (first.timeFraction == 0 && opensInPredictor(first, predictor)) {
            return std::unexpected(
                MotionError{"motion turns after separation", first.firstPoint, 0, durationSeconds * 0.5});
        }
        bool reached = false;
        // A hit in the first half needs a shorter trial before resolving its last time bit.
        if (first.timeFraction > 0.5) {
            auto resolved =
                endpointContact(start, revision, durationSeconds, material, cancellation, *volumes, *contacts, witness);
            if (!resolved) {
                return rejectTrial(std::move(resolved.error()), durationSeconds);
            }
            reached = *resolved;
        }
        if (!reached) {
            return refineContactTime(start, revision, first, durationSeconds, material, cancellation);
        }
    }
    const auto candidate = movedInventory(start, revision, *volumes, finalVelocities, work);
    if (!candidate) {
        return rejectTrial(candidate.error(), durationSeconds);
    }
    auto end = evaluateStage(*candidate, material, cancellation);
    if (!end) {
        end.error().elapsedSeconds = durationSeconds;
        return rejectTrial(std::move(end.error()), durationSeconds);
    }
    const auto [endLimit, endPoint] = stableDuration(*end);
    if (durationSeconds > endLimit) {
        return std::unexpected(
            MotionError{"endpoint motion exceeds acoustic or deformation limit", endPoint, 0, 0.5 * durationSeconds});
    }
    auto estimate = motionError(start, middle, *end, durationSeconds, work, maximumRelativeError);
    if (!estimate) {
        return std::unexpected(std::move(estimate.error()));
    }
    const auto [error, point] = *estimate;
    if (error > maximumRelativeError) {
        return std::unexpected(
            MotionError{"motion impulse or swept volume exceeds error limit", point, 0, 0.5 * durationSeconds});
    }
    auto balance = checkMotionBalance(start.gravity.mechanics, end->gravity.mechanics, durationSeconds, work);
    if (!balance) {
        return rejectTrial(balance.error(), durationSeconds);
    }
    if (!contacts->empty()) {
        // The smooth drift, the instantaneous collision and their composition must each balance.
        auto updated = impact(*end, revision, *contacts, work, material, cancellation, witness);
        if (!updated) {
            updated.error().elapsedSeconds = durationSeconds;
            return rejectTrial(std::move(updated.error()), durationSeconds);
        }
        end = std::move(updated);
        balance = checkMotionBalance(start.gravity.mechanics, end->gravity.mechanics, durationSeconds, work);
        if (!balance) {
            return rejectTrial(balance.error(), durationSeconds);
        }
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
        auto predictor = predictorVolumes(active, half, cancellation);
        if (!predictor) {
            return rejectTrial(predictor.error(), durationSeconds);
        }
        auto contacts = firstMotionContacts(active.matter, *predictor, active.mesh.components, cancellation);
        if (!contacts) {
            return rejectTrial(contacts.error(), durationSeconds);
        }
        if (contacts->empty()) {
            auto result = moveFromBoundary(active, revision, durationSeconds, material, cancellation,
                                           maximumRelativeError, *predictor);
            if (!result || !afterImpact) {
                return result;
            }
            includeImpact(result->work, impulses);
            auto balance = checkMotionBalance(start.gravity.mechanics, result->end.gravity.mechanics, durationSeconds,
                                              result->work);
            if (!balance) {
                return rejectTrial(balance.error(), durationSeconds);
            }
            result->balance = *balance;
            return result;
        }
        std::span<const world::MaterialVolume> witness;
        if (contacts->front().timeFraction > 0) {
            // Each pair needs its own proof on the same trajectory, even at an identical impact time.
            for (const auto& contact : *contacts) {
                const bool sameComponent =
                    active.mesh.components[contact.firstPoint] == active.mesh.components[contact.secondPoint];
                const auto atBoundary =
                    withinMotionContactResolution(active.matter, contact, *predictor, sameComponent);
                if (!atBoundary) {
                    return std::unexpected(atBoundary.error());
                }
                if (!*atBoundary) {
                    return refineContactTime(active, revision, contact, half, material, cancellation);
                }
            }
            witness = *predictor;
        }
        auto updated = impact(active, revision, *contacts, impulses, material, cancellation, witness);
        if (!updated) {
            return std::unexpected(updated.error());
        }
        afterImpact = std::move(*updated);
    }
    return std::unexpected(MotionError{"simultaneous motion contacts did not resolve"});
}
} // namespace derivean::simulation::motion
