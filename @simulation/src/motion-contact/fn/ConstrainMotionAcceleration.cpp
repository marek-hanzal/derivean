#include "motion-contact/fn/ConstrainMotionAcceleration.hpp"
#include "material-geometry/fn/BoxBounds.hpp"
#include "material-geometry/fn/VolumeGeometry.hpp"
#include "motion-contact/fn/ClosedContacts.hpp"
#include "motion-contact/fn/ConstrainMotionDrift.hpp"
#include "motion-contact/fn/DriftOpening.hpp"
#include "moving-contact/fn/SweptContact.hpp"
#include <algorithm>
#include <limits>

namespace derivean::simulation::motion {
namespace {
using Rates = std::vector<CornerVectors>;

double correctedRate(const MotionContact& contact, const ContactConstraint& row, const Rates& acceleration,
                     const Rates& response, double change) {
    constexpr MotionContact localPair{0, 0, 1, {}, {}};
    const std::array owners{contact.firstPoint, contact.secondPoint};
    ContactConstraint candidate;
    for (std::size_t side = 0; side < owners.size(); ++side) {
        const auto owner = owners[side];
        for (std::size_t corner = 0; corner < 4; ++corner) {
            candidate[side][corner] =
                addVectors(acceleration[owner][corner], scaleVector(response[owner][corner], change));
        }
    }
    return normalRate(localPair, row, candidate);
}

// Project one storage spacing per incident acceleration component onto this normal row.
double accelerationSpacing(const CornerVectors& values, const CornerVectors& loads) {
    double spacing = 0;
    for (std::size_t corner = 0; corner < 4; ++corner) {
        for (auto axis : world::coordinateAxes) {
            const double magnitude = std::abs(values[corner].*axis);
            const double next = std::nextafter(magnitude, std::numeric_limits<double>::infinity());
            const double interval = std::isfinite(next) ? next - magnitude : magnitude - std::nextafter(magnitude, 0.);
            spacing += std::abs(loads[corner].*axis) * interval;
        }
    }
    return spacing;
}

std::expected<bool, MotionError> correctReaction(const ContactPatch& patch, const ContactConstraint& row,
                                                 const MotionMesh& mesh, std::span<const double> masses,
                                                 Rates& acceleration, double& reaction, double rate, bool finiteDrift) {
    const auto& contact = patch.contact;
    if (!std::isfinite(rate)) {
        return std::unexpected(
            MotionError{"invalid rotating contact chord", contact.firstPoint, 0, {}, false, finiteDrift});
    }
    if ((finiteDrift || reaction == 0) && rate >= 0) {
        return false;
    }
    const auto response = contactResponse(contact, row, mesh, masses);
    if (!response) {
        return std::unexpected(response.error());
    }
    const auto inverseMass = normalRate(contact, row, *response);
    if (!(inverseMass > 0) || !std::isfinite(inverseMass)) {
        return std::unexpected(MotionError{"singular resting contact inertia", contact.firstPoint});
    }
    // Baraff (1994), Eqs. 1–4. Solve one normal row with the other reactions fixed.
    // The total reaction must stay compressive. Test opening roundoff against the
    // mass solve residual, but never accept an inward rate via that tolerance.
    const double residual = 512 * std::numeric_limits<double>::epsilon() * inverseMass * reaction;
    if (rate >= 0 && rate <= residual) {
        return false;
    }
    double change = std::max(-reaction, -rate / inverseMass);
    if (rate < 0) {
        const double higher = std::nextafter(reaction, std::numeric_limits<double>::infinity());
        change = std::max(change, higher - reaction);
        // A representable force increment can still round away at every corner.
        if (!finiteDrift && correctedRate(contact, row, acceleration, *response, change) <= rate) {
            const double spacing = accelerationSpacing(acceleration[contact.firstPoint], row[0]) +
                                   accelerationSpacing(acceleration[contact.secondPoint], row[1]);
            change = std::max(change, spacing / inverseMass);
            if (!(correctedRate(contact, row, acceleration, *response, change) > rate)) {
                return std::unexpected(
                    MotionError{"unresolved resting contact acceleration", contact.firstPoint, 0, {}, false, true});
            }
        }
    } else {
        // Never unload through zero normal acceleration. Keep the last nonclosing
        // state if even a half correction cannot reduce the stored opening.
        double reduced = correctedRate(contact, row, acceleration, *response, change);
        if (reduced < 0) {
            change *= 0.5;
            reduced = correctedRate(contact, row, acceleration, *response, change);
        }
        if (reduced < 0 || reduced > rate || (reduced == rate && change != -reaction)) {
            return false;
        }
    }
    if (finiteDrift) {
        const auto magnitude = [&](std::size_t owner, const CornerVectors& loads) {
            double maximum = 0;
            for (std::size_t corner = 0; corner < 4; ++corner) {
                maximum = std::max(maximum, std::abs(computeDotProduct(acceleration[owner][corner], loads[corner])));
            }
            return maximum;
        };
        const double scale = std::max(magnitude(contact.firstPoint, row[0]), magnitude(contact.secondPoint, row[1]));
        change =
            std::max(change, (std::nextafter(scale, std::numeric_limits<double>::infinity()) - scale) / inverseMass);
    }
    if (!std::isfinite(reaction + change)) {
        return std::unexpected(MotionError{"unrepresentable contact reaction", contact.firstPoint});
    }
    reaction += change;
    for (std::size_t owner = 0; owner < acceleration.size(); ++owner) {
        for (std::size_t corner = 0; corner < 4; ++corner) {
            auto& current = acceleration[owner][corner];
            current = addVectors(current, scaleVector((*response)[owner][corner], change));
        }
    }
    return true;
}

std::expected<void, MotionError> solveReactions(const world::MatterView& atContact, const MotionMesh& mesh,
                                                std::span<const double> masses, std::span<const ContactPatch> patches,
                                                Rates& acceleration, std::stop_token cancellation,
                                                const MotionStage* start, double seconds) {
    const auto& volumes = atContact->fields->extents;
    std::vector<std::vector<double>> reactions;
    for (const auto& patch : patches) {
        reactions.emplace_back(patch.rows.size());
    }
    for (unsigned iteration = 0; iteration < 128; ++iteration) {
        bool changed = false;
        for (std::size_t index = 0; index < patches.size(); ++index) {
            const auto& patch = patches[index];
            const auto first = patch.contact.firstPoint, second = patch.contact.secondPoint;
            if (cancellation.stop_requested()) {
                return std::unexpected(MotionError{"resting contact cancelled", first});
            }
            if (!start && patch.rows.size() < 4 &&
                std::ranges::all_of(reactions[index],
                                    [](double load) {
                                        return load == 0;
                                    }) &&
                !world::moving::closesImmediately(volumes[first], volumes[second], acceleration[first],
                                                  acceleration[second])) {
                continue;
            }
            // The centroid is a convex combination of the extreme sites.
            for (std::size_t site = 1; site < patch.rows.size(); ++site) {
                const auto& row = patch.rows[site];
                const auto rateAtStart = normalRate(patch.contact, row, mesh.velocities);
                if (rateAtStart != 0 &&
                    (patch.rows.size() < 4 ||
                     std::abs(rateAtStart) > normalRateResolution(patch.contact, row, volumes, mesh.velocities))) {
                    continue;
                }
                const auto rate = start ? driftOpening(*start, patch.contact, row, acceleration, seconds)
                                        : normalRate(patch.contact, row, acceleration);
                const auto update = correctReaction(patch, row, mesh, masses, acceleration, reactions[index][site],
                                                    rate, start != nullptr);
                if (!update) {
                    return std::unexpected(update.error());
                }
                changed |= *update;
            }
        }
        if (!changed) {
            return {};
        }
    }
    return std::unexpected(MotionError{
        "resting contact reaction did not converge", patches.front().contact.firstPoint, 0, {}, false, true});
}

std::expected<void, MotionError> applyReaction(const world::MatterView& atContact, const MotionMesh& mesh,
                                               std::span<const double> massesKilograms, MotionForces& forces,
                                               std::stop_token cancellation, const MotionStage* start,
                                               double seconds) try {
    const auto count = mesh.nodes.size();
    if (cancellation.stop_requested() || !validContactMesh(atContact, mesh, massesKilograms, mesh.velocities) ||
        count != forces.accelerationMetersPerSecondSquared.size() || count != forces.averages.size()) {
        return std::unexpected(MotionError{"invalid or cancelled resting contact"});
    }
    auto patches = closedContacts(atContact, mesh, {}, {}, cancellation);
    if (!patches) {
        return std::unexpected(patches.error());
    }
    if (patches->empty()) {
        return {};
    }
    auto acceleration = forces.accelerationMetersPerSecondSquared;
    const auto solved =
        solveReactions(atContact, mesh, massesKilograms, *patches, acceleration, cancellation, start, seconds);
    if (!solved) {
        return solved;
    }
    auto averages = forces.averages;
    for (std::size_t owner = 0; owner < count; ++owner) {
        auto& mean = averages[owner].pressureMetersPerSecondSquared;
        for (std::size_t corner = 0; corner < 4; ++corner) {
            const auto difference =
                subtractVectors(acceleration[owner][corner], forces.accelerationMetersPerSecondSquared[owner][corner]);
            mean = addVectors(mean, scaleVector(difference, 0.25));
        }
        if (!finitePosition(mean)) {
            return std::unexpected(MotionError{"unrepresentable contact acceleration", owner});
        }
    }
    // Retain reactions from earlier projections of this predictor. Closed patches with
    // unchanged acceleration impose no new restriction on the smooth pressure estimate.
    auto points = forces.reactionPoints;
    for (const auto& patch : *patches) {
        for (auto point : {patch.contact.firstPoint, patch.contact.secondPoint}) {
            if (acceleration[point] != forces.accelerationMetersPerSecondSquared[point]) {
                points.push_back(point);
            }
        }
    }
    std::ranges::sort(points);
    points.erase(std::ranges::unique(points).begin(), points.end());
    forces.reactionPoints.swap(points);
    forces.accelerationMetersPerSecondSquared.swap(acceleration);
    forces.averages.swap(averages);
    return {};
} catch (const std::bad_alloc&) {
    return std::unexpected(MotionError{"insufficient storage for resting contact"});
} catch (const std::length_error&) {
    return std::unexpected(MotionError{"resting contact storage capacity exceeded"});
}
} // namespace

std::expected<void, MotionError> constrainMotionAcceleration(const world::MatterView& atContact, const MotionMesh& mesh,
                                                             std::span<const double> massesKilograms,
                                                             MotionForces& forces, std::stop_token cancellation) {
    return applyReaction(atContact, mesh, massesKilograms, forces, cancellation, nullptr, 0);
}

std::expected<void, MotionError> constrainMotionDrift(const MotionStage& start, double durationSeconds,
                                                      MotionForces& forces, std::stop_token cancellation) {
    const auto& field = start.gravity.mechanics.field;
    if (!field || !(durationSeconds > 0) || !std::isfinite(durationSeconds)) {
        return std::unexpected(MotionError{"invalid resting contact interval"});
    }
    return applyReaction(start.matter, start.mesh, field->massesKilograms, forces, cancellation, &start,
                         durationSeconds);
}
} // namespace derivean::simulation::motion
