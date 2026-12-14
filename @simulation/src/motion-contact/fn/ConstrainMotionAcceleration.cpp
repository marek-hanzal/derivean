#include "motion-contact/fn/ConstrainMotionAcceleration.hpp"
#include "material-geometry/fn/VolumeGeometry.hpp"
#include "motion-contact/fn/ClosedContacts.hpp"
#include "moving-contact/fn/SweptContact.hpp"
#include <algorithm>
#include <limits>

namespace derivean::simulation::motion {
namespace {
using Rates = std::vector<CornerVectors>;

std::expected<bool, MotionError> correctReaction(const ContactPatch& patch, const ContactConstraint& row,
                                                 const MotionMesh& mesh, std::span<const double> masses,
                                                 Rates& acceleration, double& reaction) {
    const auto& contact = patch.contact;
    const auto rate = normalRate(contact, row, acceleration);
    if (reaction == 0 && rate >= 0) {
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
    if (rate >= 0 && rate <= 512 * std::numeric_limits<double>::epsilon() * inverseMass * reaction) {
        return false;
    }
    double change = std::max(-reaction, -rate / inverseMass);
    if (rate < 0 && reaction > 0) {
        const double higher = std::nextafter(reaction, std::numeric_limits<double>::infinity());
        change = std::max(change, higher - reaction);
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
                                                Rates& acceleration, std::stop_token cancellation) {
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
            if (patch.rows.size() < 4 &&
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
                if (normalRate(patch.contact, row, mesh.velocities) != 0) {
                    continue;
                }
                const auto update = correctReaction(patch, row, mesh, masses, acceleration, reactions[index][site]);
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
    return std::unexpected(
        MotionError{"resting contact reaction did not converge", patches.front().contact.firstPoint});
}
} // namespace

std::expected<void, MotionError> constrainMotionAcceleration(const world::MatterView& atContact, const MotionMesh& mesh,
                                                             std::span<const double> massesKilograms,
                                                             MotionForces& forces, std::stop_token cancellation) try {
    const auto count = mesh.nodes.size();
    if (!atContact || !atContact->fields || count != atContact->fields->extents.size() ||
        count != mesh.velocities.size() || count != forces.accelerationMetersPerSecondSquared.size() ||
        count != forces.averages.size() || count != massesKilograms.size() || cancellation.stop_requested()) {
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
    const auto solved = solveReactions(atContact, mesh, massesKilograms, *patches, acceleration, cancellation);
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
    forces.accelerationMetersPerSecondSquared.swap(acceleration);
    forces.averages.swap(averages);
    return {};
} catch (const std::bad_alloc&) {
    return std::unexpected(MotionError{"insufficient storage for resting contact"});
} catch (const std::length_error&) {
    return std::unexpected(MotionError{"resting contact storage capacity exceeded"});
}
} // namespace derivean::simulation::motion
