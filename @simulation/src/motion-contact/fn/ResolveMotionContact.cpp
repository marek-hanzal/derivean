#include "motion-contact/fn/ResolveMotionContact.hpp"
#include "material-geometry/fn/VolumeGeometry.hpp"
#include "matter/fn/MaterialTotals.hpp"
#include "motion-contact/fn/ClosedContacts.hpp"
#include "moving-contact/fn/SweptContact.hpp"
#include <algorithm>
#include <limits>

namespace derivean::simulation::motion {
namespace {
// Kinetic change for the same consistent mass as solveInertia, evaluated before another impulse can cancel it.
bool elastic(std::span<const double> masses, std::span<const CornerVectors> before,
             std::span<const CornerVectors> after) {
    world::CompensatedSum change;
    double scale = 0;
    for (std::size_t point = 0; point < masses.size(); ++point) {
        world::Vector3Double sum{}, difference{};
        const double factor = masses[point] / 40;
        const auto account = [&](world::Vector3Double total, world::Vector3Double increment) {
            accumulate(change, factor * computeDotProduct(total, increment));
            scale += factor * computeVectorLength(total) * computeVectorLength(increment);
        };
        for (std::size_t corner = 0; corner < 4; ++corner) {
            const auto total = addVectors(after[point][corner], before[point][corner]);
            const auto increment = subtractVectors(after[point][corner], before[point][corner]);
            account(total, increment);
            sum = addVectors(sum, total);
            difference = addVectors(difference, increment);
        }
        account(sum, difference);
    }
    return std::isfinite(scale) && std::abs(combined(change)) <= 4096 * std::numeric_limits<double>::epsilon() * scale;
}

std::expected<void, MotionError> reflect(const MotionContact& contact, const ContactConstraint& constraint,
                                         const MotionMesh& mesh, std::span<const double> massesKilograms, double speed,
                                         std::vector<CornerVectors>& velocities) {
    auto response = contactResponse(contact, constraint, mesh, massesKilograms);
    if (!response) {
        return std::unexpected(response.error());
    }
    const double inverseMass = normalRate(contact, constraint, *response);
    if (!(inverseMass > 0) || !std::isfinite(inverseMass)) {
        return std::unexpected(MotionError{"singular contact inertia", contact.firstPoint});
    }
    // Fetecau et al. (2003), Eqs. 1a–b. Reflect only the incoming mass-normal velocity.
    const double impulse = -2 * speed / inverseMass;
    for (std::size_t point = 0; point < velocities.size(); ++point) {
        for (std::size_t corner = 0; corner < 4; ++corner) {
            auto& current = (*response)[point][corner];
            current = addVectors(velocities[point][corner], scaleVector(current, impulse));
        }
    }
    if (!elastic(massesKilograms, velocities, *response)) {
        return std::unexpected(MotionError{"unresolved elastic impact energy", contact.firstPoint});
    }
    velocities.swap(*response);
    return {};
}

bool validInput(const world::MatterView& atContact, const MotionContact& contact, const MotionMesh& mesh,
                std::span<const double> masses, std::span<const CornerVectors> velocities, std::span<MotionWork> work) {
    const auto count = mesh.nodes.size();
    if (!atContact || !atContact->fields || count != atContact->fields->extents.size() || masses.size() != count ||
        velocities.size() != count || work.size() != count || contact.firstPoint >= count ||
        contact.secondPoint >= count || contact.firstPoint == contact.secondPoint || mesh.nodeCount > count * 4) {
        return false;
    }
    std::vector<bool> used(mesh.nodeCount);
    for (std::size_t point = 0; point < count; ++point) {
        if (!(masses[point] > 0) || !std::isfinite(masses[point]) ||
            !std::ranges::all_of(velocities[point], world::finitePosition)) {
            return false;
        }
        for (auto node : mesh.nodes[point]) {
            if (node >= mesh.nodeCount) {
                return false;
            }
            used[node] = true;
        }
    }
    return std::ranges::find(used, false) == used.end();
}
} // namespace

std::expected<void, MotionError> resolveMotionContacts(const world::MatterView& atContact,
                                                       std::span<const MotionContact> contacts, const MotionMesh& mesh,
                                                       std::span<const double> massesKilograms,
                                                       std::span<CornerVectors> velocitiesMetersPerSecond,
                                                       std::span<MotionWork> work,
                                                       std::span<const world::MaterialVolume> trajectoryEnd,
                                                       std::stop_token cancellation) try {
    if (contacts.empty() ||
        !validInput(atContact, contacts.front(), mesh, massesKilograms, velocitiesMetersPerSecond, work) ||
        std::ranges::any_of(contacts, [&](const MotionContact& contact) {
            return contact.firstPoint >= mesh.nodes.size() || contact.secondPoint >= mesh.nodes.size() ||
                   contact.firstPoint == contact.secondPoint || contact.timeFraction != contacts.front().timeFraction;
        })) {
        return std::unexpected(MotionError{"invalid impact columns or connectivity"});
    }
    const auto patches = closedContacts(atContact, mesh, contacts, trajectoryEnd, cancellation);
    if (!patches) {
        return std::unexpected(patches.error());
    }
    std::vector<CornerVectors> velocities(velocitiesMetersPerSecond.begin(), velocitiesMetersPerSecond.end());
    const auto& volumes = atContact->fields->extents;
    for (unsigned iteration = 0; iteration < 64; ++iteration) {
        bool changed = false;
        for (const auto& patch : *patches) {
            const auto& contact = patch.contact;
            const auto first = contact.firstPoint, second = contact.secondPoint;
            if (cancellation.stop_requested()) {
                return std::unexpected(MotionError{"motion impact cancelled", first});
            }
            const auto incoming = std::ranges::find_if(patch.rows, [&](const auto& constraint) {
                return normalRate(contact, constraint, velocities) < 0;
            });
            if (incoming == patch.rows.end() ||
                (!patch.swept && !world::moving::closesImmediately(volumes[first], volumes[second], velocities[first],
                                                                   velocities[second]))) {
                continue;
            }
            const double speed = normalRate(contact, *incoming, velocities);
            if (auto result = reflect(contact, *incoming, mesh, massesKilograms, speed, velocities); !result) {
                return result;
            }
            changed = true;
        }
        if (changed) {
            continue;
        }
        std::vector<world::Vector3Double> impulses(work.size());
        for (std::size_t point = 0; point < work.size(); ++point) {
            auto change = work[point].pressureImpulseKilogramMetersPerSecond;
            for (std::size_t corner = 0; corner < 4; ++corner) {
                const auto difference =
                    subtractVectors(velocities[point][corner], velocitiesMetersPerSecond[point][corner]);
                change = addVectors(change, scaleVector(difference, massesKilograms[point] / 4));
            }
            if (!finitePosition(change)) {
                return std::unexpected(MotionError{"unrepresentable contact impulse", point});
            }
            impulses[point] = change;
        }
        for (std::size_t point = 0; point < work.size(); ++point) {
            velocitiesMetersPerSecond[point] = velocities[point];
            work[point].pressureImpulseKilogramMetersPerSecond = impulses[point];
        }
        return {};
    }
    return std::unexpected(MotionError{"contact normal iterations did not converge", contacts.front().firstPoint});
} catch (const std::bad_alloc&) {
    return std::unexpected(MotionError{"insufficient storage for contact impulse"});
} catch (const std::length_error&) {
    return std::unexpected(MotionError{"contact impulse storage capacity exceeded"});
}
} // namespace derivean::simulation::motion
