#include "motion-contact/fn/ResolveMotionContact.hpp"
#include "material-geometry/fn/VolumeGeometry.hpp"
#include "matter/fn/MaterialTotals.hpp"
#include "motion-contact/fn/ContactConstraints.hpp"
#include "planet-motion-force/fn/SolveInertia.hpp"
#include <algorithm>
#include <limits>

namespace derivean::simulation::motion {
namespace {
double projectedSpeed(const MotionContact& contact, const ContactConstraint& constraint,
                      std::span<const CornerVectors> velocities) {
    const auto& first = velocities[contact.firstPoint];
    const auto& second = velocities[contact.secondPoint];
    world::CompensatedSum result;
    for (std::size_t corner = 0; corner < 4; ++corner) {
        accumulate(result, computeDotProduct(constraint[0][corner], subtractVectors(first[corner], first[0])));
        accumulate(result, computeDotProduct(constraint[1][corner], subtractVectors(second[corner], first[0])));
    }
    return combined(result);
}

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
    std::vector<CornerVectors> loads(mesh.nodes.size());
    loads[contact.firstPoint] = constraint[0];
    loads[contact.secondPoint] = constraint[1];
    auto response = solveInertia(mesh, massesKilograms, loads);
    if (!response) {
        return std::unexpected(response.error());
    }
    const double inverseMass = projectedSpeed(contact, constraint, *response);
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

std::expected<void, MotionError> resolveMotionContact(const world::MatterView& atContact, const MotionContact& contact,
                                                      const MotionMesh& mesh, std::span<const double> massesKilograms,
                                                      std::span<CornerVectors> velocitiesMetersPerSecond,
                                                      std::span<MotionWork> work,
                                                      std::span<const world::MaterialVolume> trajectoryEnd) try {
    if (!validInput(atContact, contact, mesh, massesKilograms, velocitiesMetersPerSecond, work)) {
        return std::unexpected(MotionError{"invalid impact columns or connectivity", contact.firstPoint});
    }
    const auto constraints = contactConstraints(atContact, contact, trajectoryEnd);
    if (!constraints) {
        return std::unexpected(constraints.error());
    }
    if (constraints->empty()) {
        return std::unexpected(MotionError{"contact requires a shorter drift", contact.firstPoint});
    }
    std::vector<CornerVectors> velocities(velocitiesMetersPerSecond.begin(), velocitiesMetersPerSecond.end());
    for (unsigned iteration = 0; iteration < 64; ++iteration) {
        const auto incoming = std::ranges::find_if(*constraints, [&](const auto& constraint) {
            return projectedSpeed(contact, constraint, velocities) < 0;
        });
        if (incoming != constraints->end()) {
            const double speed = projectedSpeed(contact, *incoming, velocities);
            if (auto result = reflect(contact, *incoming, mesh, massesKilograms, speed, velocities); !result) {
                return result;
            }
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
    return std::unexpected(MotionError{"contact normal iterations did not converge", contact.firstPoint});
} catch (const std::bad_alloc&) {
    return std::unexpected(MotionError{"insufficient storage for contact impulse"});
} catch (const std::length_error&) {
    return std::unexpected(MotionError{"contact impulse storage capacity exceeded"});
}
} // namespace derivean::simulation::motion
