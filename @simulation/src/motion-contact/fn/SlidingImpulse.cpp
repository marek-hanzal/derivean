#include "motion-contact/fn/SlidingImpulse.hpp"
#include "material-geometry/fn/VolumeGeometry.hpp"
#include "matter-section/fn/ExactPlaneGeometry.hpp"
#include "motion-contact/fn/ClosedContacts.hpp"
#include "motion-contact/fn/ContactLoad.hpp"
#include "motion-contact/fn/OpeningFace.hpp"
#include "moving-contact/fn/SweptContact.hpp"
#include <algorithm>
#include <limits>

namespace derivean::simulation::motion {
namespace {
using world::Vector3Double;
using Rows = std::vector<ContactConstraint>;
constexpr MotionContact localPair{0, 0, 1, {}, {}};

std::expected<Rows, MotionError> overlap(const SlidingSurface& surface, std::span<const world::MaterialVolume> extents,
                                         const ContactConstraint& drift, double seconds, Vector3Double& actual) {
    std::array pair{extents[surface.owners[0]], extents[surface.owners[1]]};
    for (std::size_t side = 0; side < 2; ++side) {
        for (std::size_t corner = 0; corner < 4; ++corner) {
            auto& current = pair[side].cornersMeters[corner];
            current = addVectors(current, scaleVector(drift[side][corner], seconds));
            if (!world::finitePosition(current)) {
                return std::unexpected(MotionError{"nonfinite sliding trajectory", surface.owners[side]});
            }
        }
    }
    auto support = world::moving::touchingFeature(pair[0], pair[1]);
    Rows result;
    if (!support || computeDotProduct(support->unitNormalFromFirst, surface.normal) <= 0 ||
        surface.opening.has_value() !=
            (world::twiceContactAreaVector(support->polygonMeters) == world::ExactPosition{})) {
        return result;
    }
    if (surface.opening) {
        auto& sites = support->polygonMeters;
        const auto bounds = std::minmax_element(sites.begin(), sites.end());
        if (bounds.first == sites.end() || surface.secondOpening.has_value() != (*bounds.first == *bounds.second)) {
            return result;
        }
        if (surface.secondOpening) {
            sites.resize(1);
        } else {
            sites = {*bounds.first, *bounds.second};
        }
    }
    actual = support->unitNormalFromFirst;
    for (const auto& site : support->polygonMeters) {
        auto loads = contactLoads(pair, pair, localPair, site, *support);
        if (!loads) {
            return std::unexpected(loads.error());
        }
        if (!*loads || (**loads)[0][surface.oppositeCorners[0]] != Vector3Double{} ||
            (**loads)[1][surface.oppositeCorners[1]] != Vector3Double{}) {
            return Rows{};
        }
        if (loadsOpeningCorner(surface, **loads)) {
            return Rows{};
        }
        result.push_back(**loads);
    }
    return result;
}

ContactConstraint response(const SlidingSurface& surface, std::span<const double> masses,
                           const ContactConstraint& loads) {
    ContactConstraint result;
    for (std::size_t side = 0; side < 2; ++side) {
        const auto net = scaleVector(surface.normal, side == 0 ? -0.2 : 0.2);
        // Each participating element has four private nodes. Invert m(I+11ᵀ)/20 directly.
        for (std::size_t corner = 0; corner < 4; ++corner) {
            result[side][corner] =
                scaleVector(subtractVectors(loads[side][corner], net), 20 / masses[surface.owners[side]]);
        }
    }
    return result;
}

double storageSpeed(const ContactConstraint& velocities, Vector3Double normal) {
    double speed = 0;
    for (const auto& side : velocities) {
        for (const auto& velocity : side) {
            speed = std::max(speed, std::abs(computeDotProduct(velocity, normal)));
        }
    }
    return 4 * std::numeric_limits<double>::epsilon() * speed;
}
} // namespace

std::expected<std::optional<Vector3Double>, MotionError> slidingImpulse(
    const SlidingSurface& surface, std::span<const world::MaterialVolume> extents, std::span<const double> masses,
    double durationSeconds, const ContactConstraint& drift, ContactConstraint& velocities,
    const ContactConstraint* midpointRates) {
    auto halfway = surface;
    Vector3Double endNormal;
    auto center =
        overlap(surface, extents, midpointRates ? *midpointRates : drift, 0.5 * durationSeconds, halfway.normal);
    auto end = overlap(surface, extents, drift, durationSeconds, endNormal);
    if (!center || !end) {
        return std::unexpected(!center ? center.error() : end.error());
    }
    if (center->empty() || end->empty()) {
        return std::nullopt;
    }
    // Enforce the affine terminal trace on the true overlap. The impulse acts at the
    // halfway overlap, so both sides share its line of action in the angular balance.
    auto first = end->end();
    double minimumSpeed = 0;
    for (auto site = end->begin(); site != end->end(); ++site) {
        const auto speed = normalRate(localPair, *site, velocities);
        if (!std::isfinite(speed)) {
            return std::unexpected(MotionError{"nonfinite sliding contact speed", surface.owners.front()});
        }
        if (speed < minimumSpeed) {
            minimumSpeed = speed;
            first = site;
        }
    }
    if (first == end->end()) {
        return Vector3Double{};
    }
    // On a thin overlap the responses can be nearly parallel. Start with the
    // fastest closing site to avoid slowly transferring load off an opening one.
    std::rotate(end->begin(), first, end->end());
    // The unilateral multiplier belongs to the terminal constraint. Two such
    // constraints can have their largest response at the same halfway site.
    std::vector<double> impulses(end->size());
    Rows responses;
    for (const auto& row : *center) {
        responses.push_back(response(halfway, masses, row));
    }
    const auto outward = storageSpeed(velocities, endNormal);
    for (unsigned iteration = 0; iteration < 128; ++iteration) {
        bool changed = false;
        for (std::size_t index = 0; index < end->size(); ++index) {
            const auto& check = (*end)[index];
            const double speed = normalRate(localPair, check, velocities);
            const auto effectiveness = [&](const auto& value) {
                return normalRate(localPair, check, value);
            };
            const auto best = std::ranges::max_element(responses, {}, effectiveness);
            const double inverseMass = effectiveness(*best);
            if (!(inverseMass > 0) || !std::isfinite(inverseMass) || !std::isfinite(speed)) {
                return std::unexpected(MotionError{.reason = "invalid sliding contact response",
                                                   .point = surface.owners.front(),
                                                   .shorterStepMayHelp = true});
            }
            // Silcowitz et al. (2010), Eqs. 16–17. An opening row at the zero lower bound
            // already projects to zero. A positive impulse must still be allowed to decrease.
            if (speed >= outward && (speed <= 2 * outward || impulses[index] == 0)) {
                continue;
            }
            const double change = std::max(-impulses[index], (1.5 * outward - speed) / inverseMass);
            if (change == 0 || !std::isfinite(impulses[index] + change)) {
                return std::unexpected(MotionError{.reason = "unrepresentable sliding contact impulse",
                                                   .point = surface.owners.front(),
                                                   .shorterStepMayHelp = true});
            }
            impulses[index] += change;
            for (std::size_t side = 0; side < 2; ++side) {
                for (std::size_t corner = 0; corner < 4; ++corner) {
                    auto& velocity = velocities[side][corner];
                    velocity = addVectors(velocity, scaleVector((*best)[side][corner], change));
                }
            }
            changed = true;
        }
        if (!changed) {
            double total = 0;
            for (auto impulse : impulses) {
                total += impulse;
            }
            return scaleVector(halfway.normal, total);
        }
    }
    return std::unexpected(MotionError{.reason = "sliding contact impulse did not converge",
                                       .point = surface.owners.front(),
                                       .shorterStepMayHelp = true});
}
} // namespace derivean::simulation::motion
