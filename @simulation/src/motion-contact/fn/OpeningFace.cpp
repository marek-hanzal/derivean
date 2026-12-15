#include "motion-contact/fn/OpeningFace.hpp"
#include "material-geometry/fn/VolumeGeometry.hpp"
#include "matter-section/fn/ExactPlaneGeometry.hpp"
#include "motion-contact/fn/ClosedContacts.hpp"
#include <algorithm>

namespace derivean::simulation::motion {
std::optional<OpeningFace> openingFace(const ContactPatch& patch, const SlidingSurface& surface,
                                       std::span<const CornerVectors> velocities, double uncertainty) {
    // When the zero set of the affine normal rate is an edge of one face, its
    // other vertex has the entire opening rate divided by its barycentric weight.
    for (std::size_t side = 0; side < 2; ++side) {
        for (std::size_t corner = 0; corner < 4; ++corner) {
            if (corner == surface.oppositeCorners[side]) {
                continue;
            }
            unsigned active = 0;
            double magnitude = 0;
            bool matched = true;
            for (std::size_t site = 1; site < patch.rows.size(); ++site) {
                const auto& row = patch.rows[site];
                const auto speed = normalRate(patch.contact, row, velocities);
                const auto weight = std::abs(computeDotProduct(surface.normal, row[side][corner]));
                if (weight == 0 && std::abs(speed) <= uncertainty) {
                    ++active;
                } else if (weight > 0 && speed > uncertainty &&
                           (magnitude == 0 || std::abs(speed - weight * magnitude) <= uncertainty)) {
                    magnitude = speed / weight;
                } else {
                    matched = false;
                    break;
                }
            }
            if (matched && active >= 2 && magnitude > 0 && std::isfinite(magnitude)) {
                return OpeningFace{side, corner, side == 0 ? -magnitude : magnitude};
            }
        }
    }
    return std::nullopt;
}

// The affine normal rate at a single loaded vertex is a nonnegative
// combination of the two shape functions vanishing on its incident edges.
// Each adjacent vertex determines one coefficient independently.
std::optional<std::array<OpeningFace, 2>> openingPoint(const ContactPatch& patch, const SlidingSurface& surface,
                                                       std::span<const CornerVectors> velocities, double uncertainty) {
    if (patch.rows.size() < 4) {
        return std::nullopt;
    }
    const auto sites = std::span{patch.rows}.subspan(1);
    const auto speed = [&](const auto& row) {
        return normalRate(patch.contact, row, velocities);
    };
    const ContactConstraint* active = nullptr;
    for (const auto& row : sites) {
        const double rate = speed(row);
        if (!std::isfinite(rate) || rate < 0) {
            return std::nullopt;
        }
        if (rate <= uncertainty) {
            if (active) {
                return std::nullopt;
            }
            active = &row;
        }
    }
    if (!active) {
        return std::nullopt;
    }
    const auto weight = [&](const auto& row, const OpeningFace& candidate) {
        return std::abs(computeDotProduct(surface.normal, row[candidate.side][candidate.corner]));
    };
    const auto magnitude = [&](const auto& candidate, const auto& other) {
        for (const auto& row : sites) {
            if (weight(row, other) == 0 && weight(row, candidate) > 0) {
                return speed(row) / weight(row, candidate);
            }
        }
        return 0.;
    };
    std::array<OpeningFace, 6> candidates{};
    std::size_t count = 0;
    for (std::size_t side = 0; side < 2; ++side) {
        for (std::size_t corner = 0; corner < 4; ++corner) {
            if (corner != surface.oppositeCorners[side] && (*active)[side][corner] == world::Vector3Double{}) {
                candidates[count++] = {side, corner, 0};
            }
        }
    }
    for (std::size_t first = 0; first < count; ++first) {
        for (std::size_t second = first + 1; second < count; ++second) {
            auto left = candidates[first], right = candidates[second];
            const auto firstMagnitude = magnitude(left, right), secondMagnitude = magnitude(right, left);
            if (!(firstMagnitude > 0 && secondMagnitude > 0) || !std::isfinite(firstMagnitude) ||
                !std::isfinite(secondMagnitude)) {
                continue;
            }
            if (std::ranges::all_of(sites, [&](const auto& row) {
                    const double predicted = firstMagnitude * weight(row, left) + secondMagnitude * weight(row, right);
                    return std::abs(predicted - speed(row)) <= uncertainty;
                })) {
                left.normalSpeedMetersPerSecond = left.side == 0 ? -firstMagnitude : firstMagnitude;
                right.normalSpeedMetersPerSecond = right.side == 0 ? -secondMagnitude : secondMagnitude;
                return std::array{left, right};
            }
        }
    }
    return std::nullopt;
}

bool loadsOpeningCorner(const SlidingSurface& surface, const ContactConstraint& row) {
    const auto loaded = [&](const std::optional<OpeningFace>& opening) {
        return opening && row[opening->side][opening->corner] != world::Vector3Double{};
    };
    return loaded(surface.opening) || loaded(surface.secondOpening);
}

// Projecting a departing corner changes the predicted volume rate. Restore
// the initial P1 rate through the opposite vertex, which carries no contact
// load. The volume gradient is the inward double-area vector divided by six
// (Shewchuk 2002, §2.4, Eq. 6).
void preserveOpeningVolume(const SlidingSurface& surface, std::span<const world::MaterialVolume> extents,
                           const ContactConstraint& initial, ContactConstraint& predicted) {
    if (!surface.opening) {
        return;
    }
    for (std::size_t side = 0; side < 2; ++side) {
        const auto planes = volumePlanes(extents[surface.owners[side]]);
        const auto opposite = surface.oppositeCorners[side];
        double difference = 0;
        for (std::size_t corner = 0; corner < 4; ++corner) {
            difference += computeDotProduct(planes[corner].inward,
                                            subtractVectors(initial[side][corner], predicted[side][corner]));
        }
        auto& current = predicted[side][opposite];
        const auto direction = planes[opposite].inward;
        current = addVectors(current, scaleVector(direction, difference / computeDotProduct(direction, direction)));
    }
}

// After the face opens, the surviving segment or point still fixes a support
// plane. A full face supplies its two tangents. At a crossing of two edges,
// each supplies one. Their normal velocity differences fix the affine rate
// at the foot of every departing corner, without carrying state across steps.
bool continueOpeningEdge(const ContactPatch& patch, SlidingSurface& surface,
                         std::span<const world::MaterialVolume> extents, std::span<const CornerVectors> velocities) {
    using world::Vector3Double;
    if (patch.rows.size() < 2 || patch.rows.size() > 3) {
        return false;
    }
    const auto& center = patch.rows.front();
    std::array<std::array<std::size_t, 4>, 2> active{};
    std::array<std::size_t, 2> count{};
    for (std::size_t side = 0; side < 2; ++side) {
        for (std::size_t corner = 0; corner < 4; ++corner) {
            if (center[side][corner] != Vector3Double{}) {
                active[side][count[side]++] = corner;
            }
        }
        if (count[side] == 0 || count[side] == 4) {
            return false;
        }
    }
    // The centroid precedes the extremes. A segment requires edge–face (2+3)
    // support, a point requires crossing edges (2+2) or a tip on a face (1+3).
    if (count[0] + count[1] != patch.rows.size() + 2) {
        return false;
    }
    const auto position = [&](std::size_t side, std::size_t corner) {
        return world::exactPlanePosition(extents[surface.owners[side]].cornersMeters[corner]);
    };
    const auto velocity = [&](std::size_t side, std::size_t corner) {
        return velocities[surface.owners[side]][corner];
    };
    const auto primary = count[0] >= count[1] ? 0u : 1u;
    const auto secondary = count[primary] == 3 ? primary : 1 - primary;
    const auto origin = position(primary, active[primary][0]);
    const auto reference = velocity(primary, active[primary][0]);
    const auto edge = [&](std::size_t side, std::size_t index) {
        return world::faceDifference(position(side, active[side][index]), position(side, active[side][0]));
    };
    const auto relative = [&](std::size_t side, std::size_t index) {
        return subtractVectors(velocity(side, active[side][index]), velocity(side, active[side][0]));
    };
    const auto first = edge(primary, 1), second = edge(secondary, count[secondary] - 1);
    const auto area = world::faceCrossProduct(first, second);
    const auto denominator = world::faceDotProduct(area, area);
    if (denominator == 0) {
        return false;
    }
    const auto height = [&](std::size_t side, std::size_t corner) {
        return world::faceDotProduct(world::faceDifference(position(side, corner), origin), area);
    };
    const auto orientation = -height(0, surface.oppositeCorners[0]).sign();
    if (orientation == 0) {
        return false;
    }
    surface.normal = scaleVector(world::unitFaceNormal(area), orientation);
    for (std::size_t side = 0; side < 2; ++side) {
        // The opposite corner lies farthest from the plane. No other corner
        // may meet the support or lie beyond it on the opposing side.
        const int direction = side == 0 ? -1 : 1;
        auto& opposite = surface.oppositeCorners[side];
        for (std::size_t corner = 0; corner < 4; ++corner) {
            if (center[side][corner] == Vector3Double{}) {
                const auto clearance = height(side, corner);
                if (clearance.sign() != direction * orientation) {
                    return false;
                }
                if (abs(clearance) > abs(height(side, opposite))) {
                    opposite = corner;
                }
            }
        }
        for (std::size_t corner = 0; corner < 4; ++corner) {
            if (corner == opposite || center[side][corner] != Vector3Double{}) {
                continue;
            }
            if (height(side, corner) == height(side, opposite)) {
                return false;
            }
            const auto difference = world::faceDifference(position(side, corner), origin);
            const auto firstWeight = world::roundRationalToBinary64(
                world::faceDotProduct(world::faceCrossProduct(difference, second), area) / denominator);
            const auto secondWeight = world::roundRationalToBinary64(
                world::faceDotProduct(world::faceCrossProduct(first, difference), area) / denominator);
            const auto variation = addVectors(scaleVector(relative(primary, 1), firstWeight),
                                              scaleVector(relative(secondary, count[secondary] - 1), secondWeight));
            const auto motion = subtractVectors(velocity(side, corner), reference);
            const auto speed = computeDotProduct(subtractVectors(motion, variation), surface.normal);
            if (!(direction * speed > 0) || !std::isfinite(speed)) {
                return false;
            }
            auto& target = surface.opening ? surface.secondOpening : surface.opening;
            target = OpeningFace{side, corner, speed};
        }
    }
    return true;
}
} // namespace derivean::simulation::motion
