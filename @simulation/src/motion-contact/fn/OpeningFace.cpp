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

// The active segment has one triangle and one edge. Carry no state or plane
// between revisions. Recover the departing side from the two positive clearances.
bool continueOpeningEdge(const ContactPatch& patch, SlidingSurface& surface,
                         std::span<const world::MaterialVolume> extents, std::span<const CornerVectors> velocities) {
    using world::Vector3Double;
    const auto& center = patch.rows.front();
    const auto edge = std::ranges::count(center[0], Vector3Double{}) == 2 ? 0u : 1u;
    const auto face = 1 - edge;
    if (std::ranges::count(center[edge], Vector3Double{}) != 2 ||
        std::ranges::count(center[face], Vector3Double{}) != 1) {
        return false;
    }
    const auto edgeOwner = surface.owners[edge], faceOwner = surface.owners[face];
    const auto opposite = surface.oppositeCorners[face];
    const auto corner = [&](std::size_t offset) {
        return (opposite + offset) % 4;
    };
    const auto point = [&](std::size_t offset) {
        return world::exactPlanePosition(extents[faceOwner].cornersMeters[corner(offset)]);
    };
    const auto origin = point(1);
    const auto first = world::faceDifference(point(2), origin), second = world::faceDifference(point(3), origin);
    const auto area = world::faceCrossProduct(first, second);
    const auto outside = -world::faceDotProduct(area, world::faceDifference(point(0), origin)).sign();
    const auto normal = scaleVector(world::unitFaceNormal(area), outside);
    surface.normal = scaleVector(normal, edge == 1 ? 1 : -1);
    std::array<std::size_t, 2> freeCorners{};
    std::size_t count = 0;
    for (std::size_t index = 0; index < 4; ++index) {
        if (center[edge][index] == Vector3Double{}) {
            freeCorners[count++] = index;
        }
    }
    const auto position = [&](std::size_t index) {
        return world::faceDifference(world::exactPlanePosition(extents[edgeOwner].cornersMeters[index]), origin);
    };
    const auto firstHeight = world::faceDotProduct(position(freeCorners[0]), area);
    const auto secondHeight = world::faceDotProduct(position(freeCorners[1]), area);
    if (firstHeight.sign() != outside || secondHeight.sign() != outside || firstHeight == secondHeight) {
        return false;
    }
    if (abs(firstHeight) > abs(secondHeight)) {
        std::swap(freeCorners[0], freeCorners[1]);
    }
    const auto tip = freeCorners[0];
    const auto difference = position(tip);
    const auto denominator = world::faceDotProduct(area, area);
    const auto firstWeight = world::roundRationalToBinary64(
        world::faceDotProduct(world::faceCrossProduct(difference, second), area) / denominator);
    const auto secondWeight = world::roundRationalToBinary64(
        world::faceDotProduct(world::faceCrossProduct(first, difference), area) / denominator);
    // Evaluate the face's affine normal rate at the foot of the free corner.
    // These are derivative coordinates only. Loads still use the exact segment.
    const auto relative = [&](std::size_t offset) {
        return subtractVectors(velocities[faceOwner][corner(offset)], velocities[faceOwner][corner(1)]);
    };
    const auto variation = addVectors(scaleVector(relative(2), firstWeight), scaleVector(relative(3), secondWeight));
    const auto motion = subtractVectors(velocities[edgeOwner][tip], velocities[faceOwner][corner(1)]);
    const auto speed = computeDotProduct(subtractVectors(motion, variation), normal);
    if (!(speed > 0) || !std::isfinite(speed)) {
        return false;
    }
    surface.oppositeCorners[edge] = freeCorners[1];
    surface.opening = OpeningFace{edge, tip, edge == 1 ? speed : -speed};
    return true;
}
} // namespace derivean::simulation::motion
