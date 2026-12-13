#include "world-terrain-sample/fn/ClipTerrain.hpp"

#include "world-contact/fn/Window.hpp"
#include "world-terrain/fn/RiftSection.hpp"
#include "world-terrain/fn/TerrainColumn.hpp"

#include <cmath>
#include <optional>
#include <utility>

namespace derivean::world {
namespace {

using Fragment = std::optional<ContactWindow>;

// Remove the half-space gradient . localOffset <= limit from the remainder.
// Both children retain exactly opposite planes in the original probe frame.
Fragment take(Fragment& remainder, const TerrainTangent& tangent, Vector3Double gradient, double limit) {
    if (!remainder) {
        return {};
    }
    const double length = computeVectorLength(gradient);
    if (limit >= tangent.reachMeters * length) {
        return std::exchange(remainder, std::nullopt);
    }
    if (limit <= -tangent.reachMeters * length) {
        return {};
    }
    const auto normal = scaleVector(gradient, 1. / length);
    const double distance = limit / length + computeDotProduct(normal, tangent.centerOffsetMeters);
    auto inside = *remainder;
    intersection::restrictWindow(inside, {normal, distance});
    intersection::restrictWindow(*remainder, {scaleVector(normal, -1.), -distance});
    return inside;
}

void emit(VolumeAddress owner, Fragment fragment, std::vector<TerrainPiece>& pieces) {
    if (fragment) {
        pieces.push_back({owner, std::move(*fragment)});
    }
}

void splitSurface(const TerrainTangent& tangent, VolumeAddress rock, Fragment column, Vector3Double gradient,
                  double limit, std::vector<TerrainPiece>& pieces) {
    emit(rock, take(column, tangent, gradient, limit), pieces);
    ++rock.root[2];
    emit(rock, std::move(column), pieces);
}

// Linearize r/r0 times each inequality, where r0 is the patch radius.
// The factor is positive. All planes use the same denominator, so the
// zero transverse cut remains a plane through the planet centre, even
// when it coincides with a panel seam. Subtract the gradient of r*level/r0.
Vector3Double atLevel(const TerrainTangent& tangent, Vector3Double scaledGradient, double level) {
    return subtractVectors(scaledGradient, scaleVector(tangent.direction, level / tangent.radiusMeters));
}

void splitProfile(const TerrainTangent& tangent, VolumeAddress rock, Fragment column, const TerrainRift& rift,
                  double transverseMeters, Vector3Double transverseGradient, std::vector<TerrainPiece>& pieces) {
    const auto lip = riftSection(rift, rift.halfMouthMeters);
    const auto floorGradient = atLevel(tangent, tangent.scaledRiseGradient, lip.floorHeightMeters);
    for (double sign : {-1., 1.}) {
        const double distance = sign * transverseMeters;
        const auto outward = scaleVector(transverseGradient, sign);
        const auto mouthGradient = atLevel(tangent, outward, rift.halfMouthMeters);
        auto flank = take(column, tangent, scaleVector(mouthGradient, -1.), distance - rift.halfMouthMeters);
        if (!flank) {
            continue;
        }
        // In the overhang strip remove rock up to the floor, then the
        // opening up to the sloping underside. Multiply by the strip width
        // instead of dividing by a possibly sub-voxel width.
        const auto baseGradient = atLevel(tangent, outward, rift.halfBaseMeters);
        auto overhang =
            hasTerrainGap(lip) ? take(flank, tangent, baseGradient, rift.halfBaseMeters - distance) : Fragment{};
        if (overhang) {
            emit(rock, take(overhang, tangent, floorGradient, lip.floorHeightMeters - tangent.equivalentRiseMeters),
                 pieces);
            const double width = rift.halfBaseMeters - rift.halfMouthMeters;
            const auto gradient =
                addVectors(scaleVector(floorGradient, width), scaleVector(baseGradient, rift.overlapMeters));
            const double limit = width * (lip.floorHeightMeters - tangent.equivalentRiseMeters) +
                                 rift.overlapMeters * (rift.halfBaseMeters - distance);
            auto empty = rock;
            ++empty.root[2];
            emit(empty, take(overhang, tangent, gradient, limit), pieces);
        }
        const double lift = riftLipMeters(rift, sign);
        const auto gradient = addVectors(scaleVector(tangent.scaledRiseGradient, rift.flankWidthMeters),
                                         scaleVector(atLevel(tangent, outward, riftHalfWidthMeters(rift)), lift));
        const double limit =
            lift * (riftHalfWidthMeters(rift) - distance) - rift.flankWidthMeters * tangent.equivalentRiseMeters;
        splitSurface(tangent, rock, std::move(overhang), gradient, limit, pieces);
        splitSurface(tangent, rock, std::move(flank), gradient, limit, pieces);
    }
    if (column && rift.halfMouthMeters > 0.) {
        const double floorMeters = riftSection(rift, 0.).surfaceHeightMeters;
        splitSurface(tangent, rock, std::move(column), atLevel(tangent, tangent.scaledRiseGradient, floorMeters),
                     floorMeters - tangent.equivalentRiseMeters, pieces);
    }
}

void carveProfile(const MetricCube& cube, const TerrainTangent& tangent, VolumeAddress rock, const TerrainRift& rift,
                  std::vector<ContactWindow>& remaining, std::vector<TerrainPiece>& pieces) {
    // Differentiate the two spherical equal-area coordinates in the fault
    // frame (Snyder, 1987, equations 10-1 and 10-2 in docs/credits.md).
    const auto& [normal, strike, up] = rift.frame.axes;
    const double across = tangent.referenceRadiusMeters * computeDotProduct(tangent.direction, normal);
    const double halfWidth = riftHalfWidthMeters(rift);
    const double scale = tangent.referenceRadiusMeters / tangent.radiusMeters;
    if (std::abs(across) >= halfWidth + (scale + halfWidth / tangent.radiusMeters) * tangent.reachMeters) {
        return;
    }
    const auto acrossGradient = scaleVector(normal, scale);

    // The two constant longitudes are already planes through the origin.
    // The validated half angle is less than one radian, so the intersection
    // of their inward half-spaces selects the exact atan2 interval.
    const double angle = rift.halfLengthMeters / tangent.referenceRadiusMeters;
    const auto along = scaleVector(strike, std::cos(angle));
    const auto radial = scaleVector(up, std::sin(angle));
    const auto center = addVectors(cube.centerMeters, tangent.centerOffsetMeters);
    if (std::abs(computeDotProduct(center, along)) - computeDotProduct(center, radial) >= tangent.reachMeters) {
        return;
    }

    // Every rejected strip can still meet another fault. Offer only these
    // disjoint remainders to later profiles, then to the unmodified bed.
    std::vector<ContactWindow> pending;
    pending.swap(remaining);
    for (auto& window : pending) {
        Fragment column{std::move(window)};
        const auto exclude = [&](Vector3Double gradient, double limit) {
            auto outside = take(column, tangent, scaleVector(gradient, -1.), -limit);
            if (outside && intersection::windowVolume(*outside, cube) != 0.) {
                remaining.push_back(std::move(*outside));
            }
        };
        for (double sign : {-1., 1.}) {
            exclude(atLevel(tangent, scaleVector(acrossGradient, sign), halfWidth), halfWidth - sign * across);
            const auto end = subtractVectors(scaleVector(along, sign), radial);
            exclude(end, -computeDotProduct(center, end));
        }
        if (column) {
            splitProfile(tangent, rock, std::move(column), rift, across, acrossGradient, pieces);
        }
    }
}

} // namespace

bool clipTerrain(const MetricCube& cube, const TerrainTangent& tangent, VolumeAddress rock, ContactWindow window,
                 std::span<const TerrainRift> rifts, std::span<const std::uint32_t> indices,
                 std::vector<TerrainPiece>& pieces) {
    std::vector<ContactWindow> remaining;
    remaining.push_back(std::move(window));
    for (const auto index : indices) {
        if (remaining.empty()) {
            break;
        }
        if (index >= rifts.size()) {
            return false;
        }
        carveProfile(cube, tangent, rock, rifts[index], remaining, pieces);
    }
    for (auto& part : remaining) {
        splitSurface(tangent, rock, std::move(part), tangent.scaledRiseGradient, -tangent.equivalentRiseMeters, pieces);
    }
    return true;
}

} // namespace derivean::world
