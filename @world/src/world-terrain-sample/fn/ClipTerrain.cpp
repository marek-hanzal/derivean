#include "world-terrain-sample/fn/ClipTerrain.hpp"

#include "world-contact/fn/Window.hpp"
#include "world-terrain-sample/schema/TerrainCoordinate.hpp"
#include "world-terrain/fn/RiftSection.hpp"
#include "world-terrain/fn/TerrainColumn.hpp"

#include <cmath>
#include <optional>
#include <utility>

namespace derivean::world {
namespace {

using Fragment = std::optional<ContactWindow>;

TerrainCoordinate operator*(TerrainCoordinate coordinate, double factor) {
    return {coordinate.value * factor, scaleVector(coordinate.gradient, factor)};
}

TerrainCoordinate operator-(TerrainCoordinate first, TerrainCoordinate second) {
    return {first.value - second.value, subtractVectors(first.gradient, second.gradient)};
}

// Remove the nonpositive half-space from the remainder. Both children
// retain exactly opposite planes in the original probe frame.
Fragment take(Fragment& remainder, const TerrainTangent& tangent, TerrainCoordinate boundary) {
    if (!remainder) {
        return {};
    }
    const double limit = -boundary.value;
    const double length = computeVectorLength(boundary.gradient);
    if (limit >= tangent.reachMeters * length) {
        return std::exchange(remainder, std::nullopt);
    }
    if (limit <= -tangent.reachMeters * length) {
        return {};
    }
    const auto normal = scaleVector(boundary.gradient, 1. / length);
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

void splitSurface(const TerrainTangent& tangent, VolumeAddress rock, Fragment column, TerrainCoordinate surface,
                  std::vector<TerrainPiece>& pieces) {
    emit(rock, take(column, tangent, surface), pieces);
    ++rock.root[2];
    emit(rock, std::move(column), pieces);
}

void splitProfile(const TerrainTangent& tangent, VolumeAddress rock, Fragment column, const TerrainRift& rift,
                  TerrainCoordinate across, TerrainCoordinate rise, TerrainCoordinate scale,
                  std::vector<TerrainPiece>& pieces) {
    const auto lip = riftSection(rift, rift.halfMouthMeters);
    const auto floor = rise - scale * lip.floorHeightMeters;
    for (double sign : {-1., 1.}) {
        const auto distance = across * sign;
        auto flank = take(column, tangent, scale * rift.halfMouthMeters - distance);
        if (!flank) {
            continue;
        }
        // In the overhang strip remove rock up to the floor, then the
        // opening up to the sloping underside. Cross-multiply by the
        // unscaled strip width even when the scaled width tends to zero.
        const auto span = scale * rift.halfBaseMeters - distance;
        auto overhang = hasTerrainGap(lip) ? take(flank, tangent, span * -1.) : Fragment{};
        if (overhang) {
            emit(rock, take(overhang, tangent, floor), pieces);
            const double width = rift.halfBaseMeters - rift.halfMouthMeters;
            const auto underside = floor * width - span * rift.overlapMeters;
            auto empty = rock;
            ++empty.root[2];
            emit(empty, take(overhang, tangent, underside), pieces);
        }
        const auto inward = scale * riftHalfWidthMeters(rift) - distance;
        const auto surface = rise * rift.flankWidthMeters - inward * riftLipMeters(rift, sign);
        splitSurface(tangent, rock, std::move(overhang), surface, pieces);
        splitSurface(tangent, rock, std::move(flank), surface, pieces);
    }
    if (column && rift.halfMouthMeters > 0.) {
        const auto bottom = rise - scale * riftSection(rift, 0.).surfaceHeightMeters;
        splitSurface(tangent, rock, std::move(column), bottom, pieces);
    }
}

bool carveProfile(const MetricCube& cube, const TerrainTangent& tangent, VolumeAddress rock, const TerrainRift& rift,
                  std::vector<ContactWindow>& remaining, std::vector<TerrainPiece>& pieces) {
    const auto& [normal, strike, up] = rift.frame.axes;
    const double reference = tangent.referenceRadiusMeters;
    const double ratio = reference / tangent.radiusMeters;
    const TerrainCoordinate across{reference * computeDotProduct(tangent.direction, normal),
                                   scaleVector(normal, ratio)};
    const double halfWidth = riftHalfWidthMeters(rift);
    if (std::abs(across.value) >= halfWidth + (ratio + halfWidth / tangent.radiusMeters) * tangent.reachMeters) {
        return true;
    }

    // The two constant longitudes are exact planes through the origin.
    const double angle = rift.halfLengthMeters / reference;
    const auto along = scaleVector(strike, std::cos(angle));
    const auto radial = scaleVector(up, std::sin(angle));
    const auto center = addVectors(cube.centerMeters, tangent.centerOffsetMeters);
    if (std::abs(computeDotProduct(center, along)) - computeDotProduct(center, radial) >= tangent.reachMeters) {
        return true;
    }

    // Linearize r/r0 times each inequality with the same positive
    // denominator. Across is then exactly planar, including at a seam.
    const TerrainCoordinate denominator{1., scaleVector(tangent.direction, 1. / tangent.radiusMeters)};
    const TerrainCoordinate rise{tangent.equivalentRiseMeters, tangent.scaledRiseGradient};
    const double tip = rift.tipLengthMeters;
    TerrainCoordinate strikeDistance{};
    if (tip > 0.) {
        // Differentiate the strike coordinate R atan2(s,u) of Snyder
        // (1987), equations 10-1 and 10-2 in docs/credits.md.
        const double forward = computeDotProduct(tangent.direction, strike);
        const double outward = computeDotProduct(tangent.direction, up);
        const double projectionSquared = forward * forward + outward * outward;
        if (!(projectionSquared > 0.)) {
            return false;
        }
        const auto axis = subtractVectors(scaleVector(strike, outward), scaleVector(up, forward));
        const double longitude = reference * std::atan2(forward, outward);
        const auto gradient = scaleVector(axis, ratio / projectionSquared);
        strikeDistance = {longitude, addVectors(gradient, scaleVector(denominator.gradient, longitude))};
    }

    // Every rejected strip can still meet another fault. Offer only these
    // disjoint remainders to later profiles, then to the unmodified bed.
    std::vector<ContactWindow> pending;
    pending.swap(remaining);
    const auto exclude = [&](Fragment& column, TerrainCoordinate margin) {
        auto outside = take(column, tangent, margin);
        if (outside && intersection::windowVolume(*outside, cube) != 0.) {
            remaining.push_back(std::move(*outside));
        }
    };
    const auto carveStrip = [&](Fragment strip, TerrainCoordinate transverse, TerrainCoordinate height,
                                TerrainCoordinate scale) {
        for (double sign : {-1., 1.}) {
            exclude(strip, scale * halfWidth - transverse * sign);
        }
        if (strip) {
            splitProfile(tangent, rock, std::move(strip), rift, transverse, height, scale, pieces);
        }
    };
    for (auto& window : pending) {
        Fragment column{std::move(window)};
        for (double sign : {-1., 1.}) {
            if (tip == 0.) {
                const auto inward = subtractVectors(radial, scaleVector(along, sign));
                exclude(column, {computeDotProduct(center, inward), inward});
                continue;
            }
            // In each end strip k = (L - sign*y)/T. Linearize the
            // numerator times r/r0 and use its equality with T*r/r0
            // as the join. At the apex both side margins force x=0.
            // Neither the apex nor a short tip requires division by k or T.
            const auto outward = strikeDistance * sign;
            const auto join = denominator * (rift.halfLengthMeters - tip) - outward;
            auto end = take(column, tangent, join);
            if (end) {
                const auto remainingLength = denominator * rift.halfLengthMeters - outward;
                carveStrip(std::move(end), across * tip, rise * tip, remainingLength);
            }
        }
        if (column && tip < rift.halfLengthMeters) {
            carveStrip(std::move(column), across, rise, denominator);
        }
    }
    return true;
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
        if (index >= rifts.size() || !carveProfile(cube, tangent, rock, rifts[index], remaining, pieces)) {
            return false;
        }
    }
    for (auto& part : remaining) {
        splitSurface(tangent, rock, std::move(part), {tangent.equivalentRiseMeters, tangent.scaledRiseGradient},
                     pieces);
    }
    return true;
}

} // namespace derivean::world
