#include "world-lava-channel/fn/ChannelIntersection.hpp"

#include "world-vector/fn/Vector3DoubleOperations.hpp"
#include "world-volume/fn/Quadrature.hpp"

#include <algorithm>
#include <cmath>

namespace derivean::world {
namespace {

double endOfLevelFill(const TerrainRift& rift) noexcept {
    const double height = rift.overlapMeters;
    if (rift.lava.fillMeters >= height) {
        return rift.halfMouthMeters;
    }
    const double width = rift.halfBaseMeters - rift.halfMouthMeters;
    // Measure from the nearer endpoint. Reconstructing the full base
    // by adding the width to the mouth can miss it by one spacing.
    if (rift.lava.fillMeters < 0.5 * height) {
        return rift.halfBaseMeters - width * (rift.lava.fillMeters / height);
    }
    return rift.halfMouthMeters + width * ((height - rift.lava.fillMeters) / height);
}

// Transverse integral on the positive half of the section. Under the old
// roof, the height added is the smaller of the fill and the old clearance.
double sideArea(const TerrainRift& rift, double lower, double upper) noexcept {
    lower = std::max(lower, rift.halfMouthMeters);
    if (upper <= lower || rift.overlapMeters == 0.) {
        return 0.;
    }
    const double levelEnd = std::clamp(endOfLevelFill(rift), lower, upper);
    const double width = rift.halfBaseMeters - rift.halfMouthMeters;
    const double meanGap =
        0.5 * rift.overlapMeters * (((rift.halfBaseMeters - levelEnd) + (rift.halfBaseMeters - upper)) / width);
    return (levelEnd - lower) * rift.lava.fillMeters + (upper - levelEnd) * meanGap;
}

double sectionArea(const TerrainRift& rift, double lower, double upper) noexcept {
    if (lower >= upper) {
        return 0.;
    }
    const double mouth = std::max(0., std::min(upper, rift.halfMouthMeters) - std::max(lower, -rift.halfMouthMeters));
    return mouth * (rift.lava.fillMeters + rift.lava.roofMeters) + sideArea(rift, lower, upper) +
           sideArea(rift, -upper, -lower);
}

// For transverse x on a sphere of radius R, the edge plane in the carried
// frame gives strike*sin(angle) + outward*cos(angle) = -normal*x/sqrt(R²-x²).
// Solve the quadratic in tan(angle/2), using the product of roots for the
// smaller crossing (Goldberg, Eqs. 4–5, docs/credits.md).
void cutEdge(Vector3Double plane, double transverse, double radius, const auto& insert) noexcept {
    const auto [normal, strike, outward] = plane;
    const double offset = normal * (transverse / std::sqrt((radius - transverse) * (radius + transverse)));
    const double constant = offset + outward;
    const double quadratic = offset - outward;
    const double discriminant = std::fma(-constant, quadratic, strike * strike);
    if (discriminant < 0.) {
        return;
    }
    const double numerator = -strike - std::copysign(std::sqrt(discriminant), strike);
    if (quadratic != 0.) {
        insert(2. * std::atan(numerator / quadratic));
    }
    if (numerator != 0.) {
        insert(2. * std::atan(constant / numerator));
    }
}

// For fixed strike angle the four hemispheres each impose one bound
// on x/sqrt(R²-x²), a monotone function over the entire channel.
double clippedSection(const TerrainRift& rift, double radius, const std::array<Vector3Double, 4>& planes, double angle,
                      double span, bool& subdivide) noexcept {
    const double sine = std::sin(angle);
    const double cosine = std::cos(angle);
    double lower = -rift.halfBaseMeters;
    double upper = rift.halfBaseMeters;
    for (const auto& [normal, strike, outward] : planes) {
        const double projected = std::fma(strike, sine, outward * cosine);
        if (normal == 0.) {
            if (projected < 0.) {
                return 0.;
            }
            continue;
        }
        const double denominator = std::hypot(normal, projected);
        const double cut = -std::copysign(radius, normal) * (projected / denominator);
        if (normal > 0.) {
            lower = std::max(lower, cut);
        } else {
            upper = std::min(upper, cut);
        }
        // Near a chart pole the denominator can be small. Limit angular
        // width to 1/6 of its local scale, as in RiftTransfer.cpp.
        if (std::abs(cut) <= rift.halfBaseMeters && 6. * span * std::hypot(strike, outward) > denominator) {
            subdivide = true;
        }
    }
    return sectionArea(rift, lower, upper);
}

double integrateStrip(const TerrainRift& rift, double radius, const std::array<Vector3Double, 4>& planes, double start,
                      double finish) noexcept {
    const double span = finish - start;
    const double centre = start + 0.5 * span;
    bool subdivide = false;
    if (clippedSection(rift, radius, planes, centre, span, subdivide) == 0.) {
        return 0.;
    }
    if (subdivide && start < centre && centre < finish) {
        return integrateStrip(rift, radius, planes, start, centre) +
               integrateStrip(rift, radius, planes, centre, finish);
    }
    double integral = 0.;
    integrateSegment(centre, 0.5 * span, [&](double angle, double weight) {
        integral += weight * clippedSection(rift, radius, planes, angle, 0., subdivide);
    });
    return integral;
}

} // namespace

double channelIntersectionCubicMeters(const TerrainRift& rift, double radiusMeters,
                                      const std::array<Vector3Double, 4>& corners) noexcept {
    // Snyder's cylindrical equal-area coordinates (10-1, 10-2 in
    // docs/credits.md) give dA = dx R d(angle). Split at each cell
    // vertex and each crossing of a transverse change of slope or height.
    const double limit = (rift.halfLengthMeters - rift.tipLengthMeters) / radiusMeters;
    std::array<Vector3Double, 4> planes{};
    // Two ends, four vertices, two roots for six distances on four edges.
    std::array<double, 2 + 4 + 2 * 6 * 4> cuts{-limit, limit};
    auto end = cuts.begin() + 2;
    const auto insert = [&](double angle) {
        if (std::abs(angle) < limit) {
            *end++ = angle;
        }
    };
    const auto& [normal, strike, outward] = rift.frame.axes;
    const double level = endOfLevelFill(rift);
    for (unsigned edge = 0; edge < corners.size(); ++edge) {
        const auto first = corners[edge];
        const auto second = corners[(edge + 1) % corners.size()];
        insert(std::atan2(computeDotProduct(first, strike), computeDotProduct(first, outward)));
        // Opposite traversals use exactly opposite inward normals.
        const auto inward = computeCrossProduct(addVectors(first, second), subtractVectors(second, first));
        planes[edge] = {computeDotProduct(inward, normal), computeDotProduct(inward, strike),
                        computeDotProduct(inward, outward)};
        for (const double distance : {rift.halfMouthMeters, level, rift.halfBaseMeters}) {
            cutEdge(planes[edge], distance, radiusMeters, insert);
            cutEdge(planes[edge], -distance, radiusMeters, insert);
        }
    }
    std::sort(cuts.begin(), end);
    double volume = 0.;
    for (auto cut = cuts.begin() + 1; cut != end; ++cut) {
        const double start = *(cut - 1);
        if (*cut > start) {
            volume += integrateStrip(rift, radiusMeters, planes, start, *cut);
        }
    }
    return volume * radiusMeters;
}

} // namespace derivean::world
