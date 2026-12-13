#include "world-lava-balance/fn/DistributeSector.hpp"

#include "world-grid/fn/Panel.hpp"
#include "world-lava/schema/LavaLobe.hpp"
#include "world-volume/fn/Quadrature.hpp"
#include "world-voxel/fn/FacePolygonOperations.hpp"

#include <algorithm>
#include <cmath>
#include <limits>
#include <numbers>
#include <numeric>
#include <vector>

namespace derivean::world {
namespace {

// On the unit sphere a chord s subtends an angle with cosine 1 - s²/2.
// Gnomonic radius is its tangent (Snyder 22-1 in docs/credits.md).
double tangentRadius(double chord) noexcept {
    return chord * std::sqrt(1. - .25 * chord * chord) / (1. - .5 * chord * chord);
}

// Lambert area s ds dφ (Snyder 24-1). Integrate the difference of the
// two squared kernels up to s. Factor the inner branch to retain the
// fourth-order zero at the vent. The argument is tan² of the central angle.
double radialFraction(double tangentSquared, double outerSquared, double ratioSquared) noexcept {
    const double length = std::sqrt(1. + tangentSquared);
    const double fraction = 2. * tangentSquared / (length * (1. + length) * outerSquared);
    if (fraction < ratioSquared) {
        const double inner = fraction / ratioSquared;
        return fraction * inner * (3. - fraction - inner);
    }
    const double left = 1. - fraction;
    return 1. - left * left * left / (1. - ratioSquared);
}

// Outside the cap the radial fraction is one. Integrate 8 cos⁴(φ)/(3π)
// exactly on the forward half-plane, where atan2 has no branch cut.
double angularPrimitive(double forward, double side) noexcept {
    const double squared = forward * forward + side * side;
    return (std::atan2(side, forward) + forward * side / squared * (1. + 2. / 3. * forward * forward / squared)) /
           std::numbers::pi;
}

double integrateInterior(double lower, double upper, double distanceSquared, double reach,
                         const auto& sample) noexcept {
    const double span = upper - lower;
    const double middle = std::midpoint(lower, upper);
    // Limit six-node Gauss intervals to 1/5 of the distance to the
    // azimuth pole (DLMF §3.5(v)). At 2^-16 of the outer radius the
    // enclosed fraction is at most 27 (s/b)⁴, below binary64 roundoff.
    if (25. * span * span > distanceSquared + middle * middle && span > reach / 65536.) {
        return integrateInterior(lower, middle, distanceSquared, reach, sample) +
               integrateInterior(middle, upper, distanceSquared, reach, sample);
    }
    double sum = 0.;
    integrateSegment(middle, .5 * span, [&](double along, double weight) {
        sum += weight * sample(along, distanceSquared + along * along);
    });
    return sum;
}

double edgeFraction(Vector3Double first, Vector3Double second, double reach, double innerReach, double outerSquared,
                    double ratioSquared) noexcept {
    // Parameterize the oriented line by distance along it from the
    // perpendicular foot. Then dφ = distance dt / (distance² + t²).
    const auto tangent = normalizeVector(subtractVectors(second, first));
    const double distance = first.coordinateX * tangent.coordinateY - first.coordinateY * tangent.coordinateX;
    if (distance == 0.) {
        return 0.;
    }
    const double squared = distance * distance;
    const double start = computeDotProduct(first, tangent);
    const double finish = computeDotProduct(second, tangent);
    const double extent = std::sqrt(std::max(0., reach * reach - squared));
    const auto primitive = [&](double along) {
        return angularPrimitive(distance * tangent.coordinateY + along * tangent.coordinateX,
                                along * tangent.coordinateY - distance * tangent.coordinateX);
    };
    const double begin = std::max(start, -extent);
    const double end = std::min(finish, extent);
    if (end <= begin) {
        return primitive(finish) - primitive(start);
    }
    double total = begin > start ? primitive(begin) - primitive(start) : 0.;
    if (end < finish) {
        total += primitive(finish) - primitive(end);
    }
    const auto sample = [&](double along, double tangentSquared) {
        const double forward = distance * tangent.coordinateY + along * tangent.coordinateX;
        const double cosineSquared = forward * forward / tangentSquared;
        return cosineSquared * cosineSquared * radialFraction(tangentSquared, outerSquared, ratioSquared) /
               tangentSquared;
    };
    const double boundary = std::sqrt(std::max(0., innerReach * innerReach - squared));
    double lower = begin;
    double inside = 0.;
    for (const double upper : {-boundary, boundary, end}) {
        if (upper > lower && upper <= end) {
            inside += integrateInterior(lower, upper, squared, reach, sample);
            lower = upper;
        }
    }
    return total + 8. / (3. * std::numbers::pi) * distance * inside;
}

double cellFraction(const std::array<Vector3Double, 4>& corners, const LavaLobe& lobe, double outer, double ratio) {
    // In the gnomonic chart the four great circles are straight lines.
    // Clip only the forward bounding box. The far side of the sphere
    // never enters this chart, even at a corner of three broad panels.
    const double reach = tangentRadius(outer);
    const auto side = computeCrossProduct(lobe.direction, lobe.axis);
    auto polygon = intersection::rectangle({.5 * reach, 0., 0.}, {.5 * reach, 0., 0.}, {0., reach, 0.});
    for (unsigned edge = 0; edge < corners.size(); ++edge) {
        const auto first = corners[edge];
        const auto second = corners[(edge + 1) % corners.size()];
        const auto inward = computeCrossProduct(addVectors(first, second), subtractVectors(second, first));
        const auto fromFirst = subtractVectors(lobe.direction, first);
        const auto fromSecond = subtractVectors(lobe.direction, second);
        const auto offset =
            computeVectorLengthSquared(fromFirst) < computeVectorLengthSquared(fromSecond) ? fromFirst : fromSecond;
        const double height = computeDotProduct(offset, inward);
        const double forward = computeDotProduct(lobe.axis, inward);
        const double transverse = computeDotProduct(side, inward);
        if (height + reach * (std::max(0., forward) + std::abs(transverse)) <= 0.) {
            return 0.;
        }
        if (height + reach * (std::min(0., forward) - std::abs(transverse)) < 0.) {
            intersection::clip(polygon, [&](Vector3Double point) {
                return height + forward * point.coordinateX + transverse * point.coordinateY;
            });
            if (polygon.count < 3) {
                return 0.;
            }
        }
    }
    // Green's theorem (Strang & Herman 6.13). The circulation of
    // F(s) 8 cos⁴(φ) dφ/(3π) gives the volume fraction inside the cell.
    double sum = 0.;
    const double innerReach = tangentRadius(outer * ratio);
    auto previous = intersection::vertexAt(polygon, polygon.count - 1);
    for (std::size_t edge = 0; edge < polygon.count; ++edge) {
        const auto current = intersection::vertexAt(polygon, edge);
        sum += edgeFraction(previous, current, reach, innerReach, outer * outer, ratio * ratio);
        previous = current;
    }
    return sum;
}

} // namespace

bool distributeSectorVolume(const WorldGrid& grid, const LavaLobe& lobe, std::span<const std::uint32_t> cells,
                            std::span<double> volumes) {
    const double outer = lobe.radiusMeters / grid.planetRadiusMeters;
    const double ratio = lobe.innerRadiusMeters / lobe.radiusMeters;
    if (cells.empty() || !(outer > projectionRoundoff && outer < .01 && lobe.radiusMeters > 0. &&
                           ratio >= 1. / 3. - projectionRoundoff && ratio <= .5 + projectionRoundoff &&
                           std::abs(computeVectorLengthSquared(lobe.direction) - 1.) <= projectionRoundoff &&
                           std::abs(computeVectorLengthSquared(lobe.axis) - 1.) <= projectionRoundoff &&
                           std::abs(computeDotProduct(lobe.axis, lobe.direction)) <= projectionRoundoff &&
                           lobe.volumeCubicMeters >= 0. && std::isfinite(lobe.volumeCubicMeters))) {
        return false;
    }
    // Allow rounding of the supporting planes relative to the cap width
    // and accumulated quadrature error. Close on the largest share only.
    const double tolerance = 8. * std::numeric_limits<double>::epsilon() / outer + 1.e-13 * cells.size();
    std::vector<double> shares;
    shares.reserve(cells.size());
    double sum = 0.;
    for (const auto cell : cells) {
        const auto seen = cells.first(shares.size());
        if (cell >= volumes.size() || cell >= grid.cellPolygonCornerDirections.size() ||
            std::ranges::find(seen, cell) != seen.end()) {
            return false;
        }
        const double value = cellFraction(grid.cellPolygonCornerDirections[cell], lobe, outer, ratio);
        if (!(value >= -tolerance)) {
            return false;
        }
        shares.push_back(std::max(0., value));
        sum += shares.back();
    }
    if (!(std::abs(1. - sum) <= tolerance)) {
        return false;
    }
    *std::ranges::max_element(shares) += 1. - sum;
    for (std::size_t index = 0; index < cells.size(); ++index) {
        const auto cell = cells[index];
        const double updated = volumes[cell] + shares[index] * lobe.volumeCubicMeters;
        if (!(shares[index] >= 0. && std::isfinite(updated))) {
            return false;
        }
        shares[index] = updated;
    }
    for (std::size_t index = 0; index < cells.size(); ++index) {
        volumes[cells[index]] = shares[index];
    }
    return true;
}

} // namespace derivean::world
