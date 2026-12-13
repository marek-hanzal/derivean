#include "world-lava-balance/fn/DistributeLava.hpp"

#include "world-grid/schema/WorldGrid.hpp"
#include "world-lava-balance/fn/DistributeSector.hpp"
#include "world-lava/schema/LavaLobe.hpp"
#include "world-vector/fn/Vector3DoubleOperations.hpp"
#include "world-volume/fn/Quadrature.hpp"

#include <algorithm>
#include <cmath>
#include <limits>
#include <numbers>

namespace derivean::world {
namespace {

// On the unit sphere let x = chord²/4, t = radius²/4 and v = max(1-x/t, 0).
// The enclosed volume fraction is F = 1-v³. Subtract the uniform sphere
// fraction x so the azimuth primitive (F-x) dφ vanishes at BOTH poles.
// On an oriented great circle dφ = h du / (4x(1-x)), where h is the
// projection of the centre onto the edge normal and u is arc angle.
double edgeIntegral(Vector3Double first, Vector3Double second, Vector3Double center, double radiusSquared) noexcept {
    // Anchor near the cap. A small end angle obtained by subtracting two
    // full arc angles would lose precision on a 32 m disk at a panel corner.
    const bool reverse = computeVectorLengthSquared(subtractVectors(center, second)) <
                         computeVectorLengthSquared(subtractVectors(center, first));
    if (reverse) {
        std::swap(first, second);
    }
    const auto cross = computeCrossProduct(first, subtractVectors(second, first));
    const double sine = computeVectorLength(cross);
    const auto normal = scaleVector(cross, 1. / sine);
    const auto offset = subtractVectors(center, first);
    const double height = computeDotProduct(offset, normal);
    if (height == 0.) {
        return 0.;
    }

    if (height * height > radiusSquared) {
        // The entire edge is outside. In the half-angle difference below,
        // expand (first-center)·(second-center) in the frame of the near
        // endpoint. Use half its squared chord for 1-first·center to keep
        // normalization error from dominating a tiny disk at a corner.
        const double denominator = .5 * computeVectorLengthSquared(offset) * (1. + computeDotProduct(first, second)) +
                                   computeDotProduct(offset, computeCrossProduct(first, cross));
        return std::atan2((reverse ? -height : height) * sine, denominator);
    }

    // Measure u from the nearest point of the supporting great circle.
    // Use differences of rays even for the short chords on a planetary edge.
    const double along = computeDotProduct(center, first);
    const double across = computeDotProduct(offset, computeCrossProduct(first, normal));
    // The projected length can be zero. Avoid cancellation in 1-height².
    const double projection = std::sqrt(along * along + across * across);
    const double minimumSquared = 2. * height * height / (1. + projection);
    const auto squaredChord = [&](double angle) {
        const double halfSine = std::sin(.5 * angle);
        return minimumSquared + 4. * projection * halfSine * halfSine;
    };
    const double start = std::atan2(across, along);
    const double finish = start + std::atan2(sine, computeDotProduct(first, second));
    double integral = 0.;
    double lower = start;
    const auto integrateTo = [&](double upper) {
        if (upper <= lower || upper > finish) {
            return;
        }
        if (squaredChord(.5 * (lower + upper)) >= radiusSquared) {
            // Outside the disk (F-x)/(4x(1-x)) = 1/chord². Integrate with
            // tan(u/2) and take the difference of the angles in one atan2.
            const double halfSpan = .5 * (upper - lower);
            const double denominator = .5 * minimumSquared * std::cos(halfSpan) +
                                       2. * projection * std::sin(.5 * lower) * std::sin(.5 * upper);
            integral += std::atan2(height * std::sin(halfSpan), denominator);
        } else {
            // Inside, cancel both removable singularities before applying
            // six-point Gauss-Legendre on arcs <= 1/6 radian (DLMF §3.5(v)).
            const double fraction = .25 * radiusSquared;
            integrateCoordinate(lower, upper, [&](double angle, double weight) {
                const double remaining = std::max(0., 1. - squaredChord(angle) / radiusSquared);
                const double correction =
                    fraction == 1. ? 0.
                                   : (1. - fraction) * remaining * remaining / (1. - fraction + fraction * remaining);
                integral += weight * height * (1. + remaining + correction) / radiusSquared;
            });
        }
        lower = upper;
    };

    // cos(distance) = projection*cos(u). Start lies in [-π,π] and the arc
    // is shorter than π. A wide cap can cross again after the far pole.
    const double discriminant = radiusSquared * (1. - .25 * radiusSquared) - height * height;
    if (discriminant > 0.) {
        const double boundary = std::atan2(std::sqrt(discriminant), 1. - .5 * radiusSquared);
        integrateTo(-boundary);
        integrateTo(boundary);
        integrateTo(2. * std::numbers::pi - boundary);
    }
    integrateTo(finish);
    return reverse ? -integral : integral;
}

double lavaCellFraction(const WorldGrid& grid, std::uint32_t cell, Vector3Double center, double chordRadius) noexcept {
    // Restore the uniform part and integrate the residual around the cell
    // (Green's theorem, Strang & Herman 6.13 in docs/credits.md).
    double integral = .5 * grid.cellAreasSquareMeters[cell] / (grid.planetRadiusMeters * grid.planetRadiusMeters);
    const auto& corners = grid.cellPolygonCornerDirections[cell];
    for (unsigned edge = 0; edge < corners.size(); ++edge) {
        integral += edgeIntegral(corners[edge], corners[(edge + 1) % 4], center, chordRadius * chordRadius);
    }
    return integral / (2. * std::numbers::pi);
}

} // namespace

bool distributeLavaVolume(const WorldGrid& grid, const LavaLobe& lobe, std::span<const std::uint32_t> cells,
                          std::span<double> volumes) {
    if (cells.empty()) {
        return false;
    }
    if (cells.size() == 1) {
        volumes[cells.front()] += lobe.volumeCubicMeters;
        return true;
    }
    if (lobe.innerRadiusMeters > 0.) {
        return distributeSectorVolume(grid, lobe, cells, volumes);
    }
    const double radius = lobe.radiusMeters / grid.planetRadiusMeters;
    // Bound roundoff accumulated over the edges plus the uncertainty of
    // locating the cap on the unit sphere relative to its chord radius.
    const double tolerance = 8. * std::numeric_limits<double>::epsilon() * (cells.size() + 1. / radius);
    // Integrate small shares directly. Close the last few rounding bits in
    // the largest share so that a grazing intersection keeps its volume.
    double sum = 0., largest = 0.;
    std::uint32_t owner = cells.front();
    for (const auto cell : cells) {
        const double fraction = lavaCellFraction(grid, cell, lobe.direction, radius);
        if (!(fraction >= -tolerance)) {
            return false;
        }
        if (fraction > largest) {
            largest = fraction;
            owner = cell;
        }
        const double share = std::max(0., fraction);
        sum += share;
        volumes[cell] += lobe.volumeCubicMeters * share;
    }
    if (!(std::abs(1. - sum) <= tolerance && largest + (1. - sum) >= 0.)) {
        return false;
    }
    volumes[owner] += lobe.volumeCubicMeters * (1. - sum);
    return true;
}

} // namespace derivean::world
