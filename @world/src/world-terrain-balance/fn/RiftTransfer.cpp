#include "world-terrain-balance/fn/RiftTransfer.hpp"

#include "world-terrain/fn/RiftSection.hpp"
#include "world-vector/fn/Vector3DoubleOperations.hpp"
#include "world-volume/fn/Quadrature.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <numbers>

namespace derivean::world {
namespace {

// Integrate the solid part of riftSection from the left. The complete
// section balances, so on the right integrate backwards from the outer
// edge. Each flank is a triangle less any void under its roof.
double sectionPrimitive(const TerrainRift& rift, double transverseMeters) noexcept {
    const double distance = std::abs(transverseMeters);
    if (distance <= rift.halfMouthMeters) {
        // At the centre the symmetric opening and uplift cancel exactly.
        return -0.5 * rift.halfStepMeters * rift.flankWidthMeters -
               transverseMeters * (rift.overlapMeters + std::abs(rift.halfStepMeters));
    }
    const double remaining = riftHalfWidthMeters(rift) - distance;
    if (remaining <= 0.) {
        return 0.;
    }
    double twiceArea = riftLipMeters(rift, transverseMeters) * remaining * (remaining / rift.flankWidthMeters);
    if (distance < rift.halfBaseMeters) {
        const double underRoof = rift.halfBaseMeters - distance;
        twiceArea -= rift.overlapMeters * underRoof * (underRoof / (rift.halfBaseMeters - rift.halfMouthMeters));
    }
    return (transverseMeters < 0. ? 0.5 : -0.5) * twiceArea;
}

// Both signs of a transverse boundary satisfy
// (middle + slope * parameter)^2 = distance^2 * (1 + parameter^2).
// Factor differences of squares and recover the smaller root by the
// product of roots, retaining crossings close to a lip or a tangent.
// See Goldberg (1991), equations 4–5 in docs/credits.md.
void cutTransverse(double middle, double slope, double distance, const auto& insert) noexcept {
    if (distance == 0.) {
        if (slope != 0.) {
            insert(-middle / slope);
        }
        return;
    }
    const double discriminant = (middle - distance) * (middle + distance) + slope * slope;
    if (discriminant < 0.) {
        return;
    }
    const double product = middle * slope;
    const double numerator = -product - std::copysign(distance * std::sqrt(discriminant), product);
    const double quadratic = (slope - distance) * (slope + distance);
    if (quadratic != 0.) {
        insert(numerator / quadratic);
    }
    if (numerator != 0.) {
        insert((middle - distance) * (middle + distance) / numerator);
    }
}

} // namespace

double riftEdgeVolumeCubicMeters(const TerrainRift& rift, double radiusMeters, Vector3Double first,
                                 Vector3Double second) noexcept {
    const auto sum = addVectors(first, second);
    const auto difference = subtractVectors(second, first);
    const double sumLength = computeVectorLength(sum);
    const double differenceLength = computeVectorLength(difference);
    if (sumLength == 0. || differenceLength == 0. || rift.halfLengthMeters <= 0.) {
        return 0.;
    }
    const auto middle = scaleVector(sum, 1. / sumLength);
    // Keep the tangent parameter bounded by one even on very broad arcs.
    if (differenceLength > sumLength) {
        return riftEdgeVolumeCubicMeters(rift, radiusMeters, first, middle) +
               riftEdgeVolumeCubicMeters(rift, radiusMeters, middle, second);
    }
    const auto tangent = scaleVector(difference, 1. / differenceLength);
    const auto& [normal, strike, outward] = rift.frame.axes;
    const double middleStrike = computeDotProduct(middle, strike);
    const double middleOutward = computeDotProduct(middle, outward);
    const double tangentStrike = computeDotProduct(tangent, strike);
    const double tangentOutward = computeDotProduct(tangent, outward);
    const double sweep = middleOutward * tangentStrike - middleStrike * tangentOutward;
    if (sweep == 0.) {
        return 0.;
    }

    // Traverse both uses of a shared edge in the same order. Only the
    // signed derivative of the strike angle changes on reversal.
    const double orientation = std::copysign(1., sweep);
    const double middleMeters = radiusMeters * computeDotProduct(middle, normal);
    const double slopeMeters = orientation * radiusMeters * computeDotProduct(tangent, normal);
    const double strikeSlope = orientation * tangentStrike;
    const double outwardSlope = orientation * tangentOutward;
    const double limit = differenceLength / sumLength;
    const double width = riftHalfWidthMeters(rift);
    if (std::abs(middleMeters) - std::abs(slopeMeters) * limit >= width * std::sqrt(1. + limit * limit)) {
        return 0.;
    }

    // Two endpoints, two strike planes and at most two roots for each
    // of the three absolute transverse distances. No angular sampling.
    std::array<double, 10> cuts{-limit, limit};
    auto end = cuts.begin() + 2;
    const auto insert = [&](double parameter) {
        if (parameter > -limit && parameter < limit) {
            *end++ = parameter;
        }
    };
    const double halfAngle = std::min(rift.halfLengthMeters / radiusMeters, std::numbers::pi);
    const double sine = std::sin(halfAngle);
    const double cosine = std::cos(halfAngle);
    for (double signedSine : {-sine, sine}) {
        const double slope = strikeSlope * cosine - outwardSlope * signedSine;
        if (slope != 0.) {
            insert((middleOutward * signedSine - middleStrike * cosine) / slope);
        }
    }
    for (double distance : {width, rift.halfBaseMeters, rift.halfMouthMeters}) {
        cutTransverse(middleMeters, slopeMeters, distance, insert);
    }
    std::sort(cuts.begin(), end);

    // In Snyder's cylindrical equal-area chart (docs/credits.md), the
    // unit arc is (middle + parameter * tangent) / sqrt(1 + parameter²).
    // Green's theorem (Strang & Herman, 6.13) applies on each smooth
    // strip. End cuts have zero dy and the primitive agrees across lips.
    const auto transverse = [&](double parameter) {
        return std::fma(slopeMeters, parameter, middleMeters) / std::sqrt(1. + parameter * parameter);
    };
    const auto strikeDistanceSquared = [&](double parameter) {
        const double along = middleStrike + parameter * strikeSlope;
        const double up = middleOutward + parameter * outwardSlope;
        return along * along + up * up;
    };
    double integral = 0.;
    for (auto cut = cuts.begin() + 1; cut != end; ++cut) {
        const double lower = *(cut - 1);
        const double upper = *cut;
        const double midpoint = (lower + upper) * 0.5;
        // sin(halfAngle - |angle|) preserves short ends even when
        // cos(halfAngle) rounds to one and rejects the opposite meridian.
        if (lower == upper || std::abs(transverse(midpoint)) > width ||
            (middleOutward + midpoint * outwardSlope) * sine <=
                std::abs(middleStrike + midpoint * strikeSlope) * cosine) {
            continue;
        }
        // d atan2(strike, outward) is the projected determinant divided
        // by the squared projected length. Integrate with DLMF §3.5(v).
        integrateCoordinate(lower, upper, [&](double parameter, double weight) {
            integral += weight * sectionPrimitive(rift, transverse(parameter)) / strikeDistanceSquared(parameter);
        });
    }
    return radiusMeters * sweep * integral;
}

} // namespace derivean::world
