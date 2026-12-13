#include "world-terrain-balance/fn/RiftTransfer.hpp"

#include "world-terrain-balance/fn/RiftTipIntervals.hpp"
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

// Near a chart pole the denominator of d atan2 can change on a much
// shorter scale than the arc. Its square root is a projected length
// with slope at most one. Bound the span to 1/6 of that local scale,
// as in the six-point rule in world-volume/fn/Quadrature.hpp.
void integrateArc(double lower, double upper, const auto& projectedSquared, const auto& integrand) noexcept {
    const double span = upper - lower;
    const double middle = lower + 0.5 * span;
    if (36. * span * span > projectedSquared(middle) && lower < middle && middle < upper) {
        integrateArc(lower, middle, projectedSquared, integrand);
        integrateArc(middle, upper, projectedSquared, integrand);
    } else {
        integrateSegment(middle, 0.5 * span, integrand);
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

    // Two endpoints, up to four strike planes, the centreline and
    // two roots per absolute distance for the full-width profile.
    std::array<double, 13> cuts{-limit, limit};
    auto end = cuts.begin() + 2;
    const auto insert = [&](double parameter) {
        if (parameter > -limit && parameter < limit) {
            *end++ = parameter;
        }
    };
    const auto cutStrike = [&](double sine, double cosine) {
        for (double signedSine : {-sine, sine}) {
            const double slope = strikeSlope * cosine - outwardSlope * signedSine;
            if (slope != 0.) {
                insert((middleOutward * signedSine - middleStrike * cosine) / slope);
            }
        }
    };
    const double halfAngle = std::min(rift.halfLengthMeters / radiusMeters, std::numbers::pi);
    const double sine = std::sin(halfAngle);
    const double cosine = std::cos(halfAngle);
    cutStrike(sine, cosine);
    if (rift.tipLengthMeters > 0.) {
        const double shoulder = (rift.halfLengthMeters - rift.tipLengthMeters) / radiusMeters;
        cutStrike(std::sin(shoulder), std::cos(shoulder));
        cutTransverse(middleMeters, slopeMeters, 0., insert);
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
    const auto alongMeters = [&](double parameter) {
        return radiusMeters * std::atan2(std::fma(strikeSlope, parameter, middleStrike),
                                         std::fma(outwardSlope, parameter, middleOutward));
    };
    const auto scale = [&](double parameter) {
        return riftSectionScale(rift, alongMeters(parameter));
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
        const bool tapered = rift.tipLengthMeters > 0. && scale(midpoint) < 1.;
        const auto integrate = [&](double start, double finish) {
            integrateArc(start, finish, strikeDistanceSquared, [&](double parameter, double weight) {
                const double factor = tapered ? scale(parameter) : 1.;
                if (factor > 0.) {
                    // The column scales by k and its transverse measure
                    // by another k. The complete section still sums to zero.
                    const double area = factor * factor * sectionPrimitive(rift, transverse(parameter) / factor);
                    integral += weight * area / strikeDistanceSquared(parameter);
                }
            });
        };
        if (!tapered) {
            integrate(lower, upper);
            continue;
        }
        // With t increasing in strike, multiply d(|x|-distance*k)/dt
        // by T times the squared projected length to avoid dividing by
        // a short tip or the sweep of a nearly meridional edge.
        const double signedLength = std::copysign(rift.tipLengthMeters, transverse(midpoint));
        const double signedSweep = std::copysign(radiusMeters * sweep, alongMeters(midpoint));
        const auto derivative = [&](double parameter, double distance) {
            const double squared = 1. + parameter * parameter;
            const double gradient = std::fma(-middleMeters, parameter, slopeMeters) / (squared * std::sqrt(squared));
            return signedLength * gradient * strikeDistanceSquared(parameter) + distance * signedSweep;
        };
        rift::forEachTipInterval(rift, lower, upper, transverse, scale, derivative, integrate);
    }
    return radiusMeters * sweep * integral;
}

} // namespace derivean::world
