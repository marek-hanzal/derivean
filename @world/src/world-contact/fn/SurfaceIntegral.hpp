#pragma once
#include "world-contact/fn/Window.hpp"
#include "world-volume/fn/Quadrature.hpp"
#include "world-voxel/fn/CapIntegral.hpp"

#include <numeric>

namespace derivean::world::intersection {

inline SurfaceMeasure operator+(SurfaceMeasure first, SurfaceMeasure second) {
    return {first.area + second.area, addVectors(first.vector, second.vector)};
}

inline SurfaceMeasure weighted(SurfaceMeasure measure, double factor) {
    return {measure.area * factor, scaleVector(measure.vector, factor)};
}

inline Vector3Double along(Vector3Double first, Vector3Double last, double fraction) {
    return addVectors(first, scaleVector(subtractVectors(last, first), fraction));
}

// On a grazing face, subtracting nearly equal radii after taking square roots
// loses the small circular section. Sum |center + offset|² - R² with product
// and addition residuals (Ogita, Rump & Oishi, 2005). Normalize to 1 - R/r.
inline double sphereResidual(const RadialCut& cut, Vector3Double offset) {
    double sum = 0., error = 0.;
    const auto product = [&](double first, double second) {
        const double value = first * second;
        const double next = sum + value;
        error += std::fma(first, second, -value);
        error += std::abs(sum) >= std::abs(value) ? (sum - next) + value : (value - next) + sum;
        sum = next;
    };
    product(-cut.sphereMeters, cut.sphereMeters);
    for (int axis = 1; axis <= 3; ++axis) {
        const double center = projectAxis(cut.center, axis);
        const double change = projectAxis(offset, axis);
        product(center, center);
        product(2. * center, change);
        product(change, change);
    }
    return sum + error;
}

inline double levelValue(const RadialCut& cut, Vector3Double offset) {
    if (cut.planeMeters != 0.) {
        return distanceRatio(cut, offset);
    }
    const double radius = computeVectorLength(addVectors(cut.center, offset));
    return sphereResidual(cut, offset) / (radius * (radius + cut.sphereMeters));
}

// Called only on a bracketed monotone interval.
inline double crossing(const RadialCut& cut, Vector3Double first, Vector3Double last) {
    if (cut.planeMeters == 0.) {
        // Fit the chord quadratic from compensated endpoint values and |last-first|².
        // Orient it from inside to outside and use the non-cancelling root.
        double start = sphereResidual(cut, first), end = sphereResidual(cut, last);
        const bool reversed = start > 0.;
        if (reversed) {
            std::swap(start, end);
        }
        if (start == 0.) {
            return reversed ? 1. : 0.;
        }
        const double quadratic = computeVectorLengthSquared(subtractVectors(last, first));
        const double linear = (end - start) - quadratic;
        const double radical = std::sqrt(std::fma(-4. * quadratic, start, linear * linear));
        const double root = linear >= 0. ? (-2. * start) / (radical + linear) : (radical - linear) / (2. * quadratic);
        return reversed ? 1. - root : root;
    }
    double lower = 0., upper = 1.;
    const bool positive = levelValue(cut, first) > 0.;
    for (unsigned iteration = 0; iteration < 50; ++iteration) {
        const double middle = std::midpoint(lower, upper);
        if ((levelValue(cut, along(first, last, middle)) > 0.) == positive) {
            lower = middle;
        } else {
            upper = middle;
        }
    }
    return std::midpoint(lower, upper);
}

// Bound the deviation from the secant on each edge. Equal endpoint signs do not exclude two roots.
inline void edgeBreaks(std::vector<double>& breaks, const RadialCut& cut, Vector3Double first, Vector3Double last,
                       double lower, double upper) {
    const double start = levelValue(cut, first), end = levelValue(cut, last);
    const double bound = cut.halfCurvatureBound * computeVectorLengthSquared(subtractVectors(last, first));
    if (std::min(start, end) > bound || std::max(start, end) < -bound) {
        return;
    }
    if (std::abs(end - start) > 2. * bound || upper - lower < 1.e-13) {
        if ((start > 0.) != (end > 0.)) {
            breaks.push_back(std::lerp(lower, upper, crossing(cut, first, last)));
        }
        return;
    }
    const auto middle = along(first, last, 0.5);
    const double halfway = std::midpoint(lower, upper);
    edgeBreaks(breaks, cut, first, middle, lower, halfway);
    edgeBreaks(breaks, cut, middle, last, halfway, upper);
}

inline SurfaceMeasure integrateStrip(const auto& function, double lower, double upper) {
    SurfaceMeasure sum;
    integrateSegment(std::midpoint(lower, upper), (upper - lower) * 0.5, [&](double position, double weight) {
        sum = sum + weighted(function(position), weight);
    });
    return sum;
}

inline SurfaceMeasure adaptiveStrip(const auto& function, double lower, double upper, SurfaceMeasure previous,
                                    double tolerance, unsigned depth) {
    const double middle = std::midpoint(lower, upper);
    const auto left = integrateStrip(function, lower, middle);
    const auto right = integrateStrip(function, middle, upper);
    const auto sum = left + right;
    if (std::abs(previous.area - sum.area) <= tolerance &&
        computeVectorLength(subtractVectors(previous.vector, sum.vector)) <= tolerance) {
        return sum;
    }
    if (!depth) {
        return {std::numeric_limits<double>::quiet_NaN(), {}};
    }
    return adaptiveStrip(function, lower, middle, left, tolerance * 0.5, depth - 1) +
           adaptiveStrip(function, middle, upper, right, tolerance * 0.5, depth - 1);
}

// Height-function reduction following Saye (2015), adapted to triangles, see docs/credits.md.
// The base is oriented towards the selected side of the cap. Each parallel chord has at most one crossing.
inline SurfaceMeasure stripIntegral(const RadialCut& cut, Vector3Double first, Vector3Double last, Vector3Double top,
                                    bool complete, double tolerance, const auto& integrand, double side) {
    std::vector<double> breaks{0., 1.};
    if (!complete) {
        edgeBreaks(breaks, cut, first, top, 0., 1.);
        edgeBreaks(breaks, cut, last, top, 0., 1.);
        std::ranges::sort(breaks);
    }
    const auto strip = [&](double height) {
        const auto start = along(first, top, height);
        const auto end = along(last, top, height);
        if (!complete && side * levelValue(cut, end) <= 0.) {
            return SurfaceMeasure{};
        }
        const double lower = complete || side * levelValue(cut, start) >= 0. ? 0. : crossing(cut, start, end);
        const auto chord = integrateStrip(
            [&](double position) {
                return integrand(along(start, end, position));
            },
            lower, 1.);
        return weighted(chord, 1. - height);
    };
    SurfaceMeasure sum;
    for (std::size_t index = 1; index < breaks.size(); ++index) {
        const double lower = breaks[index - 1], upper = breaks[index];
        if (upper > lower) {
            sum = sum + adaptiveStrip(strip, lower, upper, integrateStrip(strip, lower, upper), tolerance, 12);
        }
    }
    return sum;
}

inline SurfaceMeasure integrateTriangle(const RadialCut& cut, std::array<Vector3Double, 3> points, double tolerance,
                                        unsigned depth, const auto& integrand, double side) {
    const double area = triangleArea(points[0], points[1], points[2]);
    if (area <= tolerance) {
        return {};
    }
    std::ranges::sort(points, {}, [&](Vector3Double point) {
        return side * levelValue(cut, point);
    });
    const auto& [first, top, last] = points;
    const auto squared = [](auto left, auto right) {
        return computeVectorLengthSquared(subtractVectors(left, right));
    };
    const double bound =
        cut.halfCurvatureBound * std::max({squared(first, top), squared(top, last), squared(last, first)});
    const double low = side * levelValue(cut, first), high = side * levelValue(cut, last);
    if (high < -bound || (side > 0. && cut.planeMeters == 0. && high <= 0.)) {
        return {};
    }
    // The Hessian bounds the change of directional derivative over the whole triangle.
    if (low > bound || high - low > 2. * bound) {
        return weighted(stripIntegral(cut, first, last, top, low > bound, tolerance / (2. * area), integrand, side),
                        2. * area);
    }
    if (!depth) {
        return {std::numeric_limits<double>::quiet_NaN(), {}};
    }
    const auto bottom = along(first, last, 0.5), left = along(first, top, 0.5), right = along(top, last, 0.5);
    const auto child = [&](auto start, auto end, auto apex) {
        return integrateTriangle(cut, {start, end, apex}, tolerance, depth - 1, integrand, side);
    };
    return child(first, bottom, left) + child(bottom, last, right) + child(left, right, top) +
           child(bottom, right, left);
}

inline SurfaceMeasure integrateCapSide(const FacePolygon& face, const RadialCut& cut, double edge,
                                       const auto& integrand, double side = 1.) {
    SurfaceMeasure sum;
    for (std::size_t index = 2; index < face.count; ++index) {
        sum = sum + integrateTriangle(cut, {vertexAt(face, 0), vertexAt(face, index - 1), vertexAt(face, index)},
                                      1.e-13 * edge * edge, 24, integrand, side);
    }
    return sum;
}

} // namespace derivean::world::intersection
