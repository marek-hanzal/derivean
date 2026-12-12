#include "world-voxel/fn/CapIntegral.hpp"

#include "world-grid/fn/Panel.hpp"
#include "world-voxel/fn/FacePolygonOperations.hpp"

namespace derivean::world::intersection {
namespace {

// Product residuals follow Ogita, Rump and Oishi (2005) in docs/credits.md.
// Stable evaluation of 1 - a/s - b/r. Work with local differences so a
// sub-metre offset survives beside a radius of several million metres.
double distanceRatio(const RadialCut& cut, Vector3Double offset) {
    const double change = projectAxis(offset, cut.outwardAxis);
    const double scale = cut.centerScaleMeters + change;
    if (cut.sphereMeters == 0.) {
        if (cut.planeMeters == 0.) {
            return change / scale;
        }
        return (cut.centerScaleMeters - cut.planeMeters + change) / scale;
    }
    const double radius = computeVectorLength(addVectors(cut.center, offset));
    const double radialChange = (2. * computeDotProduct(cut.center, offset) +
                                 (computeVectorLengthSquared(offset) + cut.squaredRadiusResidual)) /
                                (cut.centerRadiusMeters + radius);
    if (cut.planeMeters == 0.) {
        return (cut.centerRadiusMeters - cut.sphereMeters + radialChange) / radius;
    }
    // Evaluate ((s - a) * r - b * s) before division. Preserve the low bits of
    // both rounded operands when the two products nearly cancel.
    const double difference = cut.centerScaleMeters - cut.planeMeters;
    const double residual = (cut.centerScaleMeters - difference) - cut.planeMeters;
    const double product = cut.sphereMeters * cut.centerScaleMeters;
    const double initial = std::fma(difference, cut.centerRadiusMeters, -product) -
                           std::fma(cut.sphereMeters, cut.centerScaleMeters, -product) +
                           residual * cut.centerRadiusMeters;
    return (initial + difference * radialChange) / (radius * cut.centerScaleMeters) +
           (cut.planeMeters / cut.centerScaleMeters) * (change / scale);
}

Vector3Double midpoint(Vector3Double first, Vector3Double second) {
    return scaleVector(addVectors(first, second), 0.5);
}

// Mid-edge quadrature integrates quadratics exactly. The zero contour clips
// the triangle first. Evaluate the curved field itself at every sample.
double estimate(const RadialCut& cut, Vector3Double first, Vector3Double second, Vector3Double third) {
    FacePolygon domain{{first, second, third}, 3};
    if (cut.planeMeters != 0. || cut.sphereMeters != 0.) {
        clip(domain, [&](Vector3Double point) {
            return distanceRatio(cut, point);
        });
    }
    const auto weight = [&](Vector3Double point) {
        const double distance = distanceRatio(cut, point);
        const double ratio = cut.planeMeters == 0. && cut.sphereMeters == 0. ? distance : std::max(0., distance);
        return ratio * (1. - ratio + ratio * ratio / 3.);
    };
    return integrateFace(domain, [&](Vector3Double left, Vector3Double right, Vector3Double top) {
        return triangleArea(left, right, top) *
               (weight(midpoint(left, right)) + weight(midpoint(right, top)) + weight(midpoint(top, left))) / 3.;
    });
}

// The two quadratures can agree and still miss an entire cap between samples.
// Taylor remainder bounds the deviation from linear interpolation on this triangle.
bool possibleHiddenCut(const RadialCut& cut, Vector3Double first, Vector3Double second, Vector3Double third,
                       double tolerance) {
    if (cut.sphereMeters == 0.) {
        return false;
    }
    const auto [low, high] =
        std::minmax({distanceRatio(cut, first), distanceRatio(cut, second), distanceRatio(cut, third)});
    if ((low < 0. && high > 0.) || (cut.planeMeters == 0. && high <= 0.)) {
        return false;
    }
    const auto squaredLength = [](Vector3Double start, Vector3Double end) {
        return computeVectorLengthSquared(subtractVectors(start, end));
    };
    const double diameterSquared =
        std::max({squaredLength(first, second), squaredLength(second, third), squaredLength(third, first)});
    const double bound = cut.halfCurvatureBound * diameterSquared;
    return low <= bound && high >= -bound && bound * triangleArea(first, second, third) > tolerance;
}

double refine(const RadialCut& cut, Vector3Double first, Vector3Double second, Vector3Double third, double coarse,
              double tolerance, unsigned depth) {
    const auto left = midpoint(first, second);
    const auto right = midpoint(second, third);
    const auto top = midpoint(third, first);
    const double lowerLeft = estimate(cut, first, left, top);
    const double lowerRight = estimate(cut, left, second, right);
    const double upper = estimate(cut, top, right, third);
    const double middle = estimate(cut, left, right, top);
    const double fine = lowerLeft + lowerRight + upper + middle;
    if (std::abs(fine - coarse) <= tolerance && !possibleHiddenCut(cut, first, second, third, tolerance)) {
        return fine;
    }
    if (!depth) {
        return std::numeric_limits<double>::quiet_NaN();
    }
    const auto child = [&](Vector3Double start, Vector3Double end, Vector3Double apex, double value) {
        return refine(cut, start, end, apex, value, tolerance * 0.5, depth - 1);
    };
    return child(first, left, top, lowerLeft) + child(left, second, right, lowerRight) +
           child(top, right, third, upper) + child(left, right, top, middle);
}

} // namespace

// Divergence theorem in docs/architecture.md, Metric voxel intersections.
// Angular walls carry zero flux. The signed distance to the face is constant.
double capIntegral(const FacePolygon& polygon, const RadialCut& cut, double normalDistance, double tolerance) {
    if (normalDistance == 0.) {
        return 0.;
    }
    return normalDistance * integrateFace(polygon, [&](Vector3Double first, Vector3Double second, Vector3Double third) {
               const double coarse = estimate(cut, first, second, third);
               return refine(cut, first, second, third, coarse, tolerance / std::abs(normalDistance), 10);
           });
}

} // namespace derivean::world::intersection
