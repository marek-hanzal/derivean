#include "ShapeDetail.hpp"
#include "ShapeDetailAssertions.hpp"
#include "ShapeDetailSphereBoundary.hpp"

#include "material-geometry/schema/SpaceBox.hpp"
#include "matter-query/fn/ReadMatter.hpp"
#include "matter-section/fn/ReadExactSection.hpp"
#include "matter/fn/MaterialFields.hpp"
#include "matter/fn/MaterialTotals.hpp"
#include "matter/schema/CompensatedSum.hpp"
#include "surface-height/fn/SurfaceHeight.hpp"
#include "world-vector/fn/Vector3DoubleOperations.hpp"
#include <array>
#include <chrono>
#include <cmath>
#include <cstddef>
#include <cstdio>
#include <format>
#include <numbers>
#include <numeric>

namespace derivean::engine::test::spatialAccuracy {
namespace {
using Clock = std::chrono::steady_clock;
constexpr double sphereRadiusMeters = 1;
constexpr double queryLimitMeters = 1.25;
constexpr double geometryBudgetMeters = 0.005;
constexpr double capStartMeters = 0.75;
// Absolute arithmetic allowances for these intersections at the metre scale, separate from the shape budget.
constexpr double integrationTolerance = 2e-12;
constexpr double radialReadToleranceMeters = 1e-12;

struct SurfaceSlice {
    double capCubicMeters;
    double sectionSquareMeters;
};

// A boundary-only reference. Clip each exterior triangle to x >= cut using its edges. Closing the cap with
// the cut plane contributes zero signed tetrahedral volume when the reference apex is on that plane.
// The retained cut edges run opposite to the closing face (normal -X), hence give positive YZ polygon area.
SurfaceSlice sliceSphereBoundary(const ShapeDetailSphereBoundary& boundary, double cutMeters) {
    world::CompensatedSum volume;
    world::CompensatedSum area;
    const world::Vector3Double apex{cutMeters, 0, 0};
    for (const auto& face : boundary.faces) {
        std::array<world::Vector3Double, 4> polygon;
        std::size_t count = 0;
        for (std::size_t vertex = 0; vertex < face.size(); ++vertex) {
            const auto first = face[vertex];
            const auto second = face[(vertex + 1) % face.size()];
            if (first.coordinateX >= cutMeters) {
                polygon[count++] = first;
            }
            if ((first.coordinateX < cutMeters && cutMeters < second.coordinateX) ||
                (second.coordinateX < cutMeters && cutMeters < first.coordinateX)) {
                const double fraction = (cutMeters - first.coordinateX) / (second.coordinateX - first.coordinateX);
                polygon[count++] = {cutMeters, std::lerp(first.coordinateY, second.coordinateY, fraction),
                                    std::lerp(first.coordinateZ, second.coordinateZ, fraction)};
            }
        }
        for (std::size_t vertex = 2; vertex < count; ++vertex) {
            const auto normal = world::computeCrossProduct(world::subtractVectors(polygon[vertex - 1], apex),
                                                           world::subtractVectors(polygon[vertex], apex));
            accumulate(volume, world::computeDotProduct(world::subtractVectors(polygon.front(), apex), normal) / 6);
        }
        for (std::size_t edge = 0; edge < count; ++edge) {
            const auto first = polygon[edge];
            const auto second = polygon[(edge + 1) % count];
            if (first.coordinateX == cutMeters && second.coordinateX == cutMeters) {
                accumulate(area, (first.coordinateY * second.coordinateZ - second.coordinateY * first.coordinateZ) / 2);
            }
        }
    }
    return {combined(volume), combined(area)};
}

// The full sphere volume is also Archimedes, On the Sphere and the Cylinder I.34 (docs/credits.md).
constexpr double sphereVolume(double radiusMeters) {
    return 4 * std::numbers::pi * radiusMeters * radiusMeters * radiusMeters / 3;
}

constexpr double sphereCap(double radiusMeters) {
    // The integral of pi * (radius^2 - x^2) from the cut to the pole.
    const double heightMeters = radiusMeters - capStartMeters;
    return std::numbers::pi * heightMeters * heightMeters * (radiusMeters - heightMeters / 3);
}

constexpr double sphereSection(double radiusMeters, double cutMeters) {
    return std::numbers::pi * (radiusMeters * radiusMeters - cutMeters * cutMeters);
}

void checkSphereVolumes(const world::MatterView& view, const ShapeDetailSphereBoundary& boundary) {
    const auto whole = shapeReading(world::readVolume(view, view->layout.coverage), "whole sphere volume");
    const world::SpaceBox capBox{{capStartMeters, -queryLimitMeters, -queryLimitMeters},
                                 view->layout.coverage.upperMeters};
    const auto cap = shapeReading(world::readVolume(view, capBox), "sphere cap volume x >= 0.75 m");
    requireShapeCondition(whole.fields == view->fields && cap.fields == view->fields, "sphere volume source identity");
    const double wholeMesh = sliceSphereBoundary(boundary, -queryLimitMeters).capCubicMeters;
    const double capMesh = sliceSphereBoundary(boundary, capStartMeters).capCubicMeters;
    requireShapeNear(whole.occupiedCubicMeters, wholeMesh, integrationTolerance, "sphere fixed-geometry volume", "m^3");
    requireShapeNear(cap.occupiedCubicMeters, capMesh, integrationTolerance, "sphere fixed-geometry cap", "m^3");
    requireShapeNear(world::totalMassKilograms(whole), wholeMesh, integrationTolerance,
                     "whole unit-density sphere mass", "kg");
    requireShapeNear(world::totalMassKilograms(cap), capMesh, integrationTolerance, "unit-density sphere cap mass",
                     "kg");
    requireShapeBetween(wholeMesh, sphereVolume(shapeDetailInnerRadiusMeters),
                        sphereVolume(shapeDetailOuterRadiusMeters), "faceted volume in certified ball envelope", "m^3");
    requireShapeBetween(capMesh, sphereCap(shapeDetailInnerRadiusMeters), sphereCap(shapeDetailOuterRadiusMeters),
                        "faceted cap in certified ball envelope", "m^3");
    std::printf("S09d sphere volume %.12f m^3 (shape error %+.12f, integration error %+.3g); "
                "cap x >= %.2f m %.12f m^3 (shape error %+.12f, integration error %+.3g)\n",
                whole.occupiedCubicMeters, wholeMesh - sphereVolume(sphereRadiusMeters),
                whole.occupiedCubicMeters - wholeMesh, capStartMeters, cap.occupiedCubicMeters,
                capMesh - sphereCap(sphereRadiusMeters), cap.occupiedCubicMeters - capMesh);
}

void checkSphereSections(const world::MatterView& view, const ShapeDetailSphereBoundary& boundary) {
    for (const double cutMeters : {0.2, 0.6}) {
        const auto description = std::format("sphere section x = {:.2f} m", cutMeters);
        const world::SectionPlane plane{{cutMeters, -queryLimitMeters, -queryLimitMeters},
                                        {0, 2 * queryLimitMeters, 0},
                                        {0, 0, 2 * queryLimitMeters}};
        const auto section = shapeReading(world::readExactSection(view, plane), description);
        requireShapeCondition(section.fields == view->fields, "sphere section source identity");
        world::CompensatedSum total;
        for (const auto& patch : section.patches) {
            accumulate(total, patch.areaSquareMeters);
        }
        const double measuredArea = combined(total);
        const double meshArea = sliceSphereBoundary(boundary, cutMeters).sectionSquareMeters;
        requireShapeNear(measuredArea, meshArea, integrationTolerance, description, "m^2");
        requireShapeBetween(meshArea, sphereSection(shapeDetailInnerRadiusMeters, cutMeters),
                            sphereSection(shapeDetailOuterRadiusMeters, cutMeters), description, "m^2");
        std::printf("S09d %s area %.12f m^2 (shape error %+.12f, integration error %+.3g)\n", description.c_str(),
                    measuredArea, meshArea - sphereSection(sphereRadiusMeters, cutMeters), measuredArea - meshArea);
    }
}

void checkSphereOutline(const world::MatterView& view, const ShapeDetailSphereBoundary& boundary) {
    const auto direction = boundary.nearestPlaneUnitNormal;
    const auto ray = shapeReading(world::readSurfaceRay(view, {}, direction), "sphere ray along nearest face normal");
    requireShapeCondition(ray.fields == view->fields && ray.crossings.size() == 1 && !ray.crossings.front().entering,
                          "sphere ray from common apex must have exactly one exit");
    const double radiusMeters = ray.crossings.front().distanceMeters;
    requireShapeNear(radiusMeters, boundary.nearestPlaneMeters, radialReadToleranceMeters,
                     "nearest face plane distance witnessed by production ray", "m");
    for (unsigned sampleCount : {8U, 22U}) {
        double lower = 0;
        double upper = queryLimitMeters;
        for (unsigned sample = 0; sample < sampleCount; ++sample) {
            const double radius = std::midpoint(lower, upper);
            const auto position = world::scaleVector(direction, radius);
            const auto point =
                shapeReading(world::readPosition(view, position), "sphere point along nearest face normal");
            requireShapeCondition(point.fields == view->fields, "sphere point source identity");
            (point.material ? lower : upper) = radius;
        }
        const double radiusEstimate = std::midpoint(lower, upper);
        const double samplingError = radiusEstimate - radiusMeters;
        const double halfWidth = (upper - lower) / 2;
        requireShapeNear(radiusEstimate, radiusMeters, halfWidth + radialReadToleranceMeters,
                         "sphere radius from point sampling at fixed geometry", "m");
        std::printf("S09d sphere outline %u point reads %.12f m (sampling error %+.12f m, half bracket %.12f m); "
                    "ray %.12f m (shape error %+.12f m)\n",
                    sampleCount, radiusEstimate, samplingError, halfWidth, radiusMeters,
                    radiusMeters - sphereRadiusMeters);
    }
}
} // namespace

void checkShapeDetailSphere() {
    static_assert(sphereRadiusMeters - shapeDetailInnerRadiusMeters <= geometryBudgetMeters);
    static_assert(shapeDetailOuterRadiusMeters - sphereRadiusMeters <= geometryBudgetMeters);
    const auto start = Clock::now();
    const auto view = makeShapeDetailSphere();
    const auto committed = Clock::now();
    const auto boundary = certifyShapeDetailSphere(view);
    const auto certified = Clock::now();
    checkSphereVolumes(view, boundary);
    checkSphereSections(view, boundary);
    checkSphereOutline(view, boundary);
    const auto finished = Clock::now();
    const auto milliseconds = [](auto elapsed) {
        return std::chrono::duration<double, std::milli>(elapsed).count();
    };
    std::printf("S09d sphere %zu faces, radial certificate [%.15g, %.16g] m (max error <= %.3f mm), "
                "nearest plane %.12f m, farthest vertex %.12f m; %zu field/%zu index bytes; "
                "commit %.3f ms, certificate %.3f ms, queries %.3f ms\n",
                boundary.faces.size(), shapeDetailInnerRadiusMeters, shapeDetailOuterRadiusMeters,
                1000 * (sphereRadiusMeters - shapeDetailInnerRadiusMeters), boundary.nearestPlaneMeters,
                boundary.farthestVertexMeters, world::materialStorageBytes(*view->fields),
                world::indexStorageBytes(*view), milliseconds(committed - start), milliseconds(certified - committed),
                milliseconds(finished - certified));
}
} // namespace derivean::engine::test::spatialAccuracy
