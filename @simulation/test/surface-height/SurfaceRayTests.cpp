#include "SimulationTestSupport.hpp"
#include "matter/ControlVolumes.hpp"
#include "surface-height/fn/SurfaceHeight.hpp"
#include <limits>
#include <numbers>

namespace derivean::simulation::test {
namespace {
using namespace world;

void checkOverhang(int& failures) {
    auto layers = separatedLayers();
    for (std::size_t point = 6; point < layers.size(); ++point) {
        layers[point].components = {{7, 375}};
    }
    const auto view = makeMatterView(layers, 1, controlLayout).value();
    const auto reference = measureSurfaceReference(view).value();
    requireSimulationNear(failures, "upper layer is three times as massive", reference.centerOfMassMeters.coordinateZ,
                          0.6875, 1e-14, "m");
    requireSimulationNear(failures, "two quarter cubes", reference.radiusMeters, std::cbrt(3 / (8 * std::numbers::pi)),
                          1e-14, "m");
    const auto ray = readSurfaceRay(view, {0.5, 0.5, 2}, {0, 0, -3}).value();
    requireSimulationCondition(failures, ray.fields == view->fields && ray.crossings.size() == 4,
                               "both exposed sides of both layers survive");
    constexpr std::array heights{1., 0.75, 0.25, 0.};
    for (std::size_t index = 0; index < heights.size(); ++index) {
        const auto& crossing = ray.crossings.at(index);
        requireSimulationCondition(failures,
                                   crossing.entering == (index % 2 == 0) &&
                                       crossing.positionMeters == Vector3Double{0.5, 0.5, heights[index]} &&
                                       crossing.distanceMeters == 2 - heights[index] &&
                                       pointComponents(*ray.fields, crossing.point).front().component ==
                                           (index < 2 ? 7 : 0),
                                   "exposed side carries its own component, position, metric distance and orientation");
    }
    requireSimulationCondition(failures, !readPosition(view, ray.crossings.front().positionMeters).value().material,
                               "S01 fixed position at the upper face is vacuum");
    requireSimulationCondition(failures, !readRadialDepth(view, reference, {0.5, 0.5, 1}).value(),
                               "an excluded upper face has no fixed-position depth despite the ray hit");
    const Vector3Double underside{0.5, 0.5, 0.75};
    const auto entry = readSurfaceRay(view, underside, {0, 0, 1}).value();
    requireSimulationCondition(failures,
                               entry.crossings.size() == 2 && entry.crossings.front().entering &&
                                   entry.crossings.front().distanceMeters == 0 &&
                                   entry.crossings.back().distanceMeters == 0.25 &&
                                   readRadialDepth(view, reference, underside).value().value() == 0,
                               "an S01-owned entry at the origin has zero depth despite 0.25 m of matter outward");
    const Vector3Double bottom{0.5, 0.5, 0};
    const auto exit = readSurfaceRay(view, bottom, {0, 0, -1}).value();
    requireSimulationCondition(failures,
                               exit.crossings.size() == 1 && !exit.crossings.front().entering &&
                                   exit.crossings.front().distanceMeters == 0 &&
                                   readRadialDepth(view, reference, bottom).value().value() == 0,
                               "an S01-owned exit at the origin has zero depth with vacuum immediately outward");
    requireSimulationCondition(failures, !readRadialDepth(view, reference, {0.5, 0.5, 0.5}).value(),
                               "gap has no depth");
    requireSimulationNear(failures, "depth to the upper face of the overhang",
                          readRadialDepth(view, reference, {0.5, 0.5, 0.8125}).value().value(), 0.1875, 1e-14, "m");
    for (std::size_t point = 0; point < 6; ++point) {
        layers[point].components = {{0, 15 * 375}};
    }
    const auto other = makeMatterView(layers, 1, controlLayout).value();
    const auto shifted = measureSurfaceReference(other).value();
    requireSimulationNear(failures, "outward depth ends at first gap under the overhang",
                          readRadialDepth(other, shifted, {0.5, 0.5, 0.2}).value().value(), 0.05, 1e-14, "m");
    requireSimulationCondition(failures, shifted.radiusMeters == reference.radiusMeters,
                               "changing mass alone leaves the occupied volume unchanged");
    requireSimulationCondition(failures, !readRadialDepth(other, reference, {0.5, 0.5, 0.5}),
                               "matching revision number cannot identify another inventory");
}

void checkNarrowGap(int& failures) {
    constexpr double base = 6371000;
    auto layers = separatedLayers(true);
    for (std::size_t point = 0; point < layers.size(); ++point) {
        for (auto& vertex : layers[point].extent.cornersMeters) {
            vertex.coordinateZ += base;
            if (point >= 6 && vertex.coordinateZ == base + 0.5) {
                vertex.coordinateZ = std::nextafter(vertex.coordinateZ, base + 1);
            }
        }
    }
    auto layout = controlLayout;
    layout.coverage = planetBox(layout.coverage, {0, 0, base});
    const auto view = makeMatterView(layers, 1, layout).value();
    const auto ray = readSurfaceRay(view, {0.5, 0.5, 1e20}, {0, 0, -1}).value();
    requireSimulationCondition(
        failures,
        ray.crossings.size() == 4 && ray.crossings[1].distanceMeters == ray.crossings[2].distanceMeters &&
            ray.crossings[1].positionMeters.coordinateZ == std::nextafter(base + 0.5, base + 1) &&
            ray.crossings[2].positionMeters.coordinateZ == base + 0.5,
        "one-spacing gap at planetary radius survives identical rounded distances");
}

void checkContacts(int& failures) {
    auto points = separatedLayers(true);
    for (int permutation = 0; permutation < 2; ++permutation) {
        const auto view = makeMatterView(points, 7, controlLayout).value();
        for (const Vector3Double direction : {Vector3Double{1, 1, 1}, {1, 1, 0}, {0, 0, 1}}) {
            for (double offset : {std::nextafter(0.5, 0.), 0.5, std::nextafter(0.5, 1.)}) {
                const Vector3Double position{0.5, offset, 0.5};
                const auto ray = readSurfaceRay(view, position, direction).value();
                requireSimulationCondition(failures, ray.crossings.size() == 1 && !ray.crossings.front().entering,
                                           "shared face, diagonal or corner creates no internal surface");
                requireSimulationNear(failures, "center through edge or corner", ray.crossings.at(0).distanceMeters,
                                      0.5 * computeVectorLength(direction), 1e-14, "m");
            }
        }
        const auto diagonal = readSurfaceRay(view, {-1, -1, -1}, {1, 1, 1}).value();
        requireSimulationCondition(failures,
                                   diagonal.crossings.size() == 2 &&
                                       diagonal.crossings.front().positionMeters == Vector3Double{} &&
                                       diagonal.crossings.back().positionMeters == Vector3Double{1, 1, 1},
                                   "exact cube corners belong to a single continuous run");
        const auto edge = readSurfaceRay(view, {0, 0, 0}, {0, 0, 1}).value();
        requireSimulationCondition(failures,
                                   edge.crossings.size() == 2 && edge.crossings.front().distanceMeters == 0 &&
                                       edge.crossings.front().point ==
                                           readPosition(view, {0, 0, 0.125}).value().material.value().point,
                                   "parallel shared planes use S01's positive-side tie break");
        requireSimulationCondition(failures,
                                   readSurfaceRay(view, {1, 1, 0}, {0, 0, 1}).value().crossings.empty() &&
                                       readSurfaceRay(view, {-1, 1, 0.5}, {1, -1, 0}).value().crossings.empty(),
                                   "excluded edge and isolated tangent point create no occupied interval");
        const auto exit = readSurfaceRay(view, {1, 1, 1}, {1, 1, 1}).value();
        requireSimulationCondition(failures,
                                   exit.crossings.size() == 1 && !exit.crossings.front().entering &&
                                       exit.crossings.front().distanceMeters == 0,
                                   "starting on the far corner keeps its exit at distance zero");
        std::ranges::reverse(points);
    }
}

void checkRounding(int& failures) {
    auto points = separatedLayers(true);
    for (auto& point : points) {
        for (auto& vertex : point.extent.cornersMeters) {
            vertex.coordinateX += 1;
        }
    }
    const auto view = makeMatterView(points, 1, controlLayout).value();
    const auto entry = [&](double start, double rise) {
        const auto ray = readSurfaceRay(view, {0, start, 0.25}, {2, rise, 0}).value();
        return ray.crossings.at(0).positionMeters.coordinateY;
    };
    // At X = 1 m the exact displacement is half the rise. The even neighbour lies on either side.
    constexpr double spacing = 0x1p-53;
    requireSimulationCondition(failures,
                               entry(0.5, spacing) == 0.5 && entry(0.5 + spacing, spacing) == 0.5 + 2 * spacing,
                               "round exact midpoint to even in both directions");
    constexpr double smallest = std::numeric_limits<double>::denorm_min();
    requireSimulationCondition(failures, entry(0, smallest) == 0 && entry(0, 3 * smallest) == 2 * smallest,
                               "subnormal coordinates retain the smallest binary64 spacing");
    const auto tiny = readSurfaceRay(view, {0, 0.25, 0.25}, {smallest, 0, 0}).value();
    const auto huge = readSurfaceRay(view, {0, 0.25, 0.25}, {std::numeric_limits<double>::max(), 0, 0}).value();
    requireSimulationCondition(failures, tiny.crossings.size() == 2 && tiny.crossings == huge.crossings,
                               "ray parameters may overflow or underflow while both metric endpoints are exact");
}

void checkInvalidQueries(int& failures) {
    const auto empty = makeMatterView({}, 1, controlLayout).value();
    const auto infinity = std::numeric_limits<double>::infinity();
    requireSimulationCondition(failures, !measureSurfaceReference({}) && !measureSurfaceReference(empty),
                               "no measurement without mass");
    requireSimulationCondition(failures,
                               !readSurfaceRay({}, {}, {1, 0, 0}) && !readSurfaceRay(empty, {}, {}) &&
                                   !readSurfaceRay(empty, {0, infinity, 0}, {1, 0, 0}) &&
                                   !readSurfaceRay(empty, {}, {0, 0, infinity}),
                               "reject absent state, nonfinite position or invalid direction");
    requireSimulationCondition(failures, readSurfaceRay(empty, {}, {1, 0, 0}).value().crossings.empty(),
                               "explicit empty inventory has no crossings");
}
} // namespace

int runSurfaceRayTests() {
    int failures = 0;
    checkInvalidQueries(failures);
    checkOverhang(failures);
    checkRounding(failures);
    checkNarrowGap(failures);
    checkContacts(failures);
    return failures;
}
} // namespace derivean::simulation::test
