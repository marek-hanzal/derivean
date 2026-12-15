#include "TerrainControls.hpp"
#include "camera/fn/FlightProjection.hpp"
#include "surface-height/fn/SurfaceHeight.hpp"
#include "terrain-detail/fn/SelectDetail.hpp"
#include <algorithm>
#include <cmath>
#include <limits>
#include <numbers>
#include <numeric>

namespace derivean::engine::test::terrainChecks {
double triangleDistance(const terrainDetail::Triangle& triangle, Vector3Double eye, Vector3Double direction) {
    constexpr double miss = std::numeric_limits<double>::infinity();
    const auto& corners = triangle.cornersMeters;
    const auto cosine = world::computeDotProduct(direction, triangle.outward);
    if (cosine == 0) {
        return miss;
    }
    const auto distance = world::computeDotProduct(world::subtractVectors(corners[0], eye), triangle.outward) / cosine;
    const auto point = world::addVectors(eye, world::scaleVector(direction, distance));
    auto before = corners.back();
    for (const auto after : corners) {
        const auto edge = world::subtractVectors(after, before);
        const auto offset = world::subtractVectors(point, before);
        if (world::computeDotProduct(world::computeCrossProduct(edge, offset), triangle.outward) < 0) {
            return miss;
        }
        before = after;
    }
    return distance;
}

double selectedHit(const Coverage& coverage, const terrainDetail::Selection& selection, Vector3Double eye,
                   Vector3Double direction) {
    double nearest = std::numeric_limits<double>::infinity();
    for (const auto index : selection.visibleRegions) {
        for (const auto& triangle : coverage.regions[index]->triangles) {
            const auto distance = triangleDistance(triangle, eye, direction);
            if (distance > 0) {
                nearest = std::min(distance, nearest);
            }
        }
    }
    return nearest;
}

double firstSurface(const Coverage& coverage, Vector3Double eye, Vector3Double direction) {
    const auto physical = checked(world::readSurfaceRay(coverage.source.matter, eye, direction));
    return physical.crossings.empty() ? std::numeric_limits<double>::infinity()
                                      : physical.crossings.front().distanceMeters;
}

namespace {
void checkFootprint(const Coverage& coverage, const camera::FlightView& view) {
    const auto selection = checked(terrainDetail::selectDetail(coverage, view));
    require(selection.surfaceTiles.empty(), "mountain view expanded subpixel voxels");
    double maximumError = 0;
    for (const double horizontal : {-4000., 0., 4000.}) {
        for (const double vertical : {-4000., 0., 4000.}) {
            const auto offset =
                world::addVectors(world::scaleVector(view.right, horizontal), world::scaleVector(view.up, vertical));
            const auto travel = world::addVectors(world::scaleVector(view.forward, 8192.), offset);
            const auto projection = camera::clipPosition(view, world::addVectors(view.eyeMeters, travel));
            require(projection && std::abs(projection->coordinateX) < 1 && std::abs(projection->coordinateY) < 1,
                    "8 km square outside visible viewport");
            const auto direction = world::normalizeVector(travel);
            const auto expected = firstSurface(coverage, view.eyeMeters, direction);
            const auto actual = selectedHit(coverage, selection, view.eyeMeters, direction);
            // The test square is in the interior of a single convex outer patch. Non-grazing
            // rays amplify rounding by < 2. Allow 64 spacings at the 2^23 m coordinate scale.
            compare(expected, world::computeVectorLength(travel), "S01 footprint range [m]", std::ldexp(64., -29));
            compare(actual, expected, "terrain footprint range [m]", std::ldexp(64., -29));
            maximumError = std::max(maximumError, std::abs(actual - expected));
        }
    }
    std::printf("8 km square | 8192 m | max S01 distance error %.12g m\n", maximumError);
}
} // namespace

void checkPlanetVisibility(const Coverage& coverage, Vector3Double center, Vector3Double right, Vector3Double normal) {
    const auto eye = world::addVectors(center, world::scaleVector(normal, 8192.));
    const auto project = [&](double pitch) {
        return checked(camera::projectFlight({eye, right, normal, pitch}, coverage.source.revision, {0, 0, 1440, 900}));
    };
    checkFootprint(coverage, project(-std::numbers::pi / 2));
    const auto view = project(0);
    const auto selection = checked(terrainDetail::selectDetail(coverage, view));
    const auto ray = [&](double vertical) {
        return checked(camera::cameraRay(view, 0.5, vertical)).direction;
    };
    const auto edge = [&](auto distance) {
        double low = 0, high = 1;
        require(!std::isfinite(distance(ray(low))) && std::isfinite(distance(ray(high))), "horizon not in frame");
        for (unsigned iteration = 0; iteration < 32; ++iteration) {
            const double middle = std::midpoint(low, high);
            if (std::isfinite(distance(ray(middle)))) {
                high = middle;
            } else {
                low = middle;
            }
        }
        return high * view.viewport.heightPixels;
    };
    const auto expected = edge([&](auto direction) {
        return firstSurface(coverage, eye, direction);
    });
    const auto actual = edge([&](auto direction) {
        return selectedHit(coverage, selection, eye, direction);
    });
    const auto distance = firstSurface(coverage, eye, ray((expected + 0.5) / view.viewport.heightPixels));
    require(distance > 8000 && std::isfinite(distance), "horizon did not extend beyond the reference square");
    compare(actual, expected, "horizon [px]", std::ldexp(2. * view.viewport.heightPixels, -32));
    std::printf("seeded horizon | S01 %.9f px | error %.12g px | range half a pixel below %.3f m\n", expected,
                actual - expected, distance);
}
} // namespace derivean::engine::test::terrainChecks
