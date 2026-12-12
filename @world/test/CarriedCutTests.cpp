#include "SimulationTestSupport.hpp"
#include "world-contact/fn/Window.hpp"
#include "world-cut/fn/CarriedCut.hpp"
#include "world-grid/fn/Panel.hpp"

namespace derivean::simulation::test {
namespace {

using namespace world;
using namespace world::intersection;

constexpr std::array axes{Vector3Double{1, 0, 0}, Vector3Double{0, 1, 0}, Vector3Double{0, 0, 1}};

ContactWindow cubeWindow(double edge) {
    ContactWindow window;
    for (auto axis : axes) {
        for (double side : {-1., 1.}) {
            window.planes.push_back({scaleVector(axis, side), edge * 0.5});
        }
    }
    return window;
}

// Circular slices at depth d from the cap tip have squared radius 2 R d - d².
// Choose a cap whose base disk lies strictly inside the cube's bottom face.
void checkCap(int& failures, double radius, double height) {
    const MetricCube cube{{0., 0., radius + 1. - height}, axes, 2.};
    const auto inside = sphericalCut(cube, radius, true);
    auto outside = inside;
    outside.inside = false;
    auto window = cubeWindow(cube.edgeMeters);
    window.cuts = {inside};
    const auto area = carriedArea(window, cube, inside);
    const double base = std::numbers::pi * height * (2. * radius - height);
    const double volume = std::numbers::pi * height * height * (radius - height / 3.);
    requireSimulationNear(failures, "Spherical cap area", area.area, 2. * std::numbers::pi * radius * height, 1.e-10,
                          "m²");
    requireSimulationNear(failures, "Integrated cap normal", area.vector.coordinateZ, base, 1.e-10, "m²");
    requireSimulationNear(failures, "Disk at cap base", planeArea(window, cube, {{0., 0., -1.}, 1.}).area, base, 1.e-10,
                          "m²");
    requireSimulationNear(failures, "Carried cap volume", windowVolume(window, cube), volume, 1.e-10, "m³");
    const auto moments = cutMoments(inside, 2.);
    const auto rest = cutMoments(outside, 2.);
    if (!moments || !rest) {
        requireSimulationCondition(failures, false, "Resolve cap and remaining moments");
        return;
    }
    const double mean = std::numbers::pi * std::pow(height, 3) * (2. * radius / 3. - height / 4.) / volume;
    const double axial = std::numbers::pi * std::pow(height, 4) * (radius / 2. - height / 5.) / volume - mean * mean;
    const double radial = 0.25 * std::numbers::pi * std::pow(height, 3) *
                          (4. * radius * radius / 3. - radius * height + height * height / 5.) / volume;
    requireSimulationNear(failures, "Centroid of carried cap", moments->centerMeters.coordinateZ, height - 1. - mean,
                          1.e-10, "m");
    requireSimulationNear(failures, "Polar moment", moments->inertiaPerKilogram[2].coordinateZ, 2. * radial, 1.e-10,
                          "m²");
    requireSimulationNear(failures, "Transverse moment", moments->inertiaPerKilogram[0].coordinateX, radial + axial,
                          1.e-10, "m²");
    requireSimulationNear(failures, "Volume of two sides", moments->volumeCubicMeters + rest->volumeCubicMeters, 8.,
                          1.e-10, "m³");
    requireSimulationNear(failures, "First moment of two sides",
                          moments->volumeCubicMeters * moments->centerMeters.coordinateZ +
                              rest->volumeCubicMeters * rest->centerMeters.coordinateZ,
                          0., 1.e-10, "m⁴");
    window.cuts.push_back(inside);
    requireSimulationNear(failures, "Repeated cap", windowVolume(window, cube), volume, 1.e-10, "m³");
    window.cuts.push_back(outside);
    requireSimulationNear(failures, "Opposed sides", windowVolume(window, cube), 0., 1.e-15, "m³");
}

// A lens formed by two equal spheres consists of two of the same analytic caps.
void checkLens(int& failures) {
    constexpr double radius = 8., height = 0.05;
    const MetricCube cube{{0., 0., radius - height}, axes, 2.};
    auto first = sphericalCut(cube, radius, true);
    auto other = first;
    other.center = scaleVector(first.center, -1.);
    auto window = cubeWindow(cube.edgeMeters);
    window.cuts = {first, other};
    const auto area = carriedArea(window, cube, first);
    const double volume = 2. * std::numbers::pi * height * height * (radius - height / 3.);
    const double base = std::numbers::pi * height * (2. * radius - height);
    requireSimulationNear(failures, "Lens volume", windowVolume(window, cube), volume, 1.e-10, "m³");
    requireSimulationNear(failures, "Lens surface", area.area, 2. * std::numbers::pi * radius * height, 1.e-10, "m²");
    requireSimulationNear(failures, "Radical disk", planeArea(window, cube, {axes[2], 0.}).area, base, 1.e-10, "m²");
    window.cuts.pop_back();
    double whole = windowVolume(window, cube);
    other.inside = false;
    window.cuts.push_back(other);
    requireSimulationNear(failures, "Lens removed", windowVolume(window, cube), whole - volume, 1.e-10, "m³");
    window.cuts.front().inside = false;
    requireSimulationNear(failures, "Both exteriors", windowVolume(window, cube), 8. - 2. * whole + volume, 1.e-10,
                          "m³");
}

void checkPose(int& failures) {
    constexpr double radius = 6.e6;
    const MetricCube tangent{{0., 0., radius + 1.}, axes, 2.};
    const auto grazing = sphericalCut(tangent, radius, true);
    auto space = cubeWindow(2.);
    space.cuts = {grazing};
    requireSimulationCondition(failures,
                               !cutMoments(grazing, 2.) && windowVolume(space, tangent) == 0. &&
                                   carriedArea(space, tangent, grazing).area == 0.,
                               "Tangent has no volume or area");
    const MetricCube cube{{0., 0., radius}, axes, .125};
    const auto local = sphericalCut(cube, radius, true);
    const MaterialFrame destination{{radius, 0., 0.}, {axes[1], axes[2], axes[0]}};
    const auto posed = positionedCut(local, destination, destination.originMeters);
    auto window = cubeWindow(cube.edgeMeters);
    window.cuts = {local};
    const auto original = windowVolume(window, cube);
    window.cuts = {posed};
    requireSimulationNear(failures, "Rotation keeps volume", windowVolume(window, cube), original, 1.e-13, "m³");
    requireSimulationCondition(failures,
                               acceptsPoint(posed, {-1.e-10, 0., 0.}) && !acceptsPoint(posed, {-1.e-10, .06, 0.}),
                               "Rotated contact retains curvature");
    const auto area = carriedArea(window, cube, posed);
    requireSimulationNear(failures, "Cap normal rotates", area.vector.coordinateX, .125 * .125, 1.e-13, "m²");
    window.lower = RadialCut{cube.centerMeters, radius, radius, 0., radius, 3, 0., 1. / (radius * radius)};
    requireSimulationNear(failures, "Root surface intersects transported side",
                          capArea(window, cube, *window.lower).area, .125 * .125 * .5, 1.e-10, "m²");
    window.cuts = {local};
    // Reprojecting an oblique frame can round one component of the large
    // linear term by one ulp. The wall is still the same physical shell.
    window.cuts[0].center.coordinateZ = std::nextafter(radius, 0.);
    requireSimulationNear(failures, "Reprojected shell contact", capArea(window, cube, *window.lower).area, .125 * .125,
                          1.e-13, "m²");
    requireSimulationNear(failures, "Coincident opposite shell", windowVolume(window, cube), 0., 1.e-15, "m³");
}

} // namespace

int runCarriedCutTests() {
    int failures = 0;
    checkCap(failures, 4., 0.1);
    checkCap(failures, 1.25, 0.25);
    checkLens(failures);
    checkPose(failures);
    return failures;
}
} // namespace derivean::simulation::test
