#include "SimulationTestSupport.hpp"
#include "matter/ControlVolumes.hpp"

namespace derivean::simulation::test {
namespace {
using namespace world;

void checkSingleVoxel(int& failures, const MatterView& view) {
    constexpr double side = controlVoxelEdgeMeters;
    const auto cube = readVolume(view, controlVoxel).value();
    const auto face = readSection(view, {{0, 0, 0}, {side, 0, 0}, {0, 0, side}, false}).value();
    const auto center = readPosition(view, {side / 2, side / 2, side / 2}).value();
    requireSimulationCondition(
        failures, cube.fields == view->fields && face.fields == cube.fields && center.fields == cube.fields,
        "one voxel keeps its source revision");
    requireSimulationCondition(
        failures, center.material && pointComponents(*center.fields, center.material->point).front().component == 0,
        "voxel center is in A");
    // B cuts a triangle 0.10 m wide and 0.025 m high out of the front
    // face. This triangle extends uniformly through the entire voxel.
    constexpr double area = 0.10 * 0.025 / 2;
    constexpr double volume = side * side * side;
    requireSimulationNear(failures, "voxel query volume", cube.queryCubicMeters, volume, 1e-14, "m3");
    requireSimulationNear(failures, "voxel occupied volume", cube.occupiedCubicMeters, volume, 1e-14, "m3");
    requireSimulationNear(failures, "voxel front A", componentArea(face, 0), side * side - area, 1e-14, "m2");
    requireSimulationNear(failures, "voxel front B", componentArea(face, 1), area, 1e-14, "m2");
    requireSimulationCondition(failures, cube.components.size() == 2, "both components in a single voxel");
    for (unsigned component : {0, 1}) {
        const double expected = component == 0 ? volume - area * side : area * side;
        double occupied = 0;
        for (const auto& part : cube.contributions) {
            if (pointComponents(*cube.fields, part.point).front().component == component) {
                occupied += part.occupiedCubicMeters;
            }
        }
        requireSimulationNear(failures, "voxel component volume", occupied, expected, 1e-14, "m3");
        const auto mass = std::ranges::find(cube.components, component, &ComponentMass::component);
        requireSimulationNear(failures, "voxel component mass", mass == cube.components.end() ? 0 : mass->kilograms,
                              1000 * expected, 1e-11, "kg");
    }
}

void checkInclinedFace(int& failures) {
    constexpr double elevation = 6371000;
    constexpr double step = 0x1p-30;
    ControlPoints points;
    for (unsigned component : {0, 1}) {
        appendLayer(
            points, 0, 1,
            [=](double horizontal) {
                return component == 0 ? elevation - .5 : elevation + horizontal / 4;
            },
            [=](double horizontal) {
                return elevation + horizontal / 4 + component * .25;
            },
            [=](MaterialVolume extent) {
                return MaterialPointInput{extent, {{component, 1000 * materialVolumeCubicMeters(extent)}}, 0, {}};
            });
    }
    const double horizontal = controlVoxelEdgeMeters / std::hypot(1., .25);
    const SectionPlane plane{
        {.25 - step, 0, elevation + .0625}, {horizontal, 0, horizontal / 4}, {0, controlVoxelEdgeMeters, 0}, false};
    auto layout = controlLayout;
    layout.coverage = planetBox(layout.coverage, {0, 0, elevation});
    // One whole inclined face within the interface rounding band. Splitting
    // a tetrahedron inside the upper material must preserve the lower side.
    for (bool split : {false, true}) {
        if (split) {
            auto half = points.at(7);
            half.extent.cornersMeters.at(3).coordinateY = .5;
            points.at(7).extent.cornersMeters.at(2).coordinateY = .5;
            half.components.front().kilograms /= 2;
            points.at(7).components.front().kilograms /= 2;
            points.push_back(half);
        }
        MatterView view;
        commitMatter(view, points, layout).value();
        const auto cut = readSection(view, plane).value();
        requireSimulationNear(failures, "inclined voxel face lower", componentArea(cut, 0),
                              controlVoxelEdgeMeters * controlVoxelEdgeMeters, 1e-14, "m2");
        requireSimulationNear(failures, "inclined voxel face upper", componentArea(cut, 1), 0, 1e-14, "m2");
    }
}
} // namespace

int runVoxelQueryTests() {
    int failures = 0;
    world::MatterView current;
    commitMatter(current, inclinedLayer(), controlLayout).value();
    for (double spacing : {.50, .27, .09}) {
        auto layout = controlLayout;
        layout.cellWidthMeters = spacing;
        checkSingleVoxel(failures, rebuildIndex(current, layout).value());
    }
    checkInclinedFace(failures);
    return failures;
}
} // namespace derivean::simulation::test
