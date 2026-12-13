#include "SimulationTestSupport.hpp"
#include "matter/ControlVolumes.hpp"

namespace derivean::simulation::test {
namespace {
using namespace world;

void checkObliqueCut(int& failures, const MatterView& view, double displacement, double expectedBelow) {
    constexpr double rise = 0x1p-51;
    const double area = std::hypot(1., 0.25 + rise, rise);
    for (bool positive : {false, true}) {
        const SectionPlane forward{{1, 0, 0.4 + displacement}, {1, 0, 0.25 + rise}, {0, 1, rise}, positive};
        const SectionPlane backward{
            {2, 1, 0.65 + 2 * rise + displacement}, {-1, 0, -0.25 - rise}, {0, -1, -rise}, positive};
        const SectionPlane crop{forward.originMeters, scaleVector(forward.horizontalSpanMeters, 0.25),
                                scaleVector(forward.verticalSpanMeters, 0.25), positive};
        const auto cropped = readSection(view, crop).value();
        requireSimulationNear(failures, "two-axis tilt in one corner", componentArea(cropped, 1) / area, expectedBelow,
                              1e-13, "area fraction");
        for (const auto& plane : {forward, backward}) {
            const auto full = readSection(view, plane).value();
            requireSimulationNear(failures, "two-axis tilt B", componentArea(full, 1) / area, expectedBelow, 1e-13,
                                  "area fraction");
            requireSimulationNear(failures, "two-axis tilt A", componentArea(full, 0) / area, 1 - expectedBelow, 1e-13,
                                  "area fraction");
            double tiled = 0;
            for (int column = 0; column < 8; ++column) {
                for (int row = 0; row < 8; ++row) {
                    const auto tile =
                        clipSection(full, {column / 8., row / 8.}, {(column + 1) / 8., (row + 1) / 8.}).value();
                    tiled += componentArea(tile, 1);
                }
            }
            requireSimulationNear(failures, "two-axis tilt tiled B", tiled / area, expectedBelow, 1e-13,
                                  "area fraction");
        }
    }
}

void checkPointedGap(int& failures) {
    constexpr double height = 6371000;
    constexpr double step = 0x1p-30;
    const Vector3Double first{0, 0, height}, second{1, 0, height + 0.25}, third{0, 1, height};
    // The thin tetrahedron ends one quarter spacing below the interface.
    // The query is half a spacing below it and passes entirely through air.
    const MaterialVolume lower{{first, second, third, {0.375 + step, 0.375, height + 0.09375}}};
    const MaterialVolume upper{{first, second, third, {0.375, 0.375, height + 0.75}}};
    auto layout = controlLayout;
    layout.coverage = planetBox(layout.coverage, {0, 0, height});
    MatterView view;
    commitMatter(view, ControlPoints{{lower, {{0, 1}}, 0, {}}, {upper, {{1, 1}}, 0, {}}}, layout).value();
    for (bool positive : {false, true}) {
        const auto cut = readSection(view, {{2 * step, 0, height}, {0.75, 0, 0.1875}, {0, 0.75, 0}, positive}).value();
        requireSimulationCondition(failures, cut.patches.empty(), "projected interface cannot fill empty space");
    }
    // A third volume shares a sloping face with the thin tip. Its section
    // must not change when the other side of the tip gains a neighbour.
    const MaterialVolume thirdLayer{{first, second, lower.cornersMeters[3], {0.375, 0.375, height - 0.75}}};
    const ControlPoints below{{thirdLayer, {{2, 1}}, 0, {}}};
    commitMatter(view, below, layout).value();
    const SectionPlane plane{{2 * step, 0, height}, {0.75, 0, 0.1875}, {0, 0.75, 0}, true};
    const double area = componentArea(readSection(view, plane).value(), 2);
    requireSimulationCondition(failures, area > 0, "third volume crosses the section");
    auto stack = below;
    stack.push_back({lower, {{0, 1}}, 0, {}});
    stack.push_back({upper, {{1, 1}}, 0, {}});
    commitMatter(view, stack, layout).value();
    const auto section = readSection(view, plane).value();
    requireSimulationNear(failures, "third volume behind a thin tip", componentArea(section, 2), area, 1e-14, "m2");
    requireSimulationNear(failures, "tip does not add material", componentArea(section, 0) + componentArea(section, 1),
                          0, 1e-14, "m2");
}

void checkSmallCorner(int& failures, bool subdivide) {
    // A very small crop can see only a short triangle of a metre-long face.
    constexpr double width = 1.0 / 512;
    ControlPoints points;
    const auto appendStrip = [&](double left, double right) {
        for (unsigned component : {0, 1}) {
            appendLayer(
                points, left, right - left,
                [=](double horizontal) {
                    return component == 0 ? -0.5 : horizontal / 4;
                },
                [=](double horizontal) {
                    return component == 0 ? horizontal / 4 : 1.;
                },
                [=](MaterialVolume extent) {
                    for (auto& corner : extent.cornersMeters) {
                        corner.coordinateY *= width;
                    }
                    return MaterialPointInput{extent, {{component, 1}}, 0, {}};
                });
        }
    };
    if (subdivide) {
        appendStrip(0, width);
        appendStrip(width, 1);
    } else {
        appendStrip(0, 1);
    }
    MatterView view;
    commitMatter(view, points, controlLayout).value();
    const auto cut = readSection(view, {{0, 0, 0x1p-51}, {width, 0, width / 4}, {0, width, 0}, false}).value();
    const double area = std::hypot(1., .25) * width * width;
    requireSimulationNear(failures, "tiny crop of a connected plane", componentArea(cut, 0) / area, 1, 1e-13,
                          "area fraction");
}

void checkSubdivision(int& failures, int pieces) {
    // All vertices are exactly coplanar even at the finest subdivision.
    // The full face scale is one metre for each of these representations.
    ControlPoints points;
    const auto material = [](unsigned component) {
        return [=](MaterialVolume extent) {
            return MaterialPointInput{extent, {{component, 1}}, 0, {}};
        };
    };
    const auto interface = [](double horizontal) {
        return 0.5 + 0.25 * horizontal;
    };
    const double width = 1.0 / pieces;
    for (int column = 0; column < pieces; ++column) {
        for (int row = 0; row < pieces; ++row) {
            const auto first = points.size();
            appendLayer(
                points, column * width, width,
                [](double) {
                    return 0.;
                },
                interface, material(0));
            appendLayer(
                points, column * width, width, interface,
                [](double) {
                    return 1.;
                },
                material(1));
            for (auto& point : std::span(points).subspan(first)) {
                for (auto& corner : point.extent.cornersMeters) {
                    corner.coordinateY = (row + corner.coordinateY) * width;
                }
            }
        }
    }
    auto layout = controlLayout;
    layout.cellWidthMeters = width;
    layout.maximumReferences = 100000;
    MatterView view;
    commitMatter(view, points, layout).value();
    for (bool positive : {false, true}) {
        const auto cut = readSection(view, {{0, 0, 0.5 + 0x1p-53}, {1, 0, 0.25}, {0, 1, 0}, positive}).value();
        requireSimulationNear(failures, "same plane after subdivision", componentArea(cut, positive ? 1 : 0),
                              std::hypot(1., 0.25), 1e-13, "m2");
    }
}
} // namespace

int runSectionPlaneTests() {
    int failures = 0;
    checkPointedGap(failures);
    checkSmallCorner(failures, false);
    checkSmallCorner(failures, true);
    for (unsigned mirror : {0, 1, 2, 3}) {
        auto points = inclinedLayer();
        for (unsigned index = 24; index < 36; ++index) {
            if ((mirror & (1U << ((index - 24) / 6))) != 0) {
                for (auto& corner : points[index].extent.cornersMeters) {
                    corner.coordinateY = 1 - corner.coordinateY;
                }
            }
        }
        MatterView view;
        commitMatter(view, points, controlLayout).value();
        for (double width : {0.5, 0.27}) {
            auto layout = controlLayout;
            layout.cellWidthMeters = width;
            const auto rebuilt = rebuildIndex(view, layout).value();
            checkObliqueCut(failures, rebuilt, 0, 0);
            // In units of 2^-54 m the signed offset is -1+7u+8v.
            // The negative triangle has intercepts 1/7 and 1/8.
            checkObliqueCut(failures, rebuilt, -0x1p-53, 1.0 / 112);
        }
    }
    for (int pieces : {1, 8, 16}) {
        checkSubdivision(failures, pieces);
    }
    return failures;
}
} // namespace derivean::simulation::test
