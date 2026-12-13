#include "SimulationTestSupport.hpp"
#include "matter/ControlVolumes.hpp"

namespace derivean::simulation::test {
namespace {
using namespace world;

void appendColumn(ControlPoints& points, double left, double bottom, unsigned component, unsigned pieces) {
    for (unsigned row = 0; row < pieces; ++row) {
        appendLayer(
            points, left, 0.5,
            [=](double horizontal) {
                return component == 0 ? 2. : 2.3 + horizontal / 4;
            },
            [=](double horizontal) {
                return component == 0 ? 2.3 + horizontal / 4 : 3.;
            },
            [=](MaterialVolume extent) {
                for (auto& vertex : extent.cornersMeters) {
                    vertex.coordinateY = bottom + 0.5 * (row + vertex.coordinateY) / pieces;
                }
                return MaterialPointInput{extent, {{component, 1000 * materialVolumeCubicMeters(extent)}}, 0, {}};
            });
    }
}

void checkJunction(int& failures, unsigned lower, unsigned upper, double shift) {
    ControlPoints points;
    for (unsigned component : {0, 1}) {
        appendColumn(points, 0, 0, component, 1);
        appendColumn(points, 0.5, shift, component, component == 0 ? lower : upper);
    }
    MatterView view;
    auto layout = controlLayout;
    layout.coverage.upperMeters.coordinateZ = 3;
    commitMatter(view, points, layout).value();
    const auto volume = readVolume(view, {{0, 0, 2}, {1, 1, 3}}).value();
    requireSimulationNear(failures, "lower mass", volume.components[0].kilograms, 212.5, 1e-10, "kg");
    requireSimulationNear(failures, "upper mass", volume.components[1].kilograms, 287.5, 1e-10, "kg");
    // 3.2 - 0.9 rounds one spacing above 2.3. Over one metre the displacement
    // is in band, over half a metre it is outside. A point cannot join the faces.
    for (double spacing : {0.5, 0.071}) {
        layout.cellWidthMeters = spacing;
        const auto rebuilt = rebuildIndex(view, layout).value();
        for (double width : {1., 0.125}) {
            const double left = 1 - width;
            for (double direction : {1., -1.}) {
                const double horizontal = direction > 0 ? left : 1;
                const double vertical = direction > 0 ? shift : shift + 0.5;
                const double height = 3.2 - 0.9 + horizontal / 4;
                for (bool positive : {false, true}) {
                    const auto full = readSection(rebuilt, {{horizontal, vertical, height},
                                                            {direction * width, 0, direction * width / 4},
                                                            {0, direction * 0.5, 0},
                                                            positive})
                                          .value();
                    const double area = std::hypot(1., 0.25) * 0.5 * width;
                    const double covered = width == 1 ? 1 - shift : 1;
                    const double expectedBelow = positive || shift == 0.5 ? 0 : area * covered;
                    requireSimulationNear(failures, "lower at junction", componentArea(full, 0), expectedBelow, 1e-13,
                                          "m2");
                    requireSimulationNear(failures, "upper at junction", componentArea(full, 1),
                                          area * covered - expectedBelow, 1e-13, "m2");
                }
            }
        }
    }
}

// Use exactly representable slopes so both orientations query the same
// plane. A tiny overlap of rounded projections must not bridge the gap.
void checkSeparatedEdges(int& failures, double gap) {
    ControlPoints points;
    for (unsigned component : {0, 1}) {
        for (double left : {0., 0.5 + gap}) {
            appendLayer(
                points, left, left == 0 ? 0.5 : 1 - left,
                [=](double horizontal) {
                    return component == 0 ? -0.5 : horizontal / 4;
                },
                [=](double horizontal) {
                    return component == 0 ? horizontal / 4 : 1.;
                },
                [=](MaterialVolume extent) {
                    for (auto& corner : extent.cornersMeters) {
                        corner.coordinateY *= left == 0 ? 0.5 : 0.125;
                    }
                    return MaterialPointInput{extent, {{component, 1}}, 0, {}};
                });
        }
    }
    MatterView view;
    commitMatter(view, points, controlLayout).value();
    for (double direction : {1., -1.}) {
        const double left = direction > 0 ? 0 : 2;
        const double bottom = direction > 0 ? -0.625 : 1.25;
        const SectionPlane plane{
            {left, bottom, 0x1p-51 + left / 4}, {2 * direction, 0, 0.5 * direction}, {0, 1.875 * direction, 0}, false};
        const auto cut = readSection(view, plane).value();
        const double area = std::hypot(1., 0.25) * (0.25 + 0.125 * (0.5 - gap));
        requireSimulationNear(failures, "lower across lateral gap", componentArea(cut, 0), gap == 0 ? area : 0, 1e-13,
                              "m2");
        requireSimulationNear(failures, "upper across lateral gap", componentArea(cut, 1), gap == 0 ? 0 : area, 1e-13,
                              "m2");
    }
}
} // namespace

int runSectionJunctionTests() {
    int failures = 0;
    for (unsigned lower : {1, 2, 3}) {
        for (unsigned upper : {1, 2, 3}) {
            checkJunction(failures, lower, upper, 0);
        }
    }
    checkJunction(failures, 2, 2, 0.125);
    checkJunction(failures, 2, 2, 0.5);
    for (double gap : {0., 0x1p-53, 0x1p-30}) {
        checkSeparatedEdges(failures, gap);
    }
    return failures;
}
} // namespace derivean::simulation::test
