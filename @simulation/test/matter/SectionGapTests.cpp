#include "SimulationTestSupport.hpp"
#include "matter/ControlVolumes.hpp"

namespace derivean::simulation::test {
namespace {
void checkAlignedFace(int& failures) {
    // The aligned triangle has a small area from cancellation in the normal.
    // The height comparison still has the full precision of the Z coordinate.
    using namespace world;
    const MaterialVolume lower{{Vector3Double{0, 0, 0.25}, Vector3Double{0.5, 0.5, 0.25},
                                Vector3Double{1, 1 + 1.0 / 64, 0.25}, Vector3Double{0, 0, -0.5}}};
    MatterView view;
    const auto accepted = commitMatter(view, ControlPoints{{lower, {{0, 1}}, 0, {}}}, controlLayout);
    if (!accepted) {
        requireSimulationCondition(failures, false, accepted.error().c_str());
        return;
    }
    for (bool positive : {false, true}) {
        for (double height : {std::nextafter(0.25, 0.0), 0.25, std::nextafter(0.25, 1.0)}) {
            const auto reading = readSection(view, {{0, 0, height}, {1, 0, 0}, {0, 1.25, 0}, positive}).value();
            const bool inside = height < 0.25 || (height == 0.25 && !positive);
            requireSimulationNear(failures, "aligned triangle adjacent height", componentArea(reading, 0),
                                  inside ? 1.0 / 256 : 0, 1e-14, "m2");
        }
    }
}

auto singleComponent(std::uint32_t component) {
    return [=](world::MaterialVolume extent) {
        return world::MaterialPointInput{extent, {{component, 1}}, 0, {}};
    };
}

void checkSeparated(int& failures, const ControlPoints& points, world::SectionPlane plane, double firstFraction,
                    double secondFraction) {
    using namespace world;
    MatterView current;
    const auto accepted = commitMatter(current, points, controlLayout);
    if (!accepted) {
        requireSimulationCondition(failures, false, accepted.error().c_str());
        return;
    }
    const double area = std::hypot(plane.horizontalSpanMeters.coordinateX, plane.horizontalSpanMeters.coordinateZ) *
                        plane.verticalSpanMeters.coordinateY;
    for (double spacing : {0.5, 0.27}) {
        auto layout = controlLayout;
        layout.cellWidthMeters = spacing;
        const auto view = rebuildIndex(current, layout).value();
        for (int count : {1, 8}) {
            const double width = 1.0 / count;
            double first = 0;
            double second = 0;
            for (int column = 0; column < count; ++column) {
                for (int row = 0; row < count; ++row) {
                    const auto origin = sectionPosition(plane, {column * width, row * width});
                    const auto across = scaleVector(plane.horizontalSpanMeters, width);
                    const auto vertical = scaleVector(plane.verticalSpanMeters, width);
                    const auto reading =
                        readSection(view, {origin, across, vertical, plane.positiveNormalSide}).value();
                    first += componentArea(reading, 0);
                    second += componentArea(reading, 1);
                }
            }
            requireSimulationNear(failures, "separated faces A", first, area * firstFraction, 1e-13, "m2");
            requireSimulationNear(failures, "separated faces B", second, area * secondFraction, 1e-13, "m2");
        }
    }
}

void checkSmallRectangle(int& failures) {
    // All corners are exactly representable. The smaller tiles must retain
    // the same one-metre face scale for the distance test.
    ControlPoints points;
    const auto surface = [](double horizontal) {
        return horizontal * 0x1p-10;
    };
    appendLayer(
        points, 0, 1,
        [](double) {
            return -0.75;
        },
        surface, singleComponent(0));
    appendLayer(
        points, 0, 1, surface,
        [](double) {
            return 1.0;
        },
        singleComponent(1));
    for (double offset : {0.0, 0x1.6p-51, 0x1p-50}) {
        const bool lower = offset < 0x1p-50;
        checkSeparated(failures, points, {{0, 0, offset}, {0.25, 0, 0x1p-12}, {0, 0.25, 0}, false}, lower, !lower);
    }
}

void checkWedge(int& failures, double intercept, double slope, double opening, double offset, double secondFraction) {
    ControlPoints points;
    const auto lower = [=](double horizontal) {
        return intercept + slope * horizontal;
    };
    const auto upper = [=](double horizontal) {
        return lower(horizontal) + (horizontal - 1) * opening;
    };
    appendLayer(
        points, 1, 1,
        [](double) {
            return -0.75;
        },
        lower, singleComponent(0));
    appendLayer(
        points, 1, 1, upper,
        [](double) {
            return 0.75;
        },
        singleComponent(1));
    for (bool positive : {false, true}) {
        checkSeparated(failures, points, {{1, 0, lower(1) + offset}, {1, 0, slope}, {0, 1, 0}, positive}, 0,
                       secondFraction);
    }
}

void checkRoundedGap(int& failures) {
    // At 0.5 and 1 m the binary64 upper vertices are strictly above the exact
    // line -x/3 of the lower layer. Only the two endpoints touch that line.
    ControlPoints points;
    const auto height = [](double horizontal) {
        return -horizontal / 3;
    };
    appendLayer(
        points, 0, 1.5,
        [](double) {
            return -0.75;
        },
        height, singleComponent(0));
    for (double start : {0.0, 0.5, 1.0}) {
        appendLayer(
            points, start, 0.5, height,
            [](double) {
                return 0.75;
            },
            singleComponent(1));
    }
    for (bool positive : {false, true}) {
        for (double offset : {-0x1p-52, 0.0, 0x1p-52}) {
            const bool lower = offset < 0 || (offset == 0 && !positive);
            checkSeparated(failures, points, {{0, 0, offset}, {1.5, 0, -0.5}, {0, 1, 0}, positive}, lower, offset > 0);
        }
    }
}

void checkIndependentNeighbour(int& failures) {
    using namespace world;
    const auto floor = [](double) {
        return -0.75;
    };
    const auto surface = [](double horizontal) {
        return 0.25 + 0.125 * horizontal;
    };
    const auto ceiling = [](double) {
        return 1.0;
    };
    for (bool upper : {false, true}) {
        ControlPoints points;
        appendLayer(points, 0, 1, floor, surface, singleComponent(0));
        appendLayer(points, 0, 1, surface, ceiling, singleComponent(1));
        appendLayer(points, 1, 1, floor, surface, singleComponent(2));
        if (upper) {
            appendLayer(
                points, 1, 1,
                [=](double horizontal) {
                    return surface(horizontal) + 0x1p-52;
                },
                ceiling, singleComponent(3));
        }
        MatterView view;
        const auto accepted = commitMatter(view, points, controlLayout);
        if (!accepted) {
            requireSimulationCondition(failures, false, accepted.error().c_str());
            continue;
        }
        for (double spacing : {0.50, 0.27}) {
            auto layout = controlLayout;
            layout.cellWidthMeters = spacing;
            const auto rebuilt = rebuildIndex(view, layout).value();
            const auto section = readSection(rebuilt, {{0, 0, 0.25 + 0x1p-53}, {2, 0, 0.25}, {0, 1, 0}, false}).value();
            requireSimulationNear(failures, "left shared contact", componentArea(section, 0), std::hypot(1.0, 0.125),
                                  1e-13, "m2");
            requireSimulationNear(failures, "right air remains empty",
                                  componentArea(section, 2) + componentArea(section, 3), 0, 1e-13, "m2");
        }
    }
}

} // namespace

int runSectionGapTests() {
    int failures = 0;
    checkAlignedFace(failures);
    checkIndependentNeighbour(failures);
    checkSmallRectangle(failures);
    // The section is above A throughout. The portion inside B is the
    // offset divided by the end gap, limited by the width of the query.
    checkWedge(failures, 0, 0.25, 0x1p-50, 0x1p-52, 0.25);
    checkWedge(failures, 0.25, 0.125, 0x1p-51, 0x1.8p-51, 1);
    // The full face departs beyond the contact band at its right edge.
    // Even the leftmost tile must therefore use its real intersection.
    const auto height = [](double horizontal) {
        return 0.25 + 0.125 * horizontal;
    };
    ControlPoints points;
    appendLayer(
        points, 0, 1,
        [](double) {
            return -0.75;
        },
        height, singleComponent(0));
    appendLayer(
        points, 0, 1, height,
        [](double) {
            return 1.0;
        },
        singleComponent(1));
    checkSeparated(failures, points, {{0, 0, 0.25 + 0x1p-51}, {1, 0, 0.125 + 0x1p-50}, {0, 1, 0}, false}, 0, 1);
    checkRoundedGap(failures);
    return failures;
}
} // namespace derivean::simulation::test
