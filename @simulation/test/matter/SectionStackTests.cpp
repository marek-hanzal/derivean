#include "SimulationTestSupport.hpp"
#include "matter/ControlVolumes.hpp"

namespace derivean::simulation::test {
namespace {
void checkStack(int& failures, double scale, double thickness, double elevation) {
    using namespace world;
    const auto material = [](std::uint32_t component) {
        return [=](MaterialVolume extent) {
            return MaterialPointInput{extent, {{component, 1}}, 0, {}};
        };
    };
    const auto lower = [](double horizontal) {
        return horizontal * 0.25;
    };
    const auto upper = [=](double horizontal) {
        return lower(horizontal) + thickness;
    };
    ControlPoints points;
    appendLayer(
        points, 0, 1,
        [](double) {
            return -1.0;
        },
        lower, material(0));
    appendLayer(points, 0, 1, lower, upper, material(1));
    appendLayer(
        points, 0, 1, upper,
        [](double) {
            return 2.0;
        },
        material(2));
    const Vector3Double translation{0, 0, elevation};
    for (auto& point : points) {
        for (auto& corner : point.extent.cornersMeters) {
            corner = addVectors(translation, scaleVector(corner, scale));
        }
    }
    auto layout = controlLayout;
    layout.coverage = planetBox(layout.coverage, translation);
    MatterView current;
    const auto accepted = commitMatter(current, points, layout);
    if (!accepted) {
        requireSimulationCondition(failures, false, accepted.error().c_str());
        return;
    }
    const double area = scale * scale * std::hypot(1.0, 0.25);
    for (double spacing : {0.5, 0.27}) {
        layout.cellWidthMeters = spacing;
        const auto view = rebuildIndex(current, layout).value();
        for (double fraction : {0.0, 0.5, 1.0}) {
            for (bool positive : {false, true}) {
                const double height = elevation + scale * thickness * fraction;
                const SectionPlane plane{{0, 0, height}, {scale, 0, 0.25 * scale}, {0, scale, 0}, positive};
                const auto section = readSection(view, plane).value();
                const unsigned expected = fraction == 0 && !positive ? 0 : fraction == 1 && positive ? 2 : 1;
                double total = 0;
                for (unsigned component : {0, 1, 2}) {
                    const double portion = componentArea(section, component) / area;
                    total += portion;
                    requireSimulationNear(failures, "translated stack component", portion,
                                          component == expected ? 1 : 0, 1e-13, "area fraction");
                }
                requireSimulationNear(failures, "translated stack coverage", total, 1, 1e-13, "area fraction");
            }
        }
    }
}

void checkMiddle(int& failures) {
    using namespace world;
    constexpr double elevation = 6371000;
    constexpr double thickness = 0x1p-30;
    constexpr double width = 16 * thickness;
    // At this height the two interfaces differ by one representable step.
    // Moving the origin along X puts the query exactly halfway between them.
    const auto contact = [](double horizontal) {
        return elevation + horizontal * width / 4;
    };
    const auto top = [&](double horizontal) {
        return contact(horizontal) + thickness;
    };
    const auto assign = [](unsigned component) {
        return [=](MaterialVolume extent) {
            return MaterialPointInput{extent, {{component, 1}}, 0, {}};
        };
    };
    ControlPoints original;
    appendLayer(
        original, 0, 1,
        [](double) {
            return elevation - width / 2;
        },
        contact, assign(0));
    appendLayer(original, 0, 1, contact, top, assign(1));
    appendLayer(
        original, 0, 1, top,
        [](double) {
            return elevation + width;
        },
        assign(2));
    for (auto& input : original) {
        for (auto& corner : input.extent.cornersMeters) {
            corner.coordinateX *= width;
            corner.coordinateY *= width;
        }
    }
    auto layout = controlLayout;
    layout.coverage = planetBox(layout.coverage, {0, 0, elevation});
    std::array<unsigned, 3> order{0, 1, 2};
    do {
        ControlPoints points;
        for (const auto layer : order) {
            const auto first = original.begin() + 6 * layer;
            points.insert(points.end(), first, first + 6);
        }
        MatterView current;
        commitMatter(current, points, layout).value();
        for (double spacing : {0.5, 0.27}) {
            layout.cellWidthMeters = spacing;
            const auto view = rebuildIndex(current, layout).value();
            for (bool positive : {false, true}) {
                const SectionPlane plane{{2 * thickness, width / 4, elevation + thickness},
                                         {width / 2, 0, width / 8},
                                         {0, width / 2, 0},
                                         positive};
                const auto center = readPosition(view, sectionPosition(plane, {0.5, 0.5})).value().material.value();
                requireSimulationCondition(failures,
                                           pointComponents(*view->fields, center.point).front().component == 1,
                                           "center of thin layer");
                const auto section = readSection(view, plane).value();
                const double area = 0.25 * width * width * std::hypot(1., 0.25);
                for (unsigned component : {0, 1, 2}) {
                    requireSimulationNear(failures, "middle of two nearby interfaces",
                                          componentArea(section, component) / area, component == 1 ? 1 : 0, 1e-13,
                                          "area fraction");
                }
            }
        }
    } while (std::next_permutation(order.begin(), order.end()));
}

void checkRotated(int& failures, double shift) {
    using namespace world;
    MatterView view;
    auto points = inclinedLayer();
    for (auto& point : points) {
        for (auto& corner : point.extent.cornersMeters) {
            corner.coordinateY += shift;
        }
    }
    auto layout = controlLayout;
    layout.coverage = planetBox(layout.coverage, {0, shift, 0});
    const auto accepted = commitMatter(view, points, layout);
    if (!accepted) {
        requireSimulationCondition(failures, false, accepted.error().c_str());
        return;
    }
    const Vector3Double origin{1, 0, 0.4};
    const auto across = subtractVectors({1.6, 0.2, 0.55}, origin);
    const auto up = subtractVectors({1.3, 0.6, 0.475}, origin);
    // Projected area is 0.6 * 0.6 - 0.2 * 0.3. Apply the 1/4 slope.
    const double area = 0.30 * std::hypot(1.0, 0.25);
    for (bool positive : {false, true}) {
        const auto section = readSection(view, {addVectors(origin, {0, shift, 0}), across, up, positive}).value();
        requireSimulationNear(failures, "rotated interface A", componentArea(section, 0), positive ? area : 0, 1e-13,
                              "m2");
        requireSimulationNear(failures, "rotated interface B", componentArea(section, 1), positive ? 0 : area, 1e-13,
                              "m2");
    }
}
} // namespace

int runSectionStackTests() {
    int failures = 0;
    checkMiddle(failures);
    for (double elevation : {0.0, 6371000.0}) {
        for (double scale : {1.0, 0x1p-22, 0x1p-26}) {
            checkStack(failures, scale, 1, elevation);
        }
        checkStack(failures, 1, 0x1p-26, elevation);
    }
    for (double shift : {-6371000.0, 0.0, 6371000.0}) {
        checkRotated(failures, shift);
    }
    return failures;
}
} // namespace derivean::simulation::test
