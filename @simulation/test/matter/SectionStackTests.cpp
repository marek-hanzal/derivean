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
