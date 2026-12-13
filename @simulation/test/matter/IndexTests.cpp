#include "SimulationTestSupport.hpp"
#include "matter/ControlVolumes.hpp"

namespace derivean::simulation::test {

int runSpatialIndexTests() {
    using namespace world;
    int failures = 0;
    for (double origin : {-6371000.0, -1.0, 0.0, 6371000.0}) {
        const Vector3Double translation{origin, origin, origin};
        auto points = separatedLayers();
        for (auto& point : points) {
            for (auto& vertex : point.extent.cornersMeters) {
                vertex = addVectors(vertex, translation);
            }
        }
        MatterView view;
        const SpatialLayout layout{planetBox(unitCube, translation), 1, 10000};
        const auto accepted = commitMatter(view, points, layout);
        if (!accepted) {
            requireSimulationCondition(failures, false, accepted.error().c_str());
            continue;
        }
        const auto horizontal = origin + 0.5;
        for (const double spacing : {0.125, 0.2, 0.5, 1.0, 1.5}) {
            auto changed = layout;
            changed.cellWidthMeters = spacing;
            const auto rebuilt = rebuildIndex(view, changed).value();
            for (const auto edge : {0.0, 0.25, 0.75, 1.0}) {
                const double height = origin + edge;
                const bool enters = edge == 0 || edge == 0.75;
                for (const bool above : {false, true}) {
                    const double adjacent = std::nextafter(height, height + (above ? 1 : -1));
                    const auto reading = readPosition(rebuilt, {horizontal, horizontal, adjacent}).value();
                    requireSimulationCondition(failures, reading.material.has_value() == (above == enters),
                                               "translated layer adjacent point");
                    const auto side =
                        readSection(rebuilt, {{origin, origin, height}, {1, 0, 0}, {0, 1, 0}, above}).value();
                    double area = 0;
                    for (const auto& patch : side.patches) {
                        area += patch.areaSquareMeters;
                    }
                    requireSimulationNear(failures, "translated one-sided section", area, above == enters ? 1 : 0,
                                          1e-13, "m2");
                }
            }
            const auto local = planetBox({{0.25, 0.125, 0.125}, {0.5, 0.875, 0.875}}, translation);
            const auto reading = readVolume(rebuilt, local).value();
            requireSimulationNear(failures, "translated partial box", reading.occupiedCubicMeters, 0.25 * 0.75 * 0.25,
                                  1e-13, "m3");
            requireSimulationNear(failures, "translated partial mass", totalMassKilograms(reading),
                                  3000 * 0.25 * 0.75 * 0.25, 1e-10, "kg");
            requireSimulationCondition(
                failures,
                readVolume(rebuilt, planetBox(unitCube, {origin + 10, origin, origin})).value().contributions.empty(),
                "outside the full inventory is known empty");
        }
    }
    return failures;
}
} // namespace derivean::simulation::test
