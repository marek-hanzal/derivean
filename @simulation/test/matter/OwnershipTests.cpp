#include "SimulationTestSupport.hpp"
#include "matter/ControlVolumes.hpp"

namespace derivean::simulation::test {
namespace {

void checkOwners(int& failures, const ControlPoints& points, world::Vector3Double position) {
    const auto requireUnique = [&](world::Vector3Double sample) {
        std::size_t owners = 0;
        for (const auto& point : points) {
            owners += world::containsPosition(point.extent, sample);
        }
        requireSimulationNear(failures, "shared interior edge", static_cast<double>(owners), 1, 0.5, "owners");
    };
    requireUnique(position);
    for (auto component :
         {&world::Vector3Double::coordinateX, &world::Vector3Double::coordinateY, &world::Vector3Double::coordinateZ}) {
        for (const double direction : {-1.0, 1.0}) {
            auto adjacent = position;
            adjacent.*component = std::nextafter(position.*component, direction);
            requireUnique(adjacent);
        }
    }
    for (const double spacing : {0.27, 0.5, 2.0}) {
        auto layout = controlLayout;
        layout.cellWidthMeters = spacing;
        world::MatterView current;
        const auto committed = commitMatter(current, points, layout);
        if (!committed) {
            requireSimulationCondition(failures, false, committed.error().c_str());
            continue;
        }
        const auto reading = readPosition(current, position).value();
        requireSimulationCondition(failures, reading.material.has_value(),
                                   "filled volume must contain its interior point");
        const world::Vector3Double radius{0.005, 0.005, 0.005};
        const auto box = readVolume(current, {subtractVectors(position, radius), addVectors(position, radius)}).value();
        requireSimulationNear(failures, "1 cm cube around interior point", box.occupiedCubicMeters, 1e-6, 1e-18, "m3");
    }
}
} // namespace

int runOwnershipTests() {
    int failures = 0;
    auto points = separatedLayers(true);
    for (auto& point : points) {
        for (auto& corner : point.extent.cornersMeters) {
            corner = {0.6 * corner.coordinateX - 0.8 * corner.coordinateY,
                      0.8 * corner.coordinateX + 0.6 * corner.coordinateY, corner.coordinateZ};
        }
    }
    checkOwners(failures, points, {-0.024720000000000013, 0.17304, 0.0618});
    checkOwners(failures, inclinedLayer(), {0.25, 0.25, 0.36250000000000004});
    return failures;
}
} // namespace derivean::simulation::test
