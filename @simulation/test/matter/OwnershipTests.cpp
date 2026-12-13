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

void checkContact(int& failures, double lowerTop, double upperBottom) {
    auto layers = separatedLayers(true);
    for (auto& layer : layers) {
        const bool lower = layer.momentumKilogramMetersPerSecond.coordinateZ < 0;
        for (auto& corner : layer.extent.cornersMeters) {
            if (corner.coordinateZ == 0.5) {
                corner.coordinateZ = lower ? lowerTop : upperBottom;
            }
        }
    }

    for (const double spacing : {0.27, 0.5, 2.0}) {
        auto layout = controlLayout;
        layout.cellWidthMeters = spacing;
        world::MatterView current;
        const auto initial = commitMatter(current, separatedLayers(), layout);
        requireSimulationCondition(failures, initial.has_value(), "valid state before contact test");
        for (int order = 0; order < 2; ++order) {
            const auto previous = current;
            const auto accepted = commitMatter(current, layers, layout);
            if (upperBottom < lowerTop) {
                requireSimulationCondition(failures, !accepted && accepted.error() == "material interiors overlap",
                                           "even a one-step positive overlap must fail in either order");
                requireSimulationCondition(failures, current == previous, "overlap rejection keeps the previous view");
            } else if (!accepted) {
                requireSimulationCondition(failures, false, accepted.error().c_str());
            } else {
                const auto surface = readSection(current, {{0, 0, upperBottom}, {1, 0, 0}, {0, 1, 0}, true}).value();
                double area = 0;
                for (const auto& patch : surface.patches) {
                    area += patch.areaSquareMeters;
                }
                requireSimulationNear(failures, "upper layer inward section", area, 1, 1e-13, "m2");
                const auto reading = readPosition(current, {0.25, 0.25, upperBottom}).value();
                requireSimulationCondition(
                    failures, reading.material && reading.material->velocityMetersPerSecond.coordinateZ > 0,
                    "upper layer owns its base");
            }
            std::ranges::reverse(layers);
        }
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
    checkContact(failures, 0.3, 0.3);
    checkContact(failures, 0.3, 0.1 + 0.2);
    checkContact(failures, 0.1 + 0.2, 0.3);
    checkContact(failures, 0.5, std::nextafter(0.5, 0.0));
    return failures;
}
} // namespace derivean::simulation::test
