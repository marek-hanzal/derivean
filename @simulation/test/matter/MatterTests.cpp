#include "SimulationTestSupport.hpp"
#include "matter/ControlVolumes.hpp"
#include <limits>

namespace derivean::simulation::test {
namespace {

void checkMixtureTotals(int& failures, const world::MatterView& accepted) {
    using namespace world;
    const MaterialVolume extent{{Vector3Double{}, {2, 0, 0}, {0, 2, 0}, {0, 0, 2}}};
    const SpaceBox bounds{{}, {2, 2, 2}};
    for (const bool overflow : {false, true}) {
        // Two half-steps at one kilogram must add up to one representable step.
        // At the maximum, two 3/8 steps together exceed the rounding threshold.
        const double dominant = overflow ? std::numeric_limits<double>::max() : 1;
        const double trace = overflow ? 0x1.8p969 : 0x1p-53;
        ControlPoints points{{extent, {{0, dominant}, {1, trace}, {2, trace}}, 0, {}}};
        do {
            auto current = accepted;
            const auto committed = commitMatter(current, points, controlLayout);
            if (overflow) {
                requireSimulationCondition(failures, !committed && !committed.error().empty() && current == accepted,
                                           "compensated component overflow must preserve the previous revision");
            } else if (!committed) {
                requireSimulationCondition(failures, false, committed.error().c_str());
            } else {
                const auto point = readPosition(current, {0.125, 0.125, 0.125}).value().material.value();
                const auto volume = readVolume(current, bounds).value();
                constexpr double expected = 0x1.0000000000001p+0;
                requireSimulationCondition(failures,
                                           point.massKilograms == expected && totalMassKilograms(volume) == expected,
                                           "point and full volume must both contain exactly 1 + 2^-52 kg");
            }
        } while (std::ranges::next_permutation(points.front().components, {}, &ComponentMass::component).found);
    }
}

void checkRejections(int& failures, world::MatterView& current, const ControlPoints& points) {
    const auto accepted = current;
    const auto reject = [&](ControlPoints invalid, world::SpatialLayout layout, const char* description) {
        const auto result = commitMatter(current, invalid, layout);
        requireSimulationCondition(failures, !result && !result.error().empty() && current == accepted, description);
    };
    // The exact mass is the largest binary64 number. Adding the dominant
    // component first rounds the intermediate sums up and overflows.
    const world::MaterialVolume extent{{world::Vector3Double{}, {2, 0, 0}, {0, 2, 0}, {0, 0, 2}}};
    ControlPoints extreme{{extent,
                           {{1, 0x1.4p970}, {2, 0x1.4p970}, {3, 0x1.8p970}, {0, 0x1.ffffffffffffdp1023}},
                           0,
                           {std::numeric_limits<double>::max(), 0, 0}}};
    auto isolated = current;
    for (int order = 0; order < 2; ++order) {
        const auto result = commitMatter(isolated, extreme, controlLayout);
        requireSimulationCondition(failures, !result && !result.error().empty() && isolated == accepted,
                                   "non-finite stored mass rolls back independently of component input order");
        std::ranges::reverse(extreme.front().components);
        isolated = accepted;
    }
    auto invalid = points;
    invalid.back().components.front().kilograms = -1;
    reject(invalid, controlLayout, "negative mass rolls back");
    invalid = points;
    invalid.back().internalEnergyJoules = std::numeric_limits<double>::quiet_NaN();
    reject(invalid, controlLayout, "non-finite energy rolls back");
    invalid = points;
    invalid.front().extent.cornersMeters[1] = invalid.front().extent.cornersMeters[0];
    reject(invalid, controlLayout, "zero volume rolls back");
    invalid = points;
    invalid.push_back(points.front());
    reject(invalid, controlLayout, "overlap rolls back");
    auto limited = controlLayout;
    limited.maximumReferences = 1;
    reject(points, limited, "reference limit cannot discard mass");
    limited = controlLayout;
    limited.coverage.upperMeters.coordinateZ = 0.8;
    reject(points, limited, "index cannot crop an input");
    invalid = points;
    invalid.front().components.push_back({2, 1e-22});
    const auto updated = commitMatter(current, invalid, controlLayout);
    const auto reading = readVolume(current, unitCube);
    requireSimulationCondition(
        failures, updated && reading && reading->components.size() == 3 && reading->components[2].kilograms == 1e-22,
        "trace component survives beside 1500 kg");
}

void checkBoundaries(int& failures, const world::MatterView& view) {
    const auto occupied = [&](double height) {
        return readPosition(view, {0.5, 0.5, height}).value().material.has_value();
    };
    for (const double boundary : {0.0, 0.25, 0.75, 1.0}) {
        const bool entering = boundary == 0 || boundary == 0.75;
        requireSimulationCondition(failures,
                                   occupied(std::nextafter(boundary, -1.0)) != entering &&
                                       occupied(boundary) == entering &&
                                       occupied(std::nextafter(boundary, 2.0)) == entering,
                                   "exact boundary and adjacent binary64 positions");
    }
    requireSimulationCondition(failures, readPosition(view, {0, 0, 0}).value().material.has_value(),
                               "planet origin belongs to lower layer");
    const auto top = readSection(view, {{0, 0, 1}, {1, 0, 0}, {0, 1, 0}, false}).value();
    const auto outside = readSection(view, {{0, 0, 1}, {1, 0, 0}, {0, 1, 0}, true}).value();
    double area = 0;
    for (const auto& patch : top.patches) {
        area += patch.areaSquareMeters;
    }
    requireSimulationNear(failures, "inside surface limit", area, 1, 1e-13, "m2");
    requireSimulationCondition(failures, outside.patches.empty(), "outward side of free surface is empty");
}

void checkGap(int& failures, const world::SectionReading& section) {
    double area = 0;
    double bottom = 0;
    double top = 1;
    for (const auto& patch : section.patches) {
        area += patch.areaSquareMeters;
        const auto velocity = world::pointProperties(*section.fields, patch.point).velocityMetersPerSecond.coordinateZ;
        for (const auto& vertex : patch.polygon) {
            if (velocity < 0) {
                bottom = std::max(bottom, vertex.vertical);
            } else {
                top = std::min(top, vertex.vertical);
            }
        }
    }
    requireSimulationNear(failures, "occupied section", area, 0.5, 1e-13, "m2");
    requireSimulationNear(failures, "bottom edge", bottom, 0.25, 1e-13, "m");
    requireSimulationNear(failures, "top edge", top, 0.75, 1e-13, "m");
}
} // namespace

int runMatterTests() {
    using namespace world;
    int failures = 0;
    MatterView current;
    requireSimulationCondition(failures,
                               !readPosition(current, {}) && !readVolume(current, unitCube) &&
                                   !readSection(current, frontSection(1, 0.5)),
                               "unavailable state differs from empty space");
    auto layout = controlLayout;
    layout.cellWidthMeters = 2;
    const auto points = separatedLayers();
    const auto committed = commitMatter(current, points, layout);
    if (!committed) {
        requireSimulationCondition(failures, false, committed.error().c_str());
        return failures;
    }
    const auto whole = readVolume(current, unitCube).value();
    requireSimulationNear(failures, "cube", whole.queryCubicMeters, 1, 1e-13, "m3");
    requireSimulationNear(failures, "occupied", whole.occupiedCubicMeters, 0.5, 1e-13, "m3");
    requireSimulationNear(failures, "component A", whole.components.at(0).kilograms, 1200, 1e-10, "kg");
    requireSimulationNear(failures, "component B", whole.components.at(1).kilograms, 300, 1e-10, "kg");
    requireSimulationNear(failures, "energy", whole.internalEnergyJoules, 5e6, 1e-7, "J");
    requireSimulationNear(failures, "mean density", meanDensityKilogramsPerCubicMeter(whole), 1500, 1e-10, "kg/m3");
    requireSimulationNear(failures, "cancelled momentum", whole.momentumKilogramMetersPerSecond.coordinateZ, 0, 1e-12,
                          "kg m/s");
    requireSimulationCondition(failures, whole.contributions.size() == 12, "independent contributions retained");
    for (const auto height : {0.125, 0.875}) {
        const auto sample = readPosition(current, {0.5, 0.5, height}).value().material.value();
        requireSimulationNear(failures, "layer velocity", sample.velocityMetersPerSecond.coordinateZ,
                              height < 0.5 ? -2 : 2, 1e-13, "m/s");
        requireSimulationNear(failures, "layer density", sample.densityKilogramsPerCubicMeter, 3000, 1e-10, "kg/m3");
    }
    requireSimulationCondition(failures, !readPosition(current, {0.5, 0.5, 0.5}).value().material, "empty center");
    checkBoundaries(failures, current);
    const auto section = readSection(current, frontSection(1, 0.5)).value();
    checkGap(failures, section);
    layout.coverage = {{-100, -100, -100}, {100, 100, 100}};
    for (double spacing : {2.0, 0.5, 0.3}) {
        layout.cellWidthMeters = spacing;
        const auto rebuilt = rebuildIndex(current, layout).value();
        requireSimulationCondition(failures,
                                   rebuilt->fields == whole.fields &&
                                       readSection(rebuilt, section.plane).value().patches == section.patches,
                                   "reindex leaves material fields and cut intact");
        checkBoundaries(failures, rebuilt);
        for (double start : {0.0, 0.5}) {
            const auto part = readVolume(rebuilt, {{start, 0, 0}, {start + 0.5, 1, 1}}).value();
            requireSimulationNear(failures, "vertical half", totalMassKilograms(part), 750, 1e-10, "kg");
            requireSimulationNear(failures, "vertical half", part.internalEnergyJoules, 2.5e6, 1e-7, "J");
        }
        const auto shifted = planetBox({{-6300000, 10, 1}, {-6299999, 11, 2}}, {6300000, -10, -1});
        requireSimulationCondition(failures, readVolume(rebuilt, shifted).value().components == whole.components,
                                   "local origin leaves composition unchanged");
    }
    checkMixtureTotals(failures, current);
    checkRejections(failures, current, points);
    const auto replaced = commitMatter(current, separatedLayers(true), controlLayout);
    const auto filled = readVolume(current, unitCube).value();
    requireSimulationCondition(failures,
                               replaced && readPosition(current, {0.5, 0.5, 0.5}).value().material &&
                                   readSection(current, section.plane).value().patches != section.patches &&
                                   whole.fields->revision == 1 && filled.fields->revision == 3,
                               "filled cube differs, retained reading still references original revision");
    requireSimulationNear(failures, "filled cube mean density", meanDensityKilogramsPerCubicMeter(filled), 1500, 1e-10,
                          "kg/m3");
    return failures;
}
} // namespace derivean::simulation::test
