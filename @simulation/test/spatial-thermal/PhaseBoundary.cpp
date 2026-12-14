#include "SimulationTestSupport.hpp"
#include "matter-query/fn/ReadMatter.hpp"
#include "spatial-thermal/Control.hpp"
#include "spatial-thermal/fn/ReadThermalPoint.hpp"

namespace derivean::simulation::test {
namespace {
using namespace spatialThermalControl;
using simulation::spatialThermal::MaterialStates;
using simulation::spatialThermal::readThermalPoint;
using simulation::spatialThermal::readThermalVolume;

void checkBox(int& failures, const world::MatterView& view, const MaterialStates& material, world::SpaceBox box,
              double solidFraction, double mixedFraction) {
    const auto result = readThermalVolume(view, box, material);
    if (!result) {
        requireSimulationCondition(failures, false, result.error().c_str());
        return;
    }
    const double mass = solidFraction + 1.4 * mixedFraction;
    const double volume = 6 * (solidFraction + mixedFraction);
    requireSimulationCondition(failures,
                               result->matter.fields == view->fields && result->matter.contributions.size() == 2,
                               "Both tetrahedra contribute to the same committed query");
    requireSimulationNear(failures, "Occupied volume excludes surrounding vacuum", result->matter.occupiedCubicMeters,
                          volume, 1e-13, "m³");
    requireSimulationNear(failures, "First component remains separate", result->matter.components.at(0).kilograms,
                          solidFraction + 0.9 * mixedFraction, 1e-13, "kg");
    requireSimulationNear(failures, "Second component remains separate", result->matter.components.at(1).kilograms,
                          0.5 * mixedFraction, 1e-13, "kg");
    requireSimulationNear(failures, "Signed internal energy balance", result->matter.internalEnergyJoules,
                          -200000 * solidFraction + 3680000 * mixedFraction, 1e-8, "J");
    requireSimulationNear(failures, "Material density omits vacuum",
                          world::occupiedMeanDensityKilogramsPerCubicMeter(result->matter).value(), mass / volume,
                          1e-14, "kg/m³");
    requireSimulationNear(failures, "First component mass fraction across a box",
                          world::massFraction(result->matter, firstComponent).value(),
                          (solidFraction + 0.9 * mixedFraction) / mass, 1e-14, "kg/kg");
    requireSimulationNear(failures, "Mass-weighted temperature", result->massWeightedTemperatureKelvin.value(),
                          (1600 * solidFraction + 1800 * 1.4 * mixedFraction) / mass, 1e-8, "K");
    requireSimulationNear(failures, "Pressure weighted by occupied volume",
                          result->volumeWeightedPressurePascals.value(),
                          (2e6 * solidFraction + 3e6 * mixedFraction) / (solidFraction + mixedFraction), 1e-6, "Pa");
    requireSimulationNear(failures, "Clipped liquid mass includes only the locally melted phase",
                          result->liquidComponents.at(0).kilograms, 0.45 * mixedFraction, 1e-11, "kg");
    requireSimulationCondition(failures,
                               result->liquidComponents.at(1).component == secondComponent &&
                                   result->liquidComponents.at(1).kilograms == 0,
                               "Second component has no liquid phase");
}

void checkInterface(int& failures, const world::MatterView& view, const MaterialStates& material) {
    const world::Vector3Double position{0, 0.25, 0.25};
    const auto solid = world::readPosition(view, position, {-1, 0, 0}).value();
    const auto mixed = world::readPosition(view, position, {1, 0, 0}).value();
    const auto solidThermal = readThermalPoint(solid, material, laws).value().value();
    const auto mixedThermal = readThermalPoint(mixed, material, laws).value().value();
    requireSimulationNear(failures, "Solid side surface trace", solidThermal.temperatureKelvin, 1600, 1e-8, "K");
    requireSimulationNear(failures, "Mixture side surface trace", mixedThermal.temperatureKelvin, 1800, 1e-8, "K");
    requireSimulationNear(failures, "Mixture side liquid density",
                          mixedThermal.liquidComponents.at(0).kilogramsPerCubicMeter, 0.45 / 6, 1e-12, "kg/m³");
    requireSimulationNear(failures, "Mixture side bulk density", mixed.sample->densityKilogramsPerCubicMeter, 1.4 / 6,
                          1e-14, "kg/m³");
}

void checkUnsupportedSource(int& failures, const world::MatterView& view, const MaterialStates& material) {
    // Equal revision numbers are legal in distinct world sessions.
    auto replaced = std::make_shared<world::MatterSnapshot>(*view);
    replaced->fields = std::make_shared<world::MaterialFields>(*view->fields);
    auto staleBox = readThermalVolume(replaced, wholeBox, material);
    requireSimulationCondition(failures, !staleBox && staleBox.error().contains("same committed S01 fields"),
                               "Volume read refuses an old column even at the same numeric revision");
    auto replacedPoint = world::readPosition(replaced, {1, 0.25, 0.25}).value();
    auto stalePoint = readThermalPoint(replacedPoint, material, laws);
    requireSimulationCondition(failures, !stalePoint && stalePoint.error().contains("same committed S01 fields"),
                               "Point read refuses an old column even at the same numeric revision");
    const std::array swapped{material.states[1], material.states[0]};
    requireSimulationCondition(failures, !readThermalVolume(view, wholeBox, {view->fields, swapped}),
                               "Reject two distinguishable inventories indexed in the wrong order");
    auto notOccupied = swapped;
    std::swap(notOccupied[0], notOccupied[1]);
    notOccupied[1].purpose = EvaluationPurpose::condensedReference;
    requireSimulationCondition(failures, !readThermalVolume(view, wholeBox, {view->fields, notOccupied}),
                               "A reference equilibrium cannot certify an occupied volume");
}
} // namespace

int runSpatialThermalTests() {
    int failures = 0;
    const std::array points{
        world::MaterialPointInput{tetrahedron(-6), {{firstComponent, 1}}, -200000, {}},
        world::MaterialPointInput{tetrahedron(6), {{firstComponent, 0.9}, {secondComponent, 0.5}}, 3680000, {}},
    };
    const auto assembled = world::makeMatterView(points, 6, layout);
    if (!assembled) {
        requireSimulationCondition(failures, false, assembled.error().c_str());
        return failures;
    }
    const auto& view = *assembled;
    const std::array states{recover(points[0]), recover(points[1])};
    const MaterialStates material{view->fields, states};
    checkBox(failures, view, material, wholeBox, 1, 1);
    checkBox(failures, view, material, {{-3, -1, -1}, {1.5, 2, 3}}, 7.0 / 8, 37.0 / 64);
    const auto oneElement = readThermalVolume(view, {{0, -1, -1}, {1.75, 2, 3}}, material).value();
    requireSimulationCondition(failures,
                               oneElement.massWeightedTemperatureKelvin == states[1].temperatureKelvin &&
                                   oneElement.volumeWeightedPressurePascals == states[1].pressurePascals,
                               "A clipped box entirely within one piece preserves its exact S04 intensives");
    checkInterface(failures, view, material);
    checkUnsupportedSource(failures, view, material);

    const auto vacuum = readThermalVolume(view, {{-6, 2, -1}, {6, 3, 3}}, material).value();
    requireSimulationCondition(failures,
                               vacuum.matter.occupiedCubicMeters == 0 && vacuum.matter.components.empty() &&
                                   vacuum.matter.internalEnergyJoules == 0 && vacuum.liquidComponents.empty() &&
                                   !vacuum.massWeightedTemperatureKelvin && !vacuum.volumeWeightedPressurePascals,
                               "A box touching only the boundary is vacuum");
    const auto vacuumPoint = world::readPosition(view, {0, 3, 1}).value();
    const auto vacuumThermal = readThermalPoint(vacuumPoint, material, laws);
    requireSimulationCondition(failures, vacuumThermal && !*vacuumThermal,
                               "Vacuum has no point temperature or pressure");

    const std::array combined{world::ComponentMass{firstComponent, 1.9}, world::ComponentMass{secondComponent, 0.5}};
    const auto mixedAcrossTheBoundary = thermodynamics::recoverFromVolumeAndEnergy(combined, laws, 12, 3480000).value();
    requireSimulationNear(failures, "Control with incorrectly re-equilibrated box inventory differs from 0.45 kg",
                          mixedAcrossTheBoundary.components.at(0).liquidMassKilograms, 0.679166666666667, 1e-11, "kg");
    return failures;
}
} // namespace derivean::simulation::test
