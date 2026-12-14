#include "SimulationTestSupport.hpp"
#include "matter-query/fn/ReadMatter.hpp"
#include "spatial-thermal/Control.hpp"
#include "spatial-thermal/fn/ReadThermalPoint.hpp"

namespace derivean::simulation::test {
using namespace spatialThermalControl;
using simulation::spatialThermal::MaterialStates;
using simulation::spatialThermal::readThermalPoint;
using simulation::spatialThermal::readThermalVolume;

int runSpatialThermalAffineTests() {
    int failures = 0;
    using enum world::MaterialFieldQuantity;
    std::array point{
        world::MaterialPointInput{tetrahedron(6), {{firstComponent, 1}}, 0, {}, {{internalEnergy, 0, {100000, 0, 0}}}},
    };
    const std::array states{recover(point.front())};
    const auto view = world::makeMatterView(point, 6, layout).value();
    const MaterialStates material{view->fields, states};
    for (const auto& [coordinate, expectedTemperature, expectedLiquid] :
         std::array{std::array{0.5, 1200.0, 0.0}, std::array{2.0, 1800.0, 0.75}, std::array{3.0, 2300.0, 1.0}}) {
        const auto sample = world::readPosition(view, {coordinate, 0.25, 0.25}).value();
        const auto state = readThermalPoint(sample, material, laws).value().value();
        requireSimulationNear(failures, "Local affine energy inversion at fixed uniform density",
                              state.temperatureKelvin, expectedTemperature, 1e-8, "K");
        requireSimulationNear(failures, "Local pressure at fixed uniform density", state.pressurePascals, 2e6, 1e-6,
                              "Pa");
        requireSimulationNear(failures, "Phase before, during and after melting",
                              state.liquidComponents.at(0).kilogramsPerCubicMeter, expectedLiquid / 6, 1e-12, "kg/m³");
    }
    const auto unsupported = world::readPosition(view, {5, 0.125, 0.125}).value();
    const auto unsupportedThermal = readThermalPoint(unsupported, material, laws);
    requireSimulationCondition(failures, !unsupportedThermal && unsupportedThermal.error().contains("local S04 state"),
                               "A sample above the temperature domain fails with its local S04 reason");
    const auto affineVolume = readThermalVolume(view, wholeBox, material);
    requireSimulationCondition(
        failures, !affineVolume && affineVolume.error().contains("affine component mass or internal energy"),
        "An affine phase profile cannot use its aggregate S04 state for the box");
    const auto adjacent = readThermalVolume(view, {{-6, -1, -1}, {0, 2, 3}}, material);
    requireSimulationCondition(failures, adjacent && adjacent->matter.occupiedCubicMeters == 0,
                               "An affine element touching only the box boundary does not invalidate vacuum");

    point.front().fieldGradients = {{momentumX, 0, {1, 0, 0}}};
    const auto moving = world::makeMatterView(point, 6, layout).value();
    const auto movingVolume = readThermalVolume(moving, {{0, -1, -1}, {1.5, 2, 3}}, {moving->fields, states});
    requireSimulationCondition(failures,
                               movingVolume && movingVolume->matter.momentumKilogramMetersPerSecond.coordinateX < 0,
                               "A momentum-only gradient changes the clipped momentum");
    if (movingVolume) {
        requireSimulationNear(failures, "Motion is not part of local internal energy",
                              movingVolume->massWeightedTemperatureKelvin.value(), 1800, 1e-8, "K");
    }

    point.front().components.front().kilograms = 1.125;
    point.front().internalEnergyJoules = 1800000;
    point.front().fieldGradients = {{componentMass, firstComponent, {0.125, 0, 0}},
                                    {internalEnergy, 0, {200000, 0, 0}}};
    const auto diminishing = world::makeMatterView(point, 6, layout).value();
    const std::array diminishingStates{recover(point.front())};
    const auto emptyTrace = world::readPosition(diminishing, {0, 0.25, 0.25}, {1, 0, 0}).value();
    const auto emptyThermal = readThermalPoint(emptyTrace, {diminishing->fields, diminishingStates}, laws);
    requireSimulationCondition(failures,
                               emptyTrace.material && emptyTrace.sample &&
                                   emptyTrace.sample->densityKilogramsPerCubicMeter == 0 && emptyThermal &&
                                   !*emptyThermal,
                               "Owned zero-density trace carries no local thermal state");
    return failures;
}
} // namespace derivean::simulation::test
