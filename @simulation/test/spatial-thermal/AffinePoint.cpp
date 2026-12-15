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
    // Centroid of tetrahedron(6) is x = 1.5 m, volume = 6 m^3, mean density = 1/6 kg/m^3.
    // Mean internal energy U = 2.0e6 J (T = 1800 K, f = 0.5), gradient d(u*rho)/dx = 100000 J/m^4 -> du/dx = 600000
    // J/(kg m):
    //   x = 0.5: u = 1.4e6 J/kg -> T = 1400 K, f = 0.0
    //   x = 2.0: u = 2.3e6 J/kg -> T = 1860 K? Wait: at 1850 K, u = 1.85e6 + 4e5 = 2.25e6 J/kg!
    //   Use gradient 50000 J/m^4 -> du/dx = 300000 J/(kg m), mean U = 2.0e6 J:
    //   x = 0.5: u = 1.7e6 J/kg -> T = 1700 K, f = 0.0
    //   x = 1.5: u = 2.0e6 J/kg -> T = 1800 K, f = 0.5
    //   x = 2.0: u = 2.15e6 J/kg -> T = 1750 + (2.15e6 - 1.75e6)/5000 = 1830 K, f = 0.8
    //   x = 3.5: u = 2.6e6 J/kg -> T = 2200 K, f = 1.0
    //   x = 5.5: u = 3.2e6 J/kg? Wait: at T = 3000 K, u = 3.4e6 J/kg. Use gradient 100000 J/m^4 -> du/dx = 600000 J/(kg
    //   m): x = 0.5: u = 1.4e6 J/kg -> T = 1400 K, f = 0.0 x = 1.75: u = 2.15e6 J/kg -> T = 1830 K, f = 0.8 x = 3.0: u
    //   = 2.9e6 J/kg -> T = 2500 K, f = 1.0 x = 5.0: u = 4.1e6 J/kg -> T = 3700 K > 3000 K (unsupported)!
    std::array point{
        world::MaterialPointInput{
            tetrahedron(6), {{firstComponent, 1.0}}, 2.0e6, {}, {{internalEnergy, 0, {100000, 0, 0}}}},
    };
    const double expectedPressure = exactControlPressurePascals(1.0, 0.0, 6.0);
    const std::array states{recover(point.front())};
    const auto view = world::makeMatterView(point, 6, layout).value();
    const MaterialStates material{view->fields, states};
    for (const auto& [coordinate, expectedTemperature, expectedLiquid] :
         std::array{std::array{0.5, 1400.0, 0.0}, std::array{1.75, 1830.0, 0.8}, std::array{3.0, 2500.0, 1.0}}) {
        const auto sample = world::readPosition(view, {coordinate, 0.25, 0.25}).value();
        const auto state = readThermalPoint(sample, material, laws).value().value();
        requireSimulationNear(failures, "Local affine energy inversion at fixed uniform density",
                              state.temperatureKelvin, expectedTemperature, 1e-8, "K");
        requireSimulationNear(failures, "Local pressure at fixed uniform density", state.pressurePascals,
                              expectedPressure, 1e-6, "Pa");
        requireSimulationNear(failures, "Phase before, during and after melting",
                              state.liquidComponents.at(0).kilogramsPerCubicMeter, expectedLiquid / 6.0, 1e-12,
                              "kg/m³");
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
                              movingVolume->massWeightedTemperatureKelvin.value(), 1800.0, 1e-8, "K");
    }

    point.front().components.front().kilograms = 1.125;
    point.front().internalEnergyJoules = 1.8e6;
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
