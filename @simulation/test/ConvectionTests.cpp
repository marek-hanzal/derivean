#include "SimulationTestSupport.hpp"
#include "convection/fn/FaceTransport.hpp"
#include "convection/fn/MixMantle.hpp"
#include "convection/fn/MixingLength.hpp"
#include "magma/fn/ReferenceSilicate.hpp"
#include "mantle-solve/fn/LayeredSystem.hpp"

#include <array>
#include <cmath>
#include <numbers>

namespace derivean::simulation::test {

int runConvectionTests() {
    using namespace convection;
    int failures = 0;
    // Independent mid-mantle molecular dynamics result, Karki & Stixrude, Fig. 3.
    requireSimulationNear(failures, "Liquid MgSiO3 at 70 GPa and 4000 K", std::exp(liquidLogViscosity(70.0e9, 4000.0)),
                          0.048, 0.010, "Pa s");
    requireSimulationNear(failures, "Geometric mean at critical melt fraction",
                          dynamicViscosityPascalSeconds(0.4, std::log(0.1)), 1.0e10, 0.001, "Pa s");
    // length 2 m and kinematic viscosity 1 m²/s give a crossover at (9/8)*18/16.
    for (double driving : {-1.0, 0.0}) {
        requireSimulationCondition(failures, mixingSpeedMetersPerSecond(driving, 2.0, 1.0) == 0.0,
                                   "No overturn in stable or neutral layers");
    }
    requireSimulationNear(failures, "Stokes limit", mixingSpeedMetersPerSecond(0.5625, 2.0, 1.0), 0.25, 1e-14, "m/s");
    requireSimulationNear(failures, "Equal speeds at crossover", mixingSpeedMetersPerSecond(81.0 / 64, 2.0, 1.0),
                          0.5625, 1e-14, "m/s");
    requireSimulationNear(failures, "Inertial limit", mixingSpeedMetersPerSecond(4.0, 2.0, 1.0), 1.0, 1e-14, "m/s");

    // Two representable steps in energy cannot resolve the sign of the
    // displaced temperature difference after compression and phase inversion.
    const ExchangeFace face{{1800, 2200}, 0, 3200, 1, 3000, 1e-7, 1000, 1000};
    const double hot = magma::referenceEnthalpyJoulesPerKilogram(3200);
    const double nearNeutral = std::nextafter(std::nextafter(hot, 2 * hot), 2 * hot);
    requireSimulationCondition(failures,
                               exchangePerSquareMeterPerSecond(face, 3200, hot, nearNeutral) == 0 &&
                                   exchangePerSquareMeterPerSecond(face, 3200, hot, hot + 1e-5) > 0,
                               "Unresolved roundoff at neutral stratification cannot mix tracers");

    // Solve the independent three-row balance with boundary masses 1 and
    // middle mass 2. The two faces compete for the same middle reservoir.
    sphere::VoronoiSphereGrid grid;
    grid.totalCellCount = 1;
    auto levels = mantle::makeLevels(grid, 3);
    auto& matrix = levels.front();
    matrix.storage = {1, 2, 1};
    const mantle::Field source{0, 0, 8};
    for (double transfer : {1.0, 1e24}) {
        matrix.above = {0, transfer, transfer};
        matrix.below = {transfer, transfer, 0};
        mantle::Field contents(3);
        if (!mantle::factor(levels, false) || !mantle::solveTransport(levels, source, contents, nullptr)) {
            requireSimulationCondition(failures, false, "Vertical line solve");
            return failures;
        }
        const double middle = 4.0 * transfer / (1.0 + 2.0 * transfer);
        const double upper = middle * transfer / (1.0 + transfer);
        requireSimulationNear(failures, "Top reservoir", contents[0], upper, 1e-14, "J/kg");
        requireSimulationNear(failures, "Middle reservoir", contents[1], middle, 1e-14, "J/kg");
        requireSimulationNear(failures, "Bottom reservoir", contents[2], 8.0 - upper - 2 * middle, 1e-14, "J/kg");
    }
    return failures;
}

int runConvectionIntegrationTests() {
    int failures = 0;
    sphere::VoronoiSphereGrid grid;
    grid.planetRadiusMeters = 4000.0;
    grid.totalCellCount = 1;
    grid.cellAreasSquareMeters = {4.0 * std::numbers::pi * 4000.0 * 4000.0};
    magma::MagmaOcean ocean;
    ocean.referencePotentialTemperatureKelvin = 3000;
    const auto addLayer = [&](double outer, double inner, double localReference, double potentialTemperature,
                              chemistry::Element tracer) {
        auto& layer = ocean.layers.emplace_back();
        auto& shell = layer.shell;
        shell.outerRadiusMeters = outer;
        shell.innerRadiusMeters = inner;
        shell.sampleRadiusMeters = (outer + inner) * 0.5;
        shell.volumeCubicMeters = 4.0 * std::numbers::pi * (outer * outer * outer - inner * inner * inner) / 3.0;
        shell.referenceDensityKilogramsPerCubicMeter = 3000;
        shell.referenceTemperatureKelvin = localReference;
        shell.temperatureResponseToPotentialTemperature = 1;
        shell.gravityMetersPerSecondSquared = 10;
        shell.thermalExpansionPerKelvin = 1e-5;
        const double mass = shell.volumeCubicMeters * 3000;
        layer.cells.push_back({0, 1, 0, 0, 0});
        auto& portion = layer.portions.emplace_back();
        portion.elements[tracer] = mass;
        portion.enthalpyJoules = mass * magma::referenceEnthalpyJoulesPerKilogram(potentialTemperature);
        return mass;
    };
    const double upperMass = addLayer(4000, 3000, 3200, 3000, chemistry::silicon);
    const double lowerMass = addLayer(3000, 1000, 3700, 3100, chemistry::magnesium);
    convection::MantleContinuation step;
    auto stable = ocean;
    stable.layers.back().portions.front().enthalpyJoules = lowerMass * magma::referenceEnthalpyJoulesPerKilogram(2900);
    requireSimulationCondition(failures,
                               convection::mixMantle(stable, grid, {}, {1000.0}, step) &&
                                   stable.layers.back().cells.front().temperatureKelvin >
                                       stable.layers.front().cells.front().temperatureKelvin &&
                                   stable.cells.front().peakConvectiveFluxWattsPerSquareMeter == 0.0,
                               "Adiabatic compression alone cannot overturn a stable pair");

    // For two liquids, d(contrast)/dt = -constant * contrast^(3/2).
    // Compare one short step with its continuous solution. The implicit
    // discrete ratio differs by less than 0.25 * (rate * time)^2.
    const double speed = 250.0 * std::sqrt(0.01 / 1500);
    const double rate = 4.0 * std::numbers::pi * 3000 * 3000 * 3000 * speed * 1000 / 1500;
    const double seconds = 0.01 / (rate * (1.0 / upperMass + 1.0 / lowerMass));
    auto split = ocean;
    step.reset();
    if (!convection::mixMantle(ocean, grid, {}, {seconds}, step)) {
        requireSimulationCondition(failures, false, "Two unequal shells exchange simultaneously");
        return failures;
    }
    const time::SimulationClock cut{0, seconds / 3};
    convection::MantleContinuation partial;
    requireSimulationCondition(
        failures,
        convection::mixMantle(split, grid, {}, cut, partial) &&
            convection::mixMantle(split, grid, cut, {seconds}, partial) &&
            split.layers.front().portions.front().elements == ocean.layers.front().portions.front().elements &&
            split.layers.back().portions.front().enthalpyJoules == ocean.layers.back().portions.front().enthalpyJoules,
        "An intermediate sample cannot remix the two distinct tracers");
    const auto& upper = ocean.layers.front().portions.front();
    const auto& lower = ocean.layers.back().portions.front();
    const double contrast = lower.potentialTemperatureKelvin - upper.potentialTemperatureKelvin;
    requireSimulationNear(failures, "Two-liquid contrast", contrast, 100.0 / (1.005 * 1.005), 0.0025, "K");
    requireSimulationNear(failures, "Tracer follows the same overturn",
                          upper.elements[chemistry::magnesium] / upperMass,
                          (upper.potentialTemperatureKelvin - 3000.0) / 100.0, 1e-13, "1");
    requireSimulationNear(failures, "Conserved deep tracer", ocean.elements[chemistry::magnesium] / lowerMass, 1, 1e-14,
                          "1");
    requireSimulationNear(failures, "Conserved shallow tracer", ocean.elements[chemistry::silicon] / upperMass, 1,
                          1e-14, "1");
    requireSimulationCondition(failures, ocean.layers.back().cells.front().innerFaceExchangeKilogramsPerSecond == 0.0,
                               "No core exchange");
    ocean.layers.front().cells.front().portionCount = 2;
    requireSimulationCondition(failures, !convection::mixMantle(ocean, grid, {}, {1.0}, step),
                               "Reject unsupported inventories instead of erasing a portion");
    // A lower overturn warms the neutral middle reservoir. Its upper
    // interface must participate before the candidate can be published.
    step.reset();
    ocean.layers.clear();
    addLayer(4000, 3000, 3200, 3000, chemistry::silicon);
    addLayer(3000, 2000, 3400, 3000, chemistry::silicon);
    addLayer(2000, 1000, 3700, 3100, chemistry::magnesium);
    requireSimulationCondition(failures,
                               convection::mixMantle(ocean, grid, {}, {1.0}, step) &&
                                   ocean.layers.front().portions.front().elements[chemistry::magnesium] > 0.0,
                               "New instability exchanges material in the same substep");
    step.reset();
    grid.cellDirections.resize(1);
    grid.cellEastTangents.resize(1);
    grid.cellNorthTangents.resize(1);
    auto& invalid = grid.edges.emplace_back();
    invalid.firstCellIndex = 0;
    invalid.secondCellIndex = grid.totalCellCount;
    requireSimulationCondition(failures, !convection::mixMantle(ocean, grid, {}, {}, step),
                               "Reject a missing neighbour before evaluating initial turnover");
    return failures;
}

} // namespace derivean::simulation::test
