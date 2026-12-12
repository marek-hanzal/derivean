#include "SimulationTestSupport.hpp"
#include "formation/fn/BuildPreImpactState.hpp"
#include "magma/fn/ReferenceSilicate.hpp"
#include "planet/fn/InitializePlanetMaterials.hpp"
#include "planet/fn/SolvePlanetInterior.hpp"
#include "sphere/fn/BuildVoronoiSphereGrid.hpp"

#include <algorithm>
#include <cmath>
#include <limits>
#include <numeric>

namespace derivean::simulation::test {

namespace {

void checkReferenceSilicate(int& failures, double specificEnthalpy, double expectedTemperature, double expectedMelt) {
    constexpr double massKilograms = 5.0;
    const auto cell = magma::evaluateReferenceSilicate(massKilograms, specificEnthalpy * massKilograms);
    requireSimulationCondition(failures, cell.has_value(), "Finite mass and reference enthalpy");
    if (cell) {
        requireSimulationNear(failures, "Temperature from enthalpy", cell->potentialTemperatureKelvin,
                              expectedTemperature, 1.0e-9, "K");
        requireSimulationNear(failures, "Equilibrium melt fraction", cell->meltFraction, expectedMelt, 1.0e-12, "1");
    }
}

} // namespace

int runMagmaMaterialTests() {
    int failures = 0;
    // Independent points on either side of the phase interval and at both boundaries.
    checkReferenceSilicate(failures, -100000.0, 1293.811, 0.0);
    checkReferenceSilicate(failures, 0.0, 1393.811, 0.0);
    checkReferenceSilicate(failures, 510343.0, 1704.154, 0.5);
    checkReferenceSilicate(failures, 1020686.0, 2014.497, 1.0);
    checkReferenceSilicate(failures, 4302677.21, 3600.0, 1.0);
    requireSimulationCondition(failures,
                               !magma::evaluateReferenceSilicate(0.0, 10.0) &&
                                   !magma::evaluateReferenceSilicate(1.0, -2.0e6) &&
                                   !magma::evaluateReferenceSilicate(1.0, std::numeric_limits<double>::quiet_NaN()),
                               "Reject zero mass, negative absolute temperature and invalid enthalpy");
    return failures;
}

int runMagmaOceanTests() {
    int failures = 0;
    const auto history = formation::buildPreImpactState(42, 5.9722e24);
    const auto solution = history ? planet::solvePlanetInterior(*history) : std::nullopt;
    if (!solution) {
        requireSimulationCondition(failures, false, "Solve the coupled planet radius and gas partition");
        return failures;
    }
    // Independent radial solve using the gas pressure and mass for seed 42.
    requireSimulationNear(failures, "Hydrostatic radius", solution->radiusMeters, 6827875.60436, 0.001, "m");
    const auto grid = sphere::buildVoronoiSphereGridForSubdivisionLevel(1, solution->radiusMeters);
    const auto materials = planet::initializePlanetMaterials(grid, *solution);
    if (!materials) {
        requireSimulationCondition(failures, false, "Missing initial silicate inventory");
        return failures;
    }
    const auto& ocean = materials->magmaOcean;
    const auto& gas = materials->atmosphere.elements;
    const auto& core = materials->liquidCore.elements;
    const double gasMass = std::accumulate(gas.begin(), gas.end(), 0.0);
    const double coreMass = std::accumulate(core.begin(), core.end(), 0.0);
    const double retainedMass = 4.0301e24 - gasMass;
    for (std::size_t index = 0; index < ocean.elements.size(); ++index) {
        const double silicate = history->target.silicateElements[index] + history->impactor.silicateElements[index];
        const double metal = history->target.metalElements[index] + history->impactor.metalElements[index];
        requireSimulationNear(failures, chemistry::elementNames[index], ocean.elements[index] + gas[index], silicate,
                              1e-11 * silicate, "kg");
        requireSimulationCondition(failures, core[index] == metal, "Metal inventory preserved across the origin");
    }
    bool valid = ocean.cells.size() == grid.totalCellCount;
    double totalMass = 0.0;
    double totalEnthalpy = 0.0;
    for (std::size_t index = 0; index < ocean.cells.size(); ++index) {
        const auto& cell = ocean.cells[index];
        totalMass += cell.silicateMassKilograms;
        totalEnthalpy += cell.enthalpyJoules;
        valid &= std::accumulate(cell.elements.begin(), cell.elements.end(), 0.0) == cell.silicateMassKilograms &&
                 cell.upperLayerBuoyancyMetersPerSecondSquared == 0.0 &&
                 std::abs(cell.silicateMassKilograms / ocean.silicateMassKilograms -
                          grid.cellAreasSquareMeters[index] / grid.totalSurfaceAreaSquareMeters) < 1.0e-15;
    }
    requireSimulationCondition(failures, valid,
                               "Unforced reference carries the inherited inventory on the native grid");
    requireSimulationNear(failures, "Silicate mass", totalMass / retainedMass, 1.0, 1.0e-11, "relative");
    requireSimulationNear(failures, "Liquid core", coreMass / 1.9421e24, 1.0, 1.0e-12, "relative");
    requireSimulationNear(failures, "Planet mass", (coreMass + totalMass + gasMass) / 5.9722e24, 1.0, 1.0e-11,
                          "relative");
    requireSimulationNear(failures, "Enthalpy above solidus", totalEnthalpy / (4302677.21 * retainedMass), 1.0, 1.0e-11,
                          "relative");
    requireSimulationNear(failures, "Mass-weighted potential temperature", ocean.meanPotentialTemperatureKelvin, 3600.0,
                          1.0e-7, "K");
    return failures;
}

} // namespace derivean::simulation::test
