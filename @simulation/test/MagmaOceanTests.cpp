#include "SimulationTestSupport.hpp"
#include "magma/fn/InitializeMagmaOcean.hpp"
#include "magma/fn/ReferenceSilicate.hpp"
#include "planet/fn/PlanetState.hpp"

#include <algorithm>
#include <cmath>
#include <limits>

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

// Independently bound the liquidus across the entire pressure range.
// Each increasing interval in the adiabat uses its lower endpoint.
// The liquidus quadratics use their maximum in the interval.
void checkLiquidColumn(int& failures) {
    double requiredKelvin = 0.0;
    for (int step = 0; step < 1400; ++step) {
        const double lower = step * 0.1;
        const double upper = (step + 1) * 0.1;
        const double peak = std::clamp(50.810 / (2.0 * 0.185), lower, upper);
        const double liquidus = step < 225 ? 2014.497 + 37.743 * upper - 0.472 * upper * upper
                                           : 1803.547 + 50.810 * peak - 0.185 * peak * peak;
        requiredKelvin = std::max(requiredKelvin, liquidus / std::pow(1.0 + lower / 50.0, 0.375));
    }
    requireSimulationCondition(failures, requiredKelvin < 3337.0,
                               "Entire initial column clears the peridotite liquidus");
}

} // namespace

int runMagmaMaterialTests() {
    int failures = 0;
    // Independent points on either side of the phase interval and at both boundaries.
    checkReferenceSilicate(failures, -100000.0, 1293.811, 0.0);
    checkReferenceSilicate(failures, 0.0, 1393.811, 0.0);
    checkReferenceSilicate(failures, 510343.0, 1704.154, 0.5);
    checkReferenceSilicate(failures, 1020686.0, 2014.497, 1.0);
    checkReferenceSilicate(failures, 2606189.0, 3600.0, 1.0);
    requireSimulationCondition(failures,
                               !magma::evaluateReferenceSilicate(0.0, 10.0) &&
                                   !magma::evaluateReferenceSilicate(1.0, -2.0e6) &&
                                   !magma::evaluateReferenceSilicate(1.0, std::numeric_limits<double>::quiet_NaN()),
                               "Reject zero mass, negative absolute temperature and invalid enthalpy");
    checkLiquidColumn(failures);
    return failures;
}

int runMagmaOceanTests() {
    int failures = 0;
    for (const auto level : {4U, 5U}) {
        const auto initial = planet::initializePlanet({.seed = 42, .subdivisionLevel = level});
        if (!initial || !initial->magmaOcean) {
            requireSimulationCondition(failures, false, "Missing initial silicate inventory");
            continue;
        }
        const auto& grid = *initial->grid;
        const auto& ocean = *initial->magmaOcean;
        const auto rotated = magma::initializeMagmaOcean(grid, 43);
        const auto repeated = magma::initializeMagmaOcean(grid, 42);
        if (!rotated || !repeated || ocean.cells.size() != grid.totalCellCount ||
            rotated->cells.size() != grid.totalCellCount || repeated->cells.size() != grid.totalCellCount) {
            requireSimulationCondition(failures, false, "All native cells initialized");
            continue;
        }
        bool reproducible = true;
        bool changed = false;
        bool valid = true;
        double totalMass = 0.0;
        double totalEnthalpy = 0.0;
        for (std::size_t index = 0; index < ocean.cells.size(); ++index) {
            const auto& cell = ocean.cells[index];
            totalMass += cell.silicateMassKilograms;
            totalEnthalpy += cell.enthalpyJoules;
            reproducible &= repeated->cells[index].enthalpyJoules == cell.enthalpyJoules &&
                            rotated->cells[index].silicateMassKilograms == cell.silicateMassKilograms;
            changed |= rotated->cells[index].enthalpyJoules != cell.enthalpyJoules;
            valid &= cell.meltFraction == 1.0 && cell.potentialTemperatureKelvin >= 3380.0 &&
                     cell.potentialTemperatureKelvin <= 3820.0 &&
                     std::abs(cell.silicateMassKilograms / 4.0301e24 -
                              grid.cellAreasSquareMeters[index] / grid.totalSurfaceAreaSquareMeters) < 1.0e-15;
        }
        requireSimulationCondition(failures, valid && changed && reproducible,
                                   "Seed rotates identical molten inventory");
        requireSimulationNear(failures, "Silicate mass", totalMass / 4.0301e24, 1.0, 1.0e-11, "relative");
        requireSimulationNear(failures, "Enthalpy above solidus", totalEnthalpy / 1.05032022889e31, 1.0, 1.0e-11,
                              "relative");
        requireSimulationNear(failures, "Seed preserves enthalpy", rotated->enthalpyJoules / totalEnthalpy, 1.0,
                              1.0e-11, "relative");
        requireSimulationNear(failures, "Mass-weighted potential temperature", ocean.meanPotentialTemperatureKelvin,
                              3600.0, 1.0e-7, "K");
        const auto afterTick = planet::advancePlanet(*initial, {1.0});
        requireSimulationCondition(failures, afterTick && afterTick->magmaOcean == initial->magmaOcean,
                                   "A time step shares the immutable initial inventory");
    }
    return failures;
}

} // namespace derivean::simulation::test
