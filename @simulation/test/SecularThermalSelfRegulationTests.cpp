#include "PlanetConservationChecks.hpp"
#include "SimulationTestSupport.hpp"
#include "planet-chronology/constant/PlanetGenerationTime.hpp"
#include "secular-thermal/fn/EvaluateMantleConvectionVelocity.hpp"
#include "secular-thermal/fn/EvaluateMantleEnthalpy.hpp"
#include "secular-thermal/fn/InitializeSecularThermalPlanet.hpp"
#include "secular-thermal/fn/StepSecularThermalPlanet.hpp"
#include "secular-thermal/fn/SummarizeSecularThermalPlanet.hpp"
#include "secular-thermal/schema/MantleConvectionWorkspace.hpp"
#include "sphere/constant/PlanetaryGridResolution.hpp"

#include <cmath>
#include <cstdio>

namespace derivean::simulation::test {

void verifyThermalSelfRegulation(int& failureCount) {
    using namespace secularThermal;
    constexpr double fullAgeSeconds = chronology::planetGenerationYears * chronology::secondsPerJulianYear;
    const auto buildShiftedYearZeroPlanet = [](double temperatureShiftKelvin) {
        auto state = initializeSecularThermalPlanet({.subdivisionLevel = sphere::coarsePostImpactSubdivisionLevel});
        const double mantleColumnMass = mantleTotalMassKilograms / state.grid->totalSurfaceAreaSquareMeters;
        const double upperMass = upperMantleMassFraction * mantleColumnMass;
        const double lowerMass = lowerMantleMassFraction * mantleColumnMass;
        for (auto& cell : state.cells) {
            cell.mantlePotentialTemperatureKelvin += temperatureShiftKelvin;
            cell.lowerMantlePotentialTemperatureKelvin += temperatureShiftKelvin;
            cell.upperMantleColumnEnthalpyJoulesPerSquareMeter =
                computeMantleColumnEnthalpyJoulesPerSquareMeter(cell.mantlePotentialTemperatureKelvin, upperMass);
            cell.lowerMantleColumnEnthalpyJoulesPerSquareMeter =
                computeMantleColumnEnthalpyJoulesPerSquareMeter(cell.lowerMantlePotentialTemperatureKelvin, lowerMass);
            cell.mantleColumnEnthalpyJoulesPerSquareMeter =
                cell.upperMantleColumnEnthalpyJoulesPerSquareMeter + cell.lowerMantleColumnEnthalpyJoulesPerSquareMeter;
            cell.mantleMeltFraction = computeMantleMeltFraction(cell.mantlePotentialTemperatureKelvin);
            cell.geothermalHeatFluxWattsPerSquareMeter = computeMantleGeothermalHeatFluxWattsPerSquareMeter(
                cell.mantlePotentialTemperatureKelvin, cell.surfaceTemperatureKelvin, cell.mantleMeltFraction);
            cell.mantleDynamicViscosityPascalSeconds =
                computeMantleDynamicViscosityPascalSeconds(cell.mantlePotentialTemperatureKelvin);
        }
        MantleConvectionWorkspace workspace{};
        state.lastAdvanceSucceeded = solveMantleConvectionVelocityField(state, workspace);
        summarizeSecularThermalPlanet(state, true);
        return state;
    };

    // Temperature-dependent viscosity self-regulation (Tozer 1972): verify exact +/-150 K Year-0 offsets in both
    // shells, hotter-state heat-loss response, and >10x damping of the initial 300 K gap by 4.568 Gyr.
    const auto baselineYearZero =
        initializeSecularThermalPlanet({.subdivisionLevel = sphere::coarsePostImpactSubdivisionLevel});
    auto colderState = buildShiftedYearZeroPlanet(-150.0);
    auto hotterState = buildShiftedYearZeroPlanet(+150.0);
    const double initialUpperGapKelvin =
        hotterState.meanMantlePotentialTemperatureKelvin - colderState.meanMantlePotentialTemperatureKelvin;
    const double initialLowerGapKelvin =
        hotterState.meanLowerMantlePotentialTemperatureKelvin - colderState.meanLowerMantlePotentialTemperatureKelvin;
    const auto matchesOffset = [](double shifted, double baseline, double expectedOffset) {
        return std::abs((shifted - baseline) - expectedOffset) < 1.0e-9;
    };
    const bool initialPerturbationVerified =
        matchesOffset(colderState.meanMantlePotentialTemperatureKelvin,
                      baselineYearZero.meanMantlePotentialTemperatureKelvin, -150.0) &&
        matchesOffset(hotterState.meanMantlePotentialTemperatureKelvin,
                      baselineYearZero.meanMantlePotentialTemperatureKelvin, +150.0) &&
        matchesOffset(colderState.meanLowerMantlePotentialTemperatureKelvin,
                      baselineYearZero.meanLowerMantlePotentialTemperatureKelvin, -150.0) &&
        matchesOffset(hotterState.meanLowerMantlePotentialTemperatureKelvin,
                      baselineYearZero.meanLowerMantlePotentialTemperatureKelvin, +150.0) &&
        std::abs(initialUpperGapKelvin - 300.0) < 1.0e-9 && std::abs(initialLowerGapKelvin - 300.0) < 1.0e-9 &&
        hotterState.totalGeothermalPowerWatts > baselineYearZero.totalGeothermalPowerWatts &&
        baselineYearZero.totalGeothermalPowerWatts > colderState.totalGeothermalPowerWatts;

    const bool bothPerturbedAdvanced = colderState.lastAdvanceSucceeded && hotterState.lastAdvanceSucceeded &&
                                       advanceSecularThermalPlanet(colderState, fullAgeSeconds) &&
                                       advanceSecularThermalPlanet(hotterState, fullAgeSeconds);
    const double finalUpperGapKelvin =
        std::abs(hotterState.meanMantlePotentialTemperatureKelvin - colderState.meanMantlePotentialTemperatureKelvin);
    const double finalLowerGapKelvin = std::abs(hotterState.meanLowerMantlePotentialTemperatureKelvin -
                                                colderState.meanLowerMantlePotentialTemperatureKelvin);
    if (currentTest.verbose) {
        std::printf(
            "[secular-validation] +/-150 K perturbation (Tozer 1972) -> 4.568 Gyr gap = %.2f K upper / %.2f K lower "
            "(cold=%.1f K, hot=%.1f K)\n",
            finalUpperGapKelvin, finalLowerGapKelvin, colderState.meanMantlePotentialTemperatureKelvin,
            hotterState.meanMantlePotentialTemperatureKelvin);
    }
    requireSimulationCondition(
        failureCount,
        initialPerturbationVerified && bothPerturbedAdvanced && finalUpperGapKelvin < 0.1 * initialUpperGapKelvin &&
            finalLowerGapKelvin < 0.1 * initialLowerGapKelvin && hasConservativeMantleEvolution(colderState) &&
            hasConservativeMantleEvolution(hotterState),
        "Tozer (1972) viscosity self-regulation damps verified +/-150 K Year-0 perturbation by >10x at 4.568 Gyr");
}

} // namespace derivean::simulation::test
