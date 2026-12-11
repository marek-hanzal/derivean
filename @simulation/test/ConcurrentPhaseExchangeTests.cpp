#include "PhaseExchangeReference.hpp"
#include "SimulationTestSupport.hpp"
#include "crust-evolution/constant/CrustEvolutionConstants.hpp"
#include "crust-evolution/fn/ApplyCrustLocalProcesses.hpp"
#include "crust-evolution/fn/EvaluateCrustThermalProperties.hpp"
#include "crust-evolution/fn/PrepareCrustSubcycleWorkspace.hpp"
#include "planet-chronology/constant/PlanetGenerationTime.hpp"
#include "secular-thermal/constant/SecularThermalConstants.hpp"
#include "secular-thermal/fn/EvaluateMantleEnthalpy.hpp"

#include <array>
#include <cmath>
#include <cstdio>

namespace derivean::simulation::test {
namespace {

using namespace crustEvolution;
using namespace secularThermal;
using namespace phaseReference;

// Resolve both gross transfers and net thickness to one part per thousand of the cover transition.
constexpr double toleranceMeters = crustVolatileSealingThicknessMeters / 1000.0;
constexpr double referenceToleranceMeters = 1.0e-6;

// A motionless basalt column. Keep the thermal boundary fixed across partitions, while the two
// live reservoirs exchange matter, enthalpy and heat-producing elements. No external heating.
Exchange evolveColumn(int& failureCount, Column initial, int divisions) {
    const auto [thicknessMeters, crustTemperatureKelvin, surfaceTemperatureKelvin, interfaceFluxWattsPerSquareMeter,
                liquidusKelvin] = initial;
    if (liquidusKelvin != modelLiquidusKelvin) {
        requireSimulationCondition(failureCount, false, "Only the independent solver permits liquidus perturbations");
        return {};
    }
    constexpr double areaSquareMeters = 2.0;
    const sphere::VoronoiSphereGrid grid{.totalCellCount = 1,
                                         .totalSurfaceAreaSquareMeters = areaSquareMeters,
                                         .cellAreasSquareMeters = {areaSquareMeters},
                                         .cellInverseAreasPerSquareMeter = {1.0 / areaSquareMeters}};
    CrustPlanetState crust{};
    auto& cell = crust.cells.emplace_back();
    cell.oceanicBasaltMassPerSquareMeter = thicknessMeters * density;
    cell.oceanicBasaltRadiogenicMassPerSquareMeter = initialRadiogenicRatio * cell.oceanicBasaltMassPerSquareMeter;
    cell.crustColumnEnthalpyJoulesPerSquareMeter =
        computeMantleColumnEnthalpyJoulesPerSquareMeter(crustTemperatureKelvin, cell.oceanicBasaltMassPerSquareMeter);
    constexpr double initialAgeSeconds = 1000.0 * chronology::secondsPerJulianYear;
    cell.lithosphereAgeSeconds = initialAgeSeconds;
    refreshDerivedCrustCellProperties(cell);
    refreshCrustTemperatureAndRadiogenicFlux(cell, 0.0);

    const std::array thermal{
        SecularThermalCellState{.mantlePotentialTemperatureKelvin = mantleTemperatureKelvin,
                                .surfaceTemperatureKelvin = surfaceTemperatureKelvin,
                                .mantleMeltFraction = computeMantleMeltFraction(mantleTemperatureKelvin),
                                .mantleToCrustHeatFluxWattsPerSquareMeter = interfaceFluxWattsPerSquareMeter}};
    std::array upperMass{columnMassPerSquareMeter - cell.oceanicBasaltMassPerSquareMeter};
    std::array upperEnthalpy{
        computeMantleColumnEnthalpyJoulesPerSquareMeter(mantleTemperatureKelvin, upperMass.front())};
    std::array upperRadiogenic{columnMassPerSquareMeter - cell.oceanicBasaltRadiogenicMassPerSquareMeter};
    const double initialEnergy = upperEnthalpy.front() + cell.crustColumnEnthalpyJoulesPerSquareMeter;
    MantleCrustThermalCoupling coupling{.upperMantleColumnMassesKilogramsPerSquareMeter = upperMass,
                                        .upperMantleEnthalpiesJoulesPerSquareMeter = upperEnthalpy,
                                        .upperMantleRadiogenicMassesPerSquareMeter = upperRadiogenic};
    double availableKilograms = upperMass.front() * areaSquareMeters;
    CrustSubcycleWorkspace workspace{};
    auto accumulators = prepareCrustStepRateAccumulators(workspace, 1, 0);
    CrustSubcycleRates rates{};
    const double stepSeconds = durationSeconds / divisions;
    char inputs[192];
    std::snprintf(inputs, sizeof(inputs), "Basalt %.6g m, crust %.6g K, surface %.6g K, %.8g W/m², 608.3093 yr / %d",
                  thicknessMeters, crustTemperatureKelvin, surfaceTemperatureKelvin, interfaceFluxWattsPerSquareMeter,
                  divisions);
    for (int step = 1; step <= divisions; ++step) {
        prepareCrustSubcycleWorkspace(workspace, 1);
        workspace.upperSpecificEnthalpy.front() = upperEnthalpy.front() / upperMass.front();
        workspace.upperSpecificRadiogenic.front() = upperRadiogenic.front() / upperMass.front();
        workspace.remainingUpperRadiogenicBudgetKilograms.front() =
            maximumCellRadiogenicExtractionFractionPerSubcycle * upperRadiogenic.front() * areaSquareMeters;
        if (!applyCrustLocalProcessesAndFinalize(
                grid, thermal, makeCrustTransportDeltas(workspace), gravityAcceleration, stepSeconds,
                initialAgeSeconds + step * stepSeconds, availableKilograms, crust, &coupling, rates, accumulators)) {
            requireSimulationCondition(failureCount, false, inputs);
            return {};
        }
    }

    // Roundoff allowance for up to 1024 partitions. All inventories are per unit area here.
    constexpr double relativeTolerance = 1.0e-12;
    requireSimulationNear(failureCount, inputs, upperMass.front() + cell.oceanicBasaltMassPerSquareMeter,
                          columnMassPerSquareMeter, relativeTolerance * columnMassPerSquareMeter, "kg/m² silicate");
    requireSimulationNear(failureCount, inputs,
                          upperRadiogenic.front() + cell.oceanicBasaltRadiogenicMassPerSquareMeter,
                          columnMassPerSquareMeter, relativeTolerance * columnMassPerSquareMeter, "kg/m² radiogenic");
    requireSimulationNear(failureCount, inputs, upperEnthalpy.front() + cell.crustColumnEnthalpyJoulesPerSquareMeter,
                          initialEnergy, relativeTolerance * initialEnergy, "J/m²");
    requireSimulationNear(failureCount, inputs, availableKilograms / areaSquareMeters, upperMass.front(),
                          relativeTolerance * columnMassPerSquareMeter, "kg/m² available mantle");
    const double frozenMeters = rates.mantleToBasaltDeltaKilograms / (density * areaSquareMeters);
    const double remeltedMeters = rates.basaltToMantleRecycledDeltaKilograms / (density * areaSquareMeters);
    requireSimulationNear(failureCount, inputs, cell.crustThicknessMeters,
                          thicknessMeters + frozenMeters - remeltedMeters, relativeTolerance * thicknessMeters,
                          "m from recorded transfers");
    return {
        cell.crustThicknessMeters,
        frozenMeters,
        remeltedMeters,
        cell.oceanicBasaltRadiogenicMassPerSquareMeter / cell.oceanicBasaltMassPerSquareMeter,
        cell.crustMeanTemperatureKelvin,
        invertMantleTemperatureFromEnthalpyKelvin(upperEnthalpy.front(), upperMass.front(), mantleTemperatureKelvin)};
}

void checkBalancedExchange(int& failureCount) {
    // At this shallow pressure the dry basalt liquidus is constant. The crust has exactly the
    // specific enthalpy carried by fresh basalt. Choose the surface heat budget to freeze the
    // basal mass flux, so neither reservoir changes its mass or temperature throughout the step.
    constexpr double thicknessMeters = 465.0;
    constexpr double surfaceKelvin = 260.0;
    const double crustKelvin = productKelvin(surfaceKelvin);
    const auto rates =
        interfaceRates(thicknessMeters, crustKelvin, mantleTemperatureKelvin, surfaceKelvin, modelLiquidusKelvin);
    if (!rates) {
        requireSimulationCondition(failureCount, false, "465 m basalt leaves the analytical equilibrium domain");
        return;
    }
    const double balancedFlux = rates->basalKilogramsPerSquareMeterSecond * rates->heatReleasedJoulesPerKilogram;
    const double turnoverMeters = rates->basalKilogramsPerSquareMeterSecond * durationSeconds / density;
    constexpr auto inputs = "Balanced 465 m basalt, 1040 K crust, 260 K surface, 608.3093 yr";
    requireSimulationCondition(failureCount,
                               turnoverMeters > toleranceMeters && rates->stefanFluxWattsPerSquareMeter > balancedFlux,
                               "465 m basalt must have a superheated base and a heat-limited surface");
    const Column equilibrium{thicknessMeters, crustKelvin, surfaceKelvin, balancedFlux};
    const auto balanced = evolveColumn(failureCount, equilibrium, 1);
    requireSimulationNear(failureCount, inputs, balanced.thicknessMeters, thicknessMeters, toleranceMeters, "m crust");
    requireSimulationNear(failureCount, inputs, balanced.frozenMeters, turnoverMeters, toleranceMeters, "m frozen");
    requireSimulationNear(failureCount, inputs, balanced.remeltedMeters, turnoverMeters, toleranceMeters, "m remelted");

    // With both masses fixed the tracer contrast decays exponentially at the sum of turnover rates.
    constexpr double mantleDepthMeters = columnMassPerSquareMeter / density - thicknessMeters;
    const double expectedRatio =
        1.0 +
        (initialRadiogenicRatio - 1.0) * std::exp(-turnoverMeters * (1.0 / thicknessMeters + 1.0 / mantleDepthMeters));
    requireSimulationNear(failureCount, inputs, balanced.radiogenicRatio, expectedRatio,
                          toleranceMeters / thicknessMeters, "kg/kg radiogenic");
    // Check the differential solver against the same closed solution before using it on a transient.
    const auto numerical = phaseReference::solve(equilibrium, 32);
    if (!numerical) {
        requireSimulationCondition(failureCount, false, "465 m equilibrium leaves the reference domain");
        return;
    }
    requireSimulationNear(failureCount, inputs, numerical->frozenMeters, turnoverMeters, referenceToleranceMeters,
                          "m frozen, Runge–Kutta");
    requireSimulationNear(failureCount, inputs, numerical->remeltedMeters, turnoverMeters, referenceToleranceMeters,
                          "m remelted, Runge–Kutta");
    requireSimulationNear(failureCount, inputs, numerical->radiogenicRatio, expectedRatio,
                          referenceToleranceMeters / thicknessMeters, "kg/kg radiogenic, Runge–Kutta");
    const auto unquenched = evolveColumn(failureCount, {thicknessMeters, crustKelvin, surfaceKelvin, 0.0}, 1);
    const auto cooling =
        evolveColumn(failureCount, {thicknessMeters, crustKelvin, surfaceKelvin, 2.0 * balancedFlux}, 1);
    requireSimulationCondition(failureCount,
                               unquenched.frozenMeters == 0.0 && unquenched.thicknessMeters < thicknessMeters &&
                                   cooling.thicknessMeters > thicknessMeters,
                               "Removing or doubling the balanced surface heat budget reverses net crust growth");
}

void compareTransient(int& failureCount, const char* inputs, const Exchange& result, const Exchange& reference,
                      double allowedMeters) {
    requireSimulationNear(failureCount, inputs, result.thicknessMeters, reference.thicknessMeters, allowedMeters,
                          "m crust");
    requireSimulationNear(failureCount, inputs, result.frozenMeters, reference.frozenMeters, allowedMeters, "m frozen");
    requireSimulationNear(failureCount, inputs, result.remeltedMeters, reference.remeltedMeters, allowedMeters,
                          "m remelted");

    // Convert the allowed turnover to a mixing error using the initial contrasts. The sensible
    // heat capacity bounds mantle temperature sensitivity from above in the mush interval.
    const double crustFraction = allowedMeters / transient.thicknessMeters;
    const double mantleFraction = allowedMeters / (columnMassPerSquareMeter / density - transient.thicknessMeters);
    const double specificContrast =
        mantleSpecificEnthalpy(mantleTemperatureKelvin) - heatCapacity * transient.crustKelvin;
    requireSimulationNear(failureCount, inputs, result.crustKelvin, reference.crustKelvin,
                          crustFraction * (productKelvin(transient.surfaceKelvin) - transient.crustKelvin), "K crust");
    requireSimulationNear(failureCount, inputs, result.mantleKelvin, reference.mantleKelvin,
                          mantleFraction * specificContrast / heatCapacity, "K mantle");
    requireSimulationNear(failureCount, inputs, result.radiogenicRatio, reference.radiogenicRatio,
                          crustFraction * (initialRadiogenicRatio - 1.0), "kg/kg radiogenic");
}

} // namespace

int runConcurrentPhaseExchangeTests() {
    int failureCount = 0;
    checkBalancedExchange(failureCount);

    // Check numerical resolution independently of the production solver before using the
    // transient reference. Demand agreement within a micrometer for the two reference grids.
    const auto coarse = phaseReference::solve(transient, 32);
    const auto reference = phaseReference::solve(transient, 64);
    if (!coarse || !reference) {
        requireSimulationCondition(failureCount, false, "472.796 m basalt leaves the reference model domain");
        return failureCount;
    }
    compareTransient(failureCount, "472.796 m basalt, 608.3093 yr, Runge–Kutta 32 vs 64 steps", *coarse, *reference,
                     referenceToleranceMeters);
    requireSimulationCondition(failureCount,
                               reference->frozenMeters > reference->remeltedMeters && reference->remeltedMeters > 0.0,
                               "472.796 m basalt grows while its base melts");
    // Sensitivity only. Cohen et al. (1967, p. 498, docs/credits.md) measured their basalt at
    // 1 GPa. This column is shallower and has no matching composition constraint.
    auto perturbed = transient;
    perturbed.liquidusKelvin = 1265.0 + 273.15;
    const auto changed = phaseReference::solve(perturbed, 64);
    requireSimulationCondition(failureCount,
                               changed && changed->remeltedMeters > reference->remeltedMeters &&
                                   changed->thicknessMeters < reference->thicknessMeters,
                               "472.796 m, lowering only the liquidus increases basal remelting");
    if (currentTest.verbose && changed) {
        std::printf("Liquidus sensitivity, %.2f K to %.2f K, thickness %.9f m to %.9f m\n", transient.liquidusKelvin,
                    perturbed.liquidusKelvin, reference->thicknessMeters, changed->thicknessMeters);
    }
    for (const int divisions : {1, 2, 16, 256, 1024}) {
        const auto result = evolveColumn(failureCount, transient, divisions);
        const double tolerance = divisions >= 256 ? toleranceMeters / 10.0 : toleranceMeters;
        char inputs[128];
        std::snprintf(inputs, sizeof(inputs), "472.796 m basalt, 8.93793 W/m², 608.3093 yr / %d vs Runge–Kutta",
                      divisions);
        compareTransient(failureCount, inputs, result, *reference, tolerance);
    }
    return failureCount;
}

} // namespace derivean::simulation::test
