#include "planet-columns/ColumnStratigraphyTestSupport.hpp"

#include "chronology/constant/JulianTime.hpp"
#include "column-atmosphere/fn/EvolveColumnAtmosphere.hpp"
#include "column-stratigraphy/fn/ColumnStratigraphyDeposition.hpp"
#include "planet-columns/fn/PlanetColumnBalance.hpp"
#include "planet-evolution/fn/InitializePlanetEvolution.hpp"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstdio>

namespace derivean::simulation::test::columnStratigraphySuite {
namespace {

void checkLocalThermalDecarbonationAndPoreDehydrationUnderCoolGlobalMean(int& failures) {
    planetColumns::PlanetParameters parameters{};
    parameters.seed = 42U;
    parameters.subdivisionLevel = 3U;
    parameters.enableAtmosphere = true;
    auto initialized = planetEvolution::initializePlanetColumns(parameters);
    requireSimulationCondition(failures, initialized.has_value(),
                               "L3 fixture initializes for Fix #3 local decarbonation check");
    if (!initialized) {
        return;
    }
    auto columns = std::move(*initialized);
    setUniformCoolCrustState(columns, 7'000.0, 0.0, 290.0, 40'000.0);

    const std::size_t hotColumn = 0U;
    const std::size_t coolColumn = 1U;
    const double hotArea = columns.grid->cellAreasSquareMeters[hotColumn];
    const double coolArea = columns.grid->cellAreasSquareMeters[coolColumn];
    const double carbonatePerArea = 2.0e6;
    const double poreFluidPerArea = 2.0e5;

    columnStratigraphy::ensureStratigraphySlotCapacity(columns.stratigraphy, 2U);
    for (const std::size_t columnIndex : {hotColumn, coolColumn}) {
        columnStratigraphy::StratigraphicDepositionRequest request{};
        request.carbonateCarbonDioxideMassPerAreaKilogramsPerSquareMeter = carbonatePerArea;
        request.incomingPoreFluidMassPerAreaKilogramsPerSquareMeter = poreFluidPerArea;
        request.initialPorosityFraction = 0.40F;
        request.initialCementationFraction = 0.20F;
        static_cast<void>(
            columnStratigraphy::depositOntoColumnStratigraphy(columns.stratigraphy, columnIndex, request));
        planetColumns::refreshColumnDerivedAggregatesFromStratigraphy(columns, columnIndex);
    }

    const double hotCrustMass = columns.basaltMassKilograms[hotColumn] + columns.felsicMassKilograms[hotColumn];
    columns.surfaceTemperatureKelvin[hotColumn] = 1'250.0;
    columns.crustTemperatureKelvin[hotColumn] = 1'350.0;
    columns.crustInternalEnergyJoules[hotColumn] =
        hotCrustMass * planetColumns::crustSpecificEnthalpyJoulesPerKilogram(1'350.0, 0.0);
    columns.surfaceLiquidFraction[hotColumn] = planetColumns::crustLiquidFractionFromTemperature(1'350.0, 0.0);
    columns.lithosphereThicknessMeters[hotColumn] = 8'000.0;

    columns.atmosphere.crustCarbonateCarbonDioxideMassKilograms = carbonatePerArea * (hotArea + coolArea);
    columns.atmosphere.atmosphericCarbonDioxideMassKilograms = 1.0e18;
    columns.atmosphere.condensedSurfaceWaterMassKilograms = 1.0e20;
    columns.atmosphere.atmosphericNitrogenMassKilograms = 4.0e18;
    columns.atmosphere.surfacePressurePascals = 100'000.0;

    const auto balanceBefore = planetColumns::computePlanetColumnBalance(columns);
    const double coolCarbonateBefore = columns.crustCarbonateCarbonDioxideMassKilograms[coolColumn];
    const double hotCarbonateBefore = columns.crustCarbonateCarbonDioxideMassKilograms[hotColumn];
    const double hotFluidBefore = columns.crustalPoreFluidMassKilograms[hotColumn];

    const time::PhysicalInterval interval{
        .beginSeconds = time::ExactSeconds{0},
        .durationSeconds = time::ExactSeconds{static_cast<std::int64_t>(5.0e5 * chronology::secondsPerJulianYear)},
    };
    const auto atmosphereResult =
        columnAtmosphere::evolveColumnAtmosphere(columns, interval, columnAtmosphere::VolcanicAtmosphereForcing{});
    requireSimulationCondition(failures, atmosphereResult.has_value(),
                               "Local layered decarbonation atmosphere step succeeds");
    if (!atmosphereResult) {
        return;
    }

    const auto balanceAfter = planetColumns::computePlanetColumnBalance(columns);
    const double hotCarbonateAfter = columns.crustCarbonateCarbonDioxideMassKilograms[hotColumn];
    const double coolCarbonateAfter = columns.crustCarbonateCarbonDioxideMassKilograms[coolColumn];
    const double hotFluidAfter = columns.crustalPoreFluidMassKilograms[hotColumn];
    const double escapedCarbonDioxideDelta = balanceAfter.cumulativeEscapedCarbonDioxideMassKilograms -
                                             balanceBefore.cumulativeEscapedCarbonDioxideMassKilograms;
    const double escapedWaterDelta =
        balanceAfter.cumulativeEscapedWaterMassKilograms - balanceBefore.cumulativeEscapedWaterMassKilograms;
    const double carbonDioxideDrift = std::abs((balanceAfter.totalConservedCarbonDioxideMassKilograms -
                                                balanceBefore.totalConservedCarbonDioxideMassKilograms) +
                                               escapedCarbonDioxideDelta) /
                                      std::max(balanceBefore.totalConservedCarbonDioxideMassKilograms, 1.0);
    const double waterDrift =
        std::abs((balanceAfter.totalConservedWaterMassKilograms - balanceBefore.totalConservedWaterMassKilograms) +
                 escapedWaterDelta) /
        std::max(balanceBefore.totalConservedWaterMassKilograms, 1.0);

    if (currentTest.verbose) {
        std::printf("  [Fix #3 Local Decarb] hotCarb=%.2e->%.2e coolCarb=%.2e->%.2e hotFluid=%.2e->%.2e "
                    "co2Drift=%.2e h2oDrift=%.2e\n",
                    hotCarbonateBefore, hotCarbonateAfter, coolCarbonateBefore, coolCarbonateAfter, hotFluidBefore,
                    hotFluidAfter, carbonDioxideDrift, waterDrift);
    }
    requireSimulationCondition(
        failures,
        hotCarbonateAfter < 0.05 * hotCarbonateBefore && hotFluidAfter < 0.25 * hotFluidBefore &&
            std::abs(coolCarbonateAfter - coolCarbonateBefore) <= 1.0e-3 * coolCarbonateBefore &&
            atmosphereResult->thermallyDecarbonatedMassKilograms > 0.5 * hotCarbonateBefore &&
            carbonDioxideDrift < 1.0e-12 && waterDrift < 1.0e-12,
        "Local layered decarbonation & dehydration strips > 95% carbonate and dehydrates hot column under 290 K "
        "global mean while leaving cool column intact (< 1e-12 drift)");
}

} // namespace

void runColumnStratigraphyDecarbonationChecks(int& failures) {
    checkLocalThermalDecarbonationAndPoreDehydrationUnderCoolGlobalMean(failures);
}

} // namespace derivean::simulation::test::columnStratigraphySuite
