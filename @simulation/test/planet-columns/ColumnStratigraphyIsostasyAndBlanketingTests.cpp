#include "planet-columns/ColumnStratigraphyTestSupport.hpp"

#include "chronology/constant/JulianTime.hpp"
#include "column-stratigraphy/constant/ColumnStratigraphyConstants.hpp"
#include "column-stratigraphy/fn/ColumnStratigraphyDeposition.hpp"
#include "column-stratigraphy/fn/ColumnStratigraphySummary.hpp"
#include "column-stratigraphy/fn/ColumnStratigraphyThermalAndDiagenesis.hpp"
#include "planet-columns/fn/ColumnGeotherm.hpp"
#include "planet-columns/fn/ColumnIsostasy.hpp"
#include "planet-evolution/fn/InitializePlanetEvolution.hpp"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstdio>

namespace derivean::simulation::test::columnStratigraphySuite {
namespace {

void checkSymmetricIsostasyAndHorizontalGpeForCarbonateAndStratification(int& failures) {
    planetColumns::PlanetParameters parameters{};
    parameters.seed = 42U;
    parameters.subdivisionLevel = 3U;
    parameters.enableAtmosphere = false;
    auto initialized = planetEvolution::initializePlanetColumns(parameters);
    requireSimulationCondition(failures, initialized.has_value(), "L3 fixture initializes for symmetric GPE test");
    if (!initialized) {
        return;
    }
    auto columns = std::move(*initialized);
    setUniformCoolCrustState(columns, 7'000.0, 0.0, 290.0, 40'000.0);

    const std::uint32_t carbonateColumn = 0U;
    const std::uint32_t controlColumn = 1U;
    columns.mantleTemperatureKelvin[carbonateColumn] = 1'600.0;
    columns.mantleTemperatureKelvin[controlColumn] = 1'600.0;
    const double carbonateThicknessMeters = 5'000.0;
    const double carbonateRockMassPerArea =
        carbonateThicknessMeters * columnStratigraphy::carbonateGrainDensityKilogramsPerCubicMeter;
    const double carbonateCarbonDioxidePerArea =
        carbonateRockMassPerArea / columnStratigraphy::stoichiometricCarbonateMassPerCarbonDioxideMass;

    columnStratigraphy::ensureStratigraphySlotCapacity(columns.stratigraphy, 3U);
    columnStratigraphy::StratigraphicDepositionRequest carbonateRequest{};
    carbonateRequest.carbonateCarbonDioxideMassPerAreaKilogramsPerSquareMeter = carbonateCarbonDioxidePerArea;
    carbonateRequest.initialPorosityFraction = 0.0F;
    carbonateRequest.initialCementationFraction = 1.0F;
    static_cast<void>(
        columnStratigraphy::depositOntoColumnStratigraphy(columns.stratigraphy, carbonateColumn, carbonateRequest));
    planetColumns::refreshColumnDerivedAggregatesFromStratigraphy(columns, carbonateColumn);
    planetColumns::computeColumnIsostasy(columns);

    const double gravity = columns.parameters.surfaceGravityMetersPerSecondSquared;
    constexpr double mantleDensity = planetColumns::referenceMantleDensityKilogramsPerCubicMeter;
    const double basaltMassPerArea = 7'000.0 * columnStratigraphy::maficGrainDensityKilogramsPerCubicMeter;
    const double expectedTotalMassPerArea = basaltMassPerArea + carbonateRockMassPerArea;
    const double expectedAiryMeters = (7'000.0 + carbonateThicknessMeters) - expectedTotalMassPerArea / mantleDensity;
    const double expectedMoment = carbonateThicknessMeters * (0.5 * carbonateRockMassPerArea) +
                                  7'000.0 * (carbonateRockMassPerArea + 0.5 * basaltMassPerArea);
    const double expectedCrustalGpe =
        gravity * (expectedMoment - (expectedTotalMassPerArea * expectedTotalMassPerArea) / (2.0 * mantleDensity));

    const auto carbonateGpe = planetColumns::computeColumnLithosphericGpeComponents(columns, carbonateColumn, 1600.0);
    const auto controlGpe = planetColumns::computeColumnLithosphericGpeComponents(columns, controlColumn, 1600.0);
    const double carbonateStiffness =
        planetColumns::computeColumnCrustalGpeStiffnessNewtonsPerMeter(columns, carbonateColumn);
    const double controlStiffness =
        planetColumns::computeColumnCrustalGpeStiffnessNewtonsPerMeter(columns, controlColumn);
    const double airyError = std::abs(columns.crustalAiryElevationMeters[carbonateColumn] - expectedAiryMeters) /
                             std::max(std::abs(expectedAiryMeters), 1.0);
    const double momentError =
        std::abs(columns.crustalHydrostaticMomentKilogramsPerMeter[carbonateColumn] - expectedMoment) /
        std::max(expectedMoment, 1.0);
    const double gpeIncrease = carbonateGpe.crustAndLidGpeNewtonsPerMeter - controlGpe.crustAndLidGpeNewtonsPerMeter;
    const double basaltOnlyGpe =
        gravity * (0.5 * 7'000.0 * basaltMassPerArea - (basaltMassPerArea * basaltMassPerArea) / (2.0 * mantleDensity));
    const double expectedGpeIncrease = expectedCrustalGpe - basaltOnlyGpe;
    const double gpeError = std::abs(gpeIncrease - expectedGpeIncrease) / std::max(std::abs(expectedGpeIncrease), 1.0);

    const std::uint32_t normalOrderColumn = 2U;
    const std::uint32_t invertedOrderColumn = 3U;
    columnStratigraphy::StratigraphicHorizonUnit maficUnit{};
    maficUnit.maficSilicateMassPerAreaKilogramsPerSquareMeter =
        10'000.0 * columnStratigraphy::maficGrainDensityKilogramsPerCubicMeter;
    maficUnit.cementationFraction = 1.0F;
    columnStratigraphy::StratigraphicHorizonUnit felsicUnit{};
    felsicUnit.felsicSilicateMassPerAreaKilogramsPerSquareMeter =
        10'000.0 * columnStratigraphy::felsicGrainDensityKilogramsPerCubicMeter;
    felsicUnit.cementationFraction = 1.0F;

    columnStratigraphy::writeStratigraphicHorizonUnit(columns.stratigraphy, normalOrderColumn, 0U, maficUnit);
    columnStratigraphy::writeStratigraphicHorizonUnit(columns.stratigraphy, normalOrderColumn, 1U, felsicUnit);
    columns.stratigraphy.activeUnitCount[normalOrderColumn] = 2U;
    planetColumns::refreshColumnDerivedAggregatesFromStratigraphy(columns, normalOrderColumn);

    columnStratigraphy::writeStratigraphicHorizonUnit(columns.stratigraphy, invertedOrderColumn, 0U, felsicUnit);
    columnStratigraphy::writeStratigraphicHorizonUnit(columns.stratigraphy, invertedOrderColumn, 1U, maficUnit);
    columns.stratigraphy.activeUnitCount[invertedOrderColumn] = 2U;
    planetColumns::refreshColumnDerivedAggregatesFromStratigraphy(columns, invertedOrderColumn);

    const bool invertedMomentHigher = columns.crustalHydrostaticMomentKilogramsPerMeter[invertedOrderColumn] >
                                      columns.crustalHydrostaticMomentKilogramsPerMeter[normalOrderColumn];

    if (currentTest.verbose) {
        std::printf("  [Symmetric Carbonate GPE] dGPE=%.3e N/m (err=%.2e) stiffness=%.3e->%.3e N/m airyErr=%.2e "
                    "momentOrder=%d\n",
                    gpeIncrease, gpeError, controlStiffness, carbonateStiffness, airyError,
                    invertedMomentHigher ? 1 : 0);
    }
    requireSimulationCondition(
        failures,
        airyError < 1.0e-12 && momentError < 1.0e-12 && gpeError < 1.0e-10 && gpeIncrease > 1.0e11 &&
            carbonateStiffness > controlStiffness && invertedMomentHigher,
        "Thick carbonate horizon produces exact Airy buoyancy, symmetric horizontal GPE, positive stiffness, and "
        "density-ordered hydrostatic moment");
}

void checkThermalBlanketingAndBurialCompactionDewatering(int& failures) {
    columnStratigraphy::ColumnStratigraphyState state{};
    columnStratigraphy::initializeColumnStratigraphyState(state, 3U, 4U);

    const double felsicMassPerArea = 10'000.0 * columnStratigraphy::felsicGrainDensityKilogramsPerCubicMeter;
    const double fineSolidMassPerArea = 3'000.0 * columnStratigraphy::fineClasticGrainDensityKilogramsPerCubicMeter;
    for (std::size_t columnIndex = 0U; columnIndex < 3U; ++columnIndex) {
        columnStratigraphy::emplaceBasalCrustIntoColumnStratigraphy(state, columnIndex, 0.0, felsicMassPerArea, 0.0F,
                                                                    0U);
    }
    for (const std::size_t columnIndex : {std::size_t{1U}, std::size_t{2U}}) {
        columnStratigraphy::StratigraphicDepositionRequest sedimentRequest{};
        sedimentRequest.felsicSilicateMassPerAreaKilogramsPerSquareMeter = fineSolidMassPerArea;
        sedimentRequest.fineClasticMassPerAreaKilogramsPerSquareMeter = fineSolidMassPerArea;
        sedimentRequest.initialPorosityFraction = 0.50F;
        sedimentRequest.initialCementationFraction = 0.0F;
        sedimentRequest.subaqueousDeposition = true;
        sedimentRequest.availableUnfrozenSurfaceWaterPerAreaKilogramsPerSquareMeter = 1.0e7;
        if (columnIndex == 1U) {
            const double equilibriumSilicaFraction =
                columnStratigraphy::aqueousPoreSoluteTable[columnStratigraphy::silicaAndIronAqueousSoluteIndex]
                    .equilibriumSolutionMassFractionAt298Kelvin;
            sedimentRequest.availableSurfaceSilicaAndIronSolutePerAreaKilogramsPerSquareMeter =
                1.0e7 * (equilibriumSilicaFraction / (1.0 - equilibriumSilicaFraction));
        }
        static_cast<void>(columnStratigraphy::depositOntoColumnStratigraphy(state, columnIndex, sedimentRequest));
    }

    const auto bareSummary = columnStratigraphy::evaluateColumnStratigraphyDerivedSummary(state, 0U, 400.0);
    const auto blanketedSummary = columnStratigraphy::evaluateColumnStratigraphyDerivedSummary(state, 1U, 400.0);
    const double bareMohoKelvin = planetColumns::computeColumnMohoTemperatureKelvin(
        290.0, 1'600.0, 10'000.0, bareSummary.totalThicknessMeters, 80'000.0,
        chronology::planetGenerationEnd.epochSeconds, bareSummary.thermalResistanceSquareMeterKelvinPerWatt, 0.0);
    const double blanketedMohoKelvin = planetColumns::computeColumnMohoTemperatureKelvin(
        290.0, 1'600.0, 10'000.0, blanketedSummary.totalThicknessMeters, 80'000.0,
        chronology::planetGenerationEnd.epochSeconds, blanketedSummary.thermalResistanceSquareMeterKelvinPerWatt, 0.0);

    const double poreFluidBefore = state.layers[1U].poreFluidMassPerAreaKilogramsPerSquareMeter[1U];
    const float porosityBefore = state.layers[1U].porosityFraction[1U];
    const double durationSeconds = 2.0e5 * chronology::secondsPerJulianYear;
    const auto diagenesisSolute = columnStratigraphy::evolveSingleColumnStratigraphyDiagenesis(
        state, 1U, 300.0, 420.0, 0.0, 0.065, 9.81, durationSeconds, 1'600.0, 80'000.0);
    const auto diagenesisPure = columnStratigraphy::evolveSingleColumnStratigraphyDiagenesis(
        state, 2U, 300.0, 420.0, 0.0, 0.065, 9.81, durationSeconds, 1'600.0, 80'000.0);
    const double poreFluidAfter = state.layers[1U].poreFluidMassPerAreaKilogramsPerSquareMeter[1U];
    const double fluidClosureDrift =
        std::abs((poreFluidAfter + diagenesisSolute.expelledPoreFluidMassPerAreaKilogramsPerSquareMeter) -
                 poreFluidBefore) /
        std::max(poreFluidBefore, 1.0);
    const float porosityAfter = state.layers[1U].porosityFraction[1U];
    const float cementationSolute = state.layers[1U].cementationFraction[1U];
    const float cementationPure = state.layers[1U].cementationFraction[2U];

    if (currentTest.verbose) {
        std::printf("  [Blanketing & Dewatering] R_th=%.0f->%.0f m2K/W T_moho=%.1f->%.1f K phi=%.3f->%.3f "
                    "expelled=%.2e kg/m2 cement(solute=%.3f vs pure=%.3f) drift=%.2e\n",
                    bareSummary.thermalResistanceSquareMeterKelvinPerWatt,
                    blanketedSummary.thermalResistanceSquareMeterKelvinPerWatt, bareMohoKelvin, blanketedMohoKelvin,
                    porosityBefore, porosityAfter, diagenesisSolute.expelledPoreFluidMassPerAreaKilogramsPerSquareMeter,
                    cementationSolute, cementationPure, fluidClosureDrift);
    }
    requireSimulationCondition(
        failures,
        blanketedSummary.thermalResistanceSquareMeterKelvinPerWatt >
                1.5 * bareSummary.thermalResistanceSquareMeterKelvinPerWatt &&
            blanketedMohoKelvin > bareMohoKelvin + 30.0 && porosityAfter < 0.70F * porosityBefore &&
            diagenesisSolute.expelledPoreFluidMassPerAreaKilogramsPerSquareMeter > 0.0 &&
            diagenesisPure.expelledPoreFluidMassPerAreaKilogramsPerSquareMeter > 0.0 &&
            cementationSolute > cementationPure && fluidClosureDrift < 1.0e-15,
        "Porous sedimentary cover increases serial R_th and Moho temperature, compacts with exact pore-fluid "
        "dewatering closure (< 1e-15), and accelerates cementation with reactive solutes");
}

void checkShortStepDiagenesisNoCatastrophicCancellation(int& failures) {
    columnStratigraphy::ColumnStratigraphyState state{};
    columnStratigraphy::initializeColumnStratigraphyState(state, 1U, 2U);
    const double clasticMassPerArea = 2'000.0 * columnStratigraphy::fineClasticGrainDensityKilogramsPerCubicMeter;
    const double equilibriumSilicaFraction =
        columnStratigraphy::aqueousPoreSoluteTable[columnStratigraphy::silicaAndIronAqueousSoluteIndex]
            .equilibriumSolutionMassFractionAt298Kelvin;
    columnStratigraphy::StratigraphicDepositionRequest request{};
    request.felsicSilicateMassPerAreaKilogramsPerSquareMeter = clasticMassPerArea;
    request.fineClasticMassPerAreaKilogramsPerSquareMeter = clasticMassPerArea;
    request.initialPorosityFraction = 0.50F;
    request.subaqueousDeposition = true;
    request.availableUnfrozenSurfaceWaterPerAreaKilogramsPerSquareMeter = 1.0e7;
    request.availableSurfaceSilicaAndIronSolutePerAreaKilogramsPerSquareMeter =
        1.0e7 * (equilibriumSilicaFraction / (1.0 - equilibriumSilicaFraction));
    static_cast<void>(columnStratigraphy::depositOntoColumnStratigraphy(state, 0U, request));

    const double initialSilicaSoluteMass =
        state.layers[0U].dissolvedSilicaAndIronSoluteMassPerAreaKilogramsPerSquareMeter[0U];
    constexpr double horizonTemperatureKelvin = 300.0;
    constexpr double shortDurationSeconds = 1.0;
    const auto output = columnStratigraphy::evolveSingleColumnStratigraphyDiagenesis(
        state, 0U, horizonTemperatureKelvin, horizonTemperatureKelvin, 0.0, 0.0, 9.81, shortDurationSeconds, 1'600.0,
        80'000.0);

    const double arrheniusExponent = (-55'000.0 / 8.314462618) * ((1.0 / horizonTemperatureKelvin) - (1.0 / 353.15));
    const double silicaWeight =
        columnStratigraphy::aqueousPoreSoluteTable[columnStratigraphy::silicaAndIronAqueousSoluteIndex]
            .cementationReactivityWeight;
    const double expectedRatePerSecond =
        (1.0 / (1.0e7 * chronology::secondsPerJulianYear)) * std::exp(arrheniusExponent) *
        (1.0 + columnStratigraphy::reactiveSoluteCementationAccelerationGain * silicaWeight);
    const double expectedCementationAdvance = expectedRatePerSecond * shortDurationSeconds;
    const double expectedSilicaPrecipitated =
        initialSilicaSoluteMass * columnStratigraphy::cementationSoluteDepletionFraction * expectedCementationAdvance;
    const double actualCementation = static_cast<double>(state.layers[0U].cementationFraction[0U]);
    const double cementationRelativeError =
        std::abs(actualCementation - expectedCementationAdvance) / expectedCementationAdvance;
    const double silicaRelativeError =
        std::abs(output.precipitatedSilicaMassPerAreaKilogramsPerSquareMeter - expectedSilicaPrecipitated) /
        expectedSilicaPrecipitated;
    requireSimulationCondition(
        failures,
        actualCementation > 0.0 && cementationRelativeError < 1.0e-6 &&
            output.precipitatedSilicaMassPerAreaKilogramsPerSquareMeter > 0.0 && silicaRelativeError < 1.0e-12,
        "Short 1.0 s diagenesis step avoids 1 - exp(-x) cancellation and matches analytical rate * dt");
}

} // namespace

void runColumnStratigraphyIsostasyAndBlanketingChecks(int& failures) {
    checkSymmetricIsostasyAndHorizontalGpeForCarbonateAndStratification(failures);
    checkThermalBlanketingAndBurialCompactionDewatering(failures);
    checkShortStepDiagenesisNoCatastrophicCancellation(failures);
}

} // namespace derivean::simulation::test::columnStratigraphySuite
