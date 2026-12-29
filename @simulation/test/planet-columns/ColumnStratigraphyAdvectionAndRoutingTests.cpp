#include "planet-columns/ColumnStratigraphyTestSupport.hpp"

#include "chronology/constant/JulianTime.hpp"
#include "column-stratigraphy/constant/ColumnStratigraphyConstants.hpp"
#include "column-stratigraphy/fn/ColumnStratigraphyAdvection.hpp"
#include "column-stratigraphy/fn/HorizonPhysicalProperties.hpp"
#include "column-tectonics/fn/EvolveColumnTectonics.hpp"
#include "planet-columns/SeedPlanetColumnStratigraphyTestHelper.hpp"
#include "planet-columns/fn/PlanetColumnBalance.hpp"
#include "planet-evolution/fn/InitializePlanetEvolution.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <cstdio>

namespace derivean::simulation::test::columnStratigraphySuite {
namespace {

void checkAirlessCarbonateSubductionMantleRouting(int& failures) {
    planetColumns::PlanetParameters parameters{};
    parameters.seed = 42U;
    parameters.subdivisionLevel = 3U;
    parameters.enableAtmosphere = false;
    parameters.enableBiosphere = false;
    auto initialized = planetEvolution::initializePlanetColumns(parameters);
    requireSimulationCondition(failures, initialized.has_value(),
                               "L3 airless fixture initializes for carbonate subduction routing check");
    if (!initialized) {
        return;
    }
    auto columns = std::move(*initialized);
    setUniformCoolCrustState(columns, 12'000.0, 0.0, 290.0, 65'000.0);

    const auto& grid = *columns.grid;
    const double carbonatePerArea = 2.0e6;
    double totalCarbonateKilograms = 0.0;
    columnStratigraphy::ensureStratigraphySlotCapacity(columns.stratigraphy, 4U);
    for (std::uint32_t columnIndex = 0U; columnIndex < columns.columnCount(); ++columnIndex) {
        const bool easternContinent = grid.cellDirections[columnIndex].coordinateX > 0.10;
        const double cellArea = std::max(grid.cellAreasSquareMeters[columnIndex], 1.0);
        if (easternContinent) {
            const double felsicMass = 32'000.0 * planetColumns::referenceFelsicDensityKilogramsPerCubicMeter * cellArea;
            columns.felsicMassKilograms[columnIndex] = felsicMass;
            columns.lithosphereThicknessMeters[columnIndex] = 140'000.0;
            columns.cratonicKeelThicknessMeters[columnIndex] = 80'000.0;
            const double totalMass = columns.basaltMassKilograms[columnIndex] + felsicMass;
            columns.crustInternalEnergyJoules[columnIndex] =
                totalMass * planetColumns::crustSpecificEnthalpyJoulesPerKilogram(290.0, felsicMass / totalMass);
            columns.relaxedCrustalMassPerAreaKilogramsPerSquareMeter[columnIndex] = totalMass / cellArea;
        } else {
            columns.lithosphereThicknessMeters[columnIndex] = 95'000.0;
            columns.crustAgeSeconds[columnIndex] = 120.0e6 * chronology::secondsPerJulianYear;
            columns.brittleDamage[columnIndex] =
                std::abs(grid.cellDirections[columnIndex].coordinateX - 0.10) < 0.25 ? 0.85 : 0.25;
            columns.crustCarbonateCarbonDioxideMassKilograms[columnIndex] = carbonatePerArea * cellArea;
            totalCarbonateKilograms += carbonatePerArea * cellArea;
        }
        columns.mantleTemperatureKelvin[columnIndex] = 1'620.0;
        columns.mantleInternalEnergyJoules[columnIndex] =
            columns.mantleMassKilograms[columnIndex] * planetColumns::mantleSpecificEnthalpyJoulesPerKilogram(1'620.0);
    }
    columns.atmosphere.crustCarbonateCarbonDioxideMassKilograms = totalCarbonateKilograms;
    columns.atmosphere.atmosphericCarbonDioxideMassKilograms = 0.0;
    columns.atmosphere.surfacePressurePascals = 0.0;
    planetColumns::seedPlanetStratigraphyFromBulkScalars(columns);
    planetColumns::computeColumnIsostasy(columns);

    const auto beforeSnapshot = columns;
    const double mantleCarbonDioxideBefore = columns.atmosphere.mantleCarbonDioxideMassKilograms;
    const time::PhysicalInterval interval{
        .beginSeconds = time::ExactSeconds{0},
        .durationSeconds = time::ExactSeconds{static_cast<std::int64_t>(5.0e6 * chronology::secondsPerJulianYear)},
    };
    const auto tectonicResult = columnTectonics::evolveColumnTectonics(columns, interval);
    const auto verified = planetColumns::verifyPlanetColumnStep(beforeSnapshot, columns);
    const double mantleCarbonDioxideGain =
        columns.atmosphere.mantleCarbonDioxideMassKilograms - mantleCarbonDioxideBefore;

    if (currentTest.verbose) {
        std::printf("  [Airless Carbonate Subduction] recycled=%.3e kg mantleGain=%.3e kg atmoCO2=%.3e kg valid=%d\n",
                    tectonicResult ? tectonicResult->locallyRecycledCarbonateCarbonDioxideKilograms : 0.0,
                    mantleCarbonDioxideGain, columns.atmosphere.atmosphericCarbonDioxideMassKilograms,
                    verified.has_value() ? 1 : 0);
    }
    requireSimulationCondition(
        failures,
        tectonicResult.has_value() && verified.has_value() &&
            tectonicResult->locallyRecycledCarbonateCarbonDioxideKilograms > 0.0 && mantleCarbonDioxideGain > 0.0 &&
            columns.atmosphere.atmosphericCarbonDioxideMassKilograms == 0.0,
        "Airless carbonate subduction routes recycled CO2 to mantle, keeps atmospheric gas zero, and passes "
        "verifyPlanetColumnStep");
}

void checkBasalCrystallinePreservationDuringPlateAdvection(int& failures) {
    auto verifyAdvectionOrderingForDonor = [&](bool includeSecondFelsicUnit) -> bool {
        columnStratigraphy::ColumnStratigraphyState snapshot{};
        columnStratigraphy::initializeColumnStratigraphyState(snapshot, 2U, 6U);

        // Column 0 (receiver basin): 2-unit [Mafic basement (7 km), Wet Carbonate cover (1 km)].
        columnStratigraphy::StratigraphicHorizonUnit receiverMafic{};
        receiverMafic.maficSilicateMassPerAreaKilogramsPerSquareMeter =
            7'000.0 * columnStratigraphy::maficGrainDensityKilogramsPerCubicMeter;
        receiverMafic.surfaceIronMassPerAreaKilogramsPerSquareMeter = 1'000.0;
        receiverMafic.cementationFraction = 1.0F;
        columnStratigraphy::StratigraphicHorizonUnit receiverCarbonate{};
        receiverCarbonate.carbonateCarbonDioxideMassPerAreaKilogramsPerSquareMeter =
            (1'000.0 * columnStratigraphy::carbonateGrainDensityKilogramsPerCubicMeter) /
            columnStratigraphy::stoichiometricCarbonateMassPerCarbonDioxideMass;
        receiverCarbonate.evaporiteMassPerAreaKilogramsPerSquareMeter = 25'000.0;
        receiverCarbonate.poreFluidMassPerAreaKilogramsPerSquareMeter = 3.0e5;
        receiverCarbonate.porosityFraction = 0.35F;
        receiverCarbonate.cementationFraction = 0.40F;
        columnStratigraphy::writeStratigraphicHorizonUnit(snapshot, 0U, 0U, receiverMafic);
        columnStratigraphy::writeStratigraphicHorizonUnit(snapshot, 0U, 1U, receiverCarbonate);
        snapshot.activeUnitCount[0U] = 2U;

        // Column 1 (continental donor): 3-unit [Mafic, Felsic, Clastic] or 4-unit [Mafic, Older, Younger, Clastic].
        std::uint32_t donorSlot = 0U;
        columnStratigraphy::StratigraphicHorizonUnit donorMafic{};
        donorMafic.maficSilicateMassPerAreaKilogramsPerSquareMeter =
            8'000.0 * columnStratigraphy::maficGrainDensityKilogramsPerCubicMeter;
        donorMafic.surfaceIronMassPerAreaKilogramsPerSquareMeter = 500.0;
        donorMafic.cementationFraction = 1.0F;
        columnStratigraphy::writeStratigraphicHorizonUnit(snapshot, 1U, donorSlot++, donorMafic);

        columnStratigraphy::StratigraphicHorizonUnit donorOlderFelsic{};
        donorOlderFelsic.felsicSilicateMassPerAreaKilogramsPerSquareMeter =
            15'000.0 * columnStratigraphy::felsicGrainDensityKilogramsPerCubicMeter;
        donorOlderFelsic.cementationFraction = 1.0F;
        donorOlderFelsic.depositionTimeGigayears = 0.5F;
        columnStratigraphy::writeStratigraphicHorizonUnit(snapshot, 1U, donorSlot++, donorOlderFelsic);

        if (includeSecondFelsicUnit) {
            columnStratigraphy::StratigraphicHorizonUnit donorYoungerFelsic{};
            donorYoungerFelsic.felsicSilicateMassPerAreaKilogramsPerSquareMeter =
                10'000.0 * columnStratigraphy::felsicGrainDensityKilogramsPerCubicMeter;
            donorYoungerFelsic.cementationFraction = 1.0F;
            donorYoungerFelsic.depositionTimeGigayears = 1.2F;
            columnStratigraphy::writeStratigraphicHorizonUnit(snapshot, 1U, donorSlot++, donorYoungerFelsic);
        }

        columnStratigraphy::StratigraphicHorizonUnit donorClastic{};
        const double clasticCoarse = 800.0 * columnStratigraphy::coarseClasticGrainDensityKilogramsPerCubicMeter;
        const double clasticFine = 400.0 * columnStratigraphy::fineClasticGrainDensityKilogramsPerCubicMeter;
        donorClastic.felsicSilicateMassPerAreaKilogramsPerSquareMeter = clasticCoarse + clasticFine;
        donorClastic.coarseClasticMassPerAreaKilogramsPerSquareMeter = clasticCoarse;
        donorClastic.fineClasticMassPerAreaKilogramsPerSquareMeter = clasticFine;
        donorClastic.poreFluidMassPerAreaKilogramsPerSquareMeter = 2.0e5;
        donorClastic.porosityFraction = 0.30F;
        donorClastic.cementationFraction = 0.30F;
        columnStratigraphy::writeStratigraphicHorizonUnit(snapshot, 1U, donorSlot++, donorClastic);
        snapshot.activeUnitCount[1U] = static_cast<std::uint8_t>(donorSlot);

        columnStratigraphy::ColumnStratigraphyState destination = snapshot;
        constexpr double transferFraction = 0.15;
        const columnStratigraphy::SelfRetentionAdvectionFractions selfRetention{
            .retainedBasaltFraction = 1.0,
            .retainedFelsicFraction = 1.0,
            .retainedIronFraction = 1.0,
            .retainedVolatileAndCarbonateFraction = 1.0,
        };
        const std::array<columnStratigraphy::IncomingAdvectedStackContribution, 1U> incoming{{
            columnStratigraphy::IncomingAdvectedStackContribution{
                .donorColumnIndex = 1U,
                .areaRatioDonorToReceiver = 1.0,
                .basaltFractionOfDonor = transferFraction,
                .felsicFractionOfDonor = transferFraction,
                .ironFractionOfDonor = transferFraction,
                .volatileAndCarbonateFractionOfDonor = transferFraction,
                .accreteOntoTopAsOffscrapedVeneer = false,
            },
        }};
        static_cast<void>(columnStratigraphy::applyConservativeStratigraphyAdvectionForColumn(destination, snapshot, 0U,
                                                                                              selfRetention, incoming));

        const std::uint32_t resultCount = destination.activeUnitCount[0U];
        bool seenSedimentary = false;
        bool orderingIntact = resultCount >= 3U;
        std::array<double, 8U> actualTotals{};
        for (std::uint32_t unitIndex = 0U; unitIndex < resultCount; ++unitIndex) {
            const auto unit = columnStratigraphy::readStratigraphicHorizonUnit(destination, 0U, unitIndex);
            const bool isCrystalline = columnStratigraphy::isCrystallineDominatedUnit(unit);
            if (!isCrystalline) {
                seenSedimentary = true;
            } else if (seenSedimentary) {
                orderingIntact = false;
            }
            accumulateStratigraphicUnitConstituents(unit, 1.0, actualTotals);
        }
        std::array<double, 8U> expectedTotals{};
        const auto addColumnTotals = [&](std::size_t sourceColumnIndex, double scale) noexcept {
            for (std::uint32_t unitIndex = 0U; unitIndex < snapshot.activeUnitCount[sourceColumnIndex]; ++unitIndex) {
                accumulateStratigraphicUnitConstituents(
                    columnStratigraphy::readStratigraphicHorizonUnit(snapshot, sourceColumnIndex, unitIndex), scale,
                    expectedTotals);
            }
        };
        addColumnTotals(0U, 1.0);
        addColumnTotals(1U, transferFraction);
        double maximumDrift = 0.0;
        for (std::size_t constituentIndex = 0U; constituentIndex < 8U; ++constituentIndex) {
            const double drift = std::abs(actualTotals[constituentIndex] - expectedTotals[constituentIndex]) /
                                 std::max(expectedTotals[constituentIndex], 1.0);
            maximumDrift = std::max(maximumDrift, drift);
        }
        return orderingIntact && seenSedimentary && maximumDrift < 1.0e-15;
    };

    const bool threeUnitDonorPreserved = verifyAdvectionOrderingForDonor(false);
    const bool fourUnitDonorPreserved = verifyAdvectionOrderingForDonor(true);
    requireSimulationCondition(
        failures, threeUnitDonorPreserved && fourUnitDonorPreserved,
        "Plate advection keeps 3-unit and 4-unit donor basal crystalline horizons strictly below marine sedimentary "
        "cover with < 1e-15 drift across all 8 constituents");
}

} // namespace

void runColumnStratigraphyAdvectionAndRoutingChecks(int& failures) {
    checkAirlessCarbonateSubductionMantleRouting(failures);
    checkBasalCrystallinePreservationDuringPlateAdvection(failures);
}

} // namespace derivean::simulation::test::columnStratigraphySuite
