#include "planet-columns/ColumnStratigraphyTestSupport.hpp"

#include "atmosphere-state/constant/AtmosphereConstants.hpp"
#include "chronology/constant/JulianTime.hpp"
#include "column-atmosphere/fn/AtmosphericRadiativeTransfer.hpp"
#include "column-atmosphere/fn/ColumnAtmosphereSurfaceCoupling.hpp"
#include "column-atmosphere/fn/DistributeSpatialCrustCarbonate.hpp"
#include "column-atmosphere/fn/EvolveColumnAtmosphereInternal.hpp"
#include "column-erosion/fn/EvolveColumnEvaporites.hpp"
#include "column-stratigraphy/constant/ColumnStratigraphyConstants.hpp"
#include "column-stratigraphy/fn/ColumnStratigraphyExcavation.hpp"
#include "column-tectonics/fn/ColumnPhaseEnthalpyBridge.hpp"
#include "column-tectonics/fn/EvaluateCrustalDifferentiationStages.hpp"
#include "planet-columns/fn/PlanetColumnBalance.hpp"
#include "planet-columns/fn/SyncPlanetColumnStratigraphy.hpp"
#include "planet-evolution/fn/InitializePlanetEvolution.hpp"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <numbers>
#include <optional>
#include <vector>

namespace derivean::simulation::test::columnStratigraphySuite {
namespace {

[[nodiscard]] double relativeDrift(double actual, double expected) noexcept {
    return std::abs(actual - expected) / std::max(std::abs(expected), 1.0);
}

[[nodiscard]] double totalSilicateWithCationAndDissolved(const planetColumns::PlanetColumnBalance& balance) noexcept {
    return balance.mantleMassKilograms + balance.basaltMassKilograms + balance.felsicMassKilograms +
           balance.atmosphericSilicateVaporMassKilograms + balance.boundCarbonateCationMassKilograms +
           balance.dissolvedSurfaceSilicaMassKilograms + balance.crustalPoreSilicaAndIronSoluteMassKilograms;
}

[[nodiscard]] std::optional<planetColumns::PlanetColumns> makeAuditPlanet(std::uint64_t seed, double felsicMeters,
                                                                          double temperatureKelvin, int& failures) {
    planetColumns::PlanetParameters parameters{};
    parameters.subdivisionLevel = 2U;
    parameters.seed = seed;
    parameters.enableAtmosphere = true;
    auto built = planetEvolution::initializePlanetColumns(parameters);
    requireSimulationCondition(failures, built.has_value(), "Conservation audit planet initializes");
    if (!built) {
        return std::nullopt;
    }
    setUniformCoolCrustState(*built, 7'000.0, felsicMeters, temperatureKelvin, 80'000.0);
    built->atmosphere.crustCarbonateCarbonDioxideMassKilograms = 0.0;
    return std::move(*built);
}

void checkEvaporiteClosedCycleSubductionAndUnclampedValidation(int& failures) {
    auto maybeColumns = makeAuditPlanet(42ULL, 12'000.0, 298.0, failures);
    if (!maybeColumns) {
        return;
    }
    auto columns = std::move(*maybeColumns);
    const double areaCellZero = std::max(columns.grid->cellAreasSquareMeters[0U], 1.0);
    columns.atmosphere.dissolvedSurfaceSaltMassKilograms = 2.0e15;
    columns.atmosphere.mantleSaltMassKilograms = 5.0e14;
    const auto balanceStart = planetColumns::computePlanetColumnBalance(columns);

    // Scarce-salt precipitation pass: demand exceeds available reservoir so uniform limiter caps exact debit.
    std::vector<double> demands(columns.columnCount(), 0.0);
    demands[0U] = 3.0e15;
    demands[1U] = 1.0e15;
    columnErosion::detail::commitLimitedEvaporitePrecipitationPass(columns, demands, 64U, nullptr);
    const auto balanceAfterDeposit = planetColumns::computePlanetColumnBalance(columns);

    // Request over-removal to verify exact actuallyRemoved accounting (Suspicion #2).
    const double actualEvaporiteZeroPerArea =
        columns.evaporiteThicknessMeters[0U] * columnStratigraphy::evaporiteGrainDensityKilogramsPerCubicMeter;
    const auto overRemoval = columnStratigraphy::removeExplicitConstituentsTopDownFromColumnStratigraphy(
        columns.stratigraphy, 0U, 0.0, 0.0, 0.0, 0.0, 0.0, 5.0 * actualEvaporiteZeroPerArea, 0.0, false);
    columns.atmosphere.dissolvedSurfaceSaltMassKilograms +=
        overRemoval.removedEvaporiteMassPerAreaKilogramsPerSquareMeter * areaCellZero;
    planetColumns::refreshColumnDerivedAggregatesFromStratigraphy(columns, 0U);
    const auto balanceAfterDissolve = planetColumns::computePlanetColumnBalance(columns);

    // Stack > 120 m evaporite (180 m), verify unclamped aggregate + validation, then subduct to mantle.
    const double deepEvaporiteMass =
        180.0 * columnStratigraphy::evaporiteGrainDensityKilogramsPerCubicMeter * areaCellZero;
    columns.atmosphere.dissolvedSurfaceSaltMassKilograms += deepEvaporiteMass;
    const auto balanceBeforeDeepStack = planetColumns::computePlanetColumnBalance(columns);
    std::fill(demands.begin(), demands.end(), 0.0);
    demands[0U] = deepEvaporiteMass;
    columnErosion::detail::commitLimitedEvaporitePrecipitationPass(columns, demands, 64U, nullptr);
    const double stackedThickness = columns.evaporiteThicknessMeters[0U];
    const auto unclampedValidation = planetColumns::validatePlanetColumnsState(columns);

    const double mantleSaltBeforeSubduction = columns.atmosphere.mantleSaltMassKilograms;
    const double recycledBasaltMass = 0.50 * columns.basaltMassKilograms[0U];
    columnTectonics::CellDifferentiationCommitInputs subductionInputs{};
    subductionInputs.recycleFraction = 0.50;
    subductionInputs.surfaceRecycleFraction = 0.50;
    subductionInputs.localRecycledBasaltMassKilograms = recycledBasaltMass;
    subductionInputs.localSubductionVolatileRecycleFraction = 0.50;
    subductionInputs.basaltChangeKilograms = -recycledBasaltMass;
    subductionInputs.mantleChangeKilograms = recycledBasaltMass;
    const auto commitResult =
        columnTectonics::detail::commitCellDifferentiationColumnState(columns, 0U, subductionInputs, 0.0, nullptr);
    columnTectonics::detail::reconcileTectonicRecycledCarbonateAndPoreFluid(
        columns, commitResult.recycledCarbonateCarbonDioxideKilograms, commitResult.recycledPoreFluidMassKilograms,
        commitResult.recycledEvaporiteSaltKilograms, commitResult.surfaceSoluteExchange,
        commitResult.deltaVolatileInternalEnergyJoules);
    const auto balanceAfterSubduction = planetColumns::computePlanetColumnBalance(columns);

    requireSimulationCondition(
        failures,
        columns.atmosphere.dissolvedSurfaceSaltMassKilograms >= 0.0 &&
            relativeDrift(balanceAfterDeposit.totalConservedEvaporiteSaltMassKilograms,
                          balanceStart.totalConservedEvaporiteSaltMassKilograms) < 1.0e-12 &&
            relativeDrift(balanceAfterDeposit.totalMassKilograms, balanceStart.totalMassKilograms) < 1.0e-12 &&
            relativeDrift(overRemoval.removedEvaporiteMassPerAreaKilogramsPerSquareMeter, actualEvaporiteZeroPerArea) <
                1.0e-9 &&
            relativeDrift(balanceAfterDissolve.totalConservedEvaporiteSaltMassKilograms,
                          balanceStart.totalConservedEvaporiteSaltMassKilograms) < 1.0e-12 &&
            stackedThickness > 179.0 && unclampedValidation.has_value() &&
            columns.atmosphere.mantleSaltMassKilograms > mantleSaltBeforeSubduction + 1.0e6 &&
            relativeDrift(balanceAfterSubduction.totalConservedEvaporiteSaltMassKilograms,
                          balanceBeforeDeepStack.totalConservedEvaporiteSaltMassKilograms) < 1.0e-12 &&
            relativeDrift(balanceAfterSubduction.totalMassKilograms, balanceBeforeDeepStack.totalMassKilograms) <
                1.0e-12 &&
            planetColumns::validatePlanetColumnsState(columns).has_value(),
        "Evaporite precipitation limiter, exact over-removal accounting, >120 m unclamped validation, and subduction "
        "recycling conserve salt and total mass (< 1e-12)");
}

void checkUreyCarbonateCationAndDecarbonationConservation(int& failures) {
    auto maybeColumns = makeAuditPlanet(7ULL, 12'000.0, 295.0, failures);
    if (!maybeColumns) {
        return;
    }
    auto columns = std::move(*maybeColumns);
    const double planetRadius = std::max(columns.parameters.referenceRadiusMeters, 1.0);
    const double sphereArea = 4.0 * std::numbers::pi * planetRadius * planetRadius;
    columns.atmosphere.atmosphericCarbonDioxideMassKilograms = 1.0e18;
    columnAtmosphere::refreshHydrostaticAtmosphereState(
        columns.atmosphere, columns.parameters.surfaceGravityMetersPerSecondSquared, sphereArea, 295.0);
    const auto balanceBefore = planetColumns::computePlanetColumnBalance(columns);
    const double silicateBefore = totalSilicateWithCationAndDissolved(balanceBefore);

    // Urey silicate carbonation: move 2e17 kg CO2 from atmosphere to crust carbonate and debit stoichiometric CaO.
    const double weatheredCarbonDioxide = 2.0e17;
    columns.atmosphere.atmosphericCarbonDioxideMassKilograms -= weatheredCarbonDioxide;
    columns.atmosphere.crustCarbonateCarbonDioxideMassKilograms += weatheredCarbonDioxide;
    columnAtmosphere::synchronizeSpatialCrustCarbonatePartition(columns, weatheredCarbonDioxide, 0.0, 0.0);
    const auto balanceAfterWeathering = planetColumns::computePlanetColumnBalance(columns);
    const double expectedBoundCation =
        weatheredCarbonDioxide * atmosphereState::stoichiometricCarbonateCationMassPerCarbonDioxideMass;

    // Bulk metamorphic decarbonation of half the carbonate, followed by local layered decarbonation at 1350 K.
    const double decarbonatedMass = 1.0e17;
    columns.atmosphere.crustCarbonateCarbonDioxideMassKilograms -= decarbonatedMass;
    columns.atmosphere.atmosphericCarbonDioxideMassKilograms += decarbonatedMass;
    columnAtmosphere::synchronizeSpatialCrustCarbonatePartition(columns, 0.0, 0.0, decarbonatedMass);
    for (std::uint32_t cellIndex = 0U; cellIndex < columns.columnCount(); ++cellIndex) {
        if (columns.crustCarbonateCarbonDioxideMassKilograms[cellIndex] > 0.0) {
            columns.surfaceTemperatureKelvin[cellIndex] = 1'350.0;
            columns.crustTemperatureKelvin[cellIndex] = 1'350.0;
        }
    }
    auto surfaceSummary = columnAtmosphere::summarizeGlobalSurfaceColumns(columns, nullptr);
    columnAtmosphere::AtmosphereOutgassingStepResult outgassingResult{};
    columnAtmosphere::ColumnAtmosphereStepSummary atmosphereSummary{};
    columnAtmosphere::detail::applyLayeredThermalDecarbonationAndDehydration(
        columns, surfaceSummary, 10.0e6 * chronology::secondsPerJulianYear,
        columns.parameters.surfaceGravityMetersPerSecondSquared, outgassingResult, atmosphereSummary, nullptr);
    columns.atmosphere.atmosphericCarbonDioxideMassKilograms += outgassingResult.stepCarbonDioxideSupplyKilograms;
    columnAtmosphere::refreshHydrostaticAtmosphereState(
        columns.atmosphere, columns.parameters.surfaceGravityMetersPerSecondSquared, sphereArea, 295.0);
    const auto balanceAfterDecarbonation = planetColumns::computePlanetColumnBalance(columns);

    requireSimulationCondition(
        failures,
        relativeDrift(balanceAfterWeathering.boundCarbonateCationMassKilograms, expectedBoundCation) < 1.0e-12 &&
            relativeDrift(totalSilicateWithCationAndDissolved(balanceAfterWeathering), silicateBefore) < 1.0e-12 &&
            relativeDrift(balanceAfterWeathering.totalMassKilograms, balanceBefore.totalMassKilograms) < 1.0e-12 &&
            relativeDrift(balanceAfterWeathering.totalInternalEnergyJoules, balanceBefore.totalInternalEnergyJoules) <
                1.0e-12 &&
            balanceAfterDecarbonation.spatialCrustCarbonateMassKilograms < 0.5 * weatheredCarbonDioxide &&
            relativeDrift(totalSilicateWithCationAndDissolved(balanceAfterDecarbonation), silicateBefore) < 1.0e-12 &&
            relativeDrift(balanceAfterDecarbonation.totalConservedCarbonDioxideMassKilograms,
                          balanceBefore.totalConservedCarbonDioxideMassKilograms) < 1.0e-12 &&
            relativeDrift(balanceAfterDecarbonation.totalMassKilograms, balanceBefore.totalMassKilograms) < 1.0e-12 &&
            relativeDrift(balanceAfterDecarbonation.totalInternalEnergyJoules,
                          balanceBefore.totalInternalEnergyJoules) < 1.0e-12 &&
            planetColumns::validatePlanetColumnsState(columns).has_value(),
        "Urey carbonate CaO debit, bulk metamorphic decarbonation, and local layered decarbonation conserve silicate, "
        "CO2, total mass, and energy (< 1e-12)");
}

} // namespace

void runColumnPoreSoluteAuditChecks(int& failures);
void runColumnPoreSolutePartitionRegressionChecks(int& failures);

void runColumnConservationAuditChecks(int& failures) {
    checkEvaporiteClosedCycleSubductionAndUnclampedValidation(failures);
    checkUreyCarbonateCationAndDecarbonationConservation(failures);
    runColumnPoreSoluteAuditChecks(failures);
    runColumnPoreSolutePartitionRegressionChecks(failures);
}

} // namespace derivean::simulation::test::columnStratigraphySuite
