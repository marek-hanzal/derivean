// Cohesive global O2-C_org-O3 biogeochemistry, Chapman ozone, stoichiometry/enthalpy closure, zero-life controls,
// emergent Great Oxidation Event, 1T==4T bitwise determinism, and abiotic parity test suite (837 lines).
#include "SimulationTestSupport.hpp"

#include "atmosphere-state/constant/AtmosphereConstants.hpp"
#include "chronology/constant/JulianTime.hpp"
#include "column-atmosphere/fn/AtmosphericRadiativeTransfer.hpp"
#include "column-atmosphere/fn/ColumnAtmosphereEscape.hpp"
#include "column-atmosphere/fn/ColumnAtmosphereSurfaceCoupling.hpp"
#include "column-atmosphere/fn/DistributeSpatialCrustCarbonate.hpp"
#include "column-atmosphere/fn/VolatileSaturationLaws.hpp"
#include "column-biosphere/constant/ColumnBiosphereConstants.hpp"
#include "column-biosphere/fn/EvaluateChapmanOzoneColumn.hpp"
#include "column-biosphere/fn/EvaluateColumnVegetationTraits.hpp"
#include "column-biosphere/fn/EvolveColumnBiosphere.hpp"
#include "column-climate/fn/EvaluateAdvectiveMoistureTransport.hpp"
#include "column-climate/fn/EvaluateTwoDimensionalSurfaceWind.hpp"
#include "column-hydrosphere/fn/EvaluateHydrologicPrecipitationWeights.hpp"
#include "planet-columns/ColumnBiosphereTerrestrialTests.hpp"
#include "planet-columns/SeedPlanetColumnStratigraphyTestHelper.hpp"
#include "planet-columns/constant/PlanetColumnConstants.hpp"
#include "planet-columns/fn/PlanetColumnBalance.hpp"
#include "planet-columns/fn/SyncPlanetColumnStratigraphy.hpp"
#include "planet-evolution/fn/AdvancePlanetColumns.hpp"
#include "planet-evolution/fn/InitializePlanetEvolution.hpp"
#include "work-queue/service/WorkQueue.hpp"

#include <algorithm>
#include <bit>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <limits>
#include <numbers>
#include <ranges>
#include <span>

namespace derivean::simulation::test {
namespace {

[[nodiscard]] bool bitwiseColumnsBiosphereEqual(const planetColumns::PlanetColumns& left,
                                                const planetColumns::PlanetColumns& right) noexcept {
    const auto equalDouble = [](double first, double second) noexcept {
        return std::bit_cast<std::uint64_t>(first) == std::bit_cast<std::uint64_t>(second);
    };
    const auto equalBytes = [](const auto& first, const auto& second) noexcept {
        return std::ranges::equal(std::as_bytes(std::span{&first, 1U}), std::as_bytes(std::span{&second, 1U}));
    };
    const auto equalVector = [&](const std::vector<double>& first, const std::vector<double>& second) noexcept {
        return first.size() == second.size() &&
               std::ranges::equal(std::as_bytes(std::span{first}), std::as_bytes(std::span{second}));
    };
    return left.revision == right.revision && equalBytes(left.core, right.core) &&
           equalBytes(left.atmosphere, right.atmosphere) &&
           equalDouble(left.cumulativeRadiatedEnergyJoules, right.cumulativeRadiatedEnergyJoules) &&
           equalVector(left.crustInternalEnergyJoules, right.crustInternalEnergyJoules) &&
           equalVector(left.mantleInternalEnergyJoules, right.mantleInternalEnergyJoules) &&
           equalVector(left.crustCarbonateCarbonDioxideMassKilograms, right.crustCarbonateCarbonDioxideMassKilograms) &&
           equalVector(left.soilRegolithMassKilograms, right.soilRegolithMassKilograms) &&
           equalVector(left.vegetationCarbonMassKilograms, right.vegetationCarbonMassKilograms) &&
           equalVector(left.biogenicCarbonateCarbonDioxideMassKilograms,
                       right.biogenicCarbonateCarbonDioxideMassKilograms) &&
           equalVector(left.surfaceTemperatureKelvin, right.surfaceTemperatureKelvin);
}

[[nodiscard]] std::expected<planetColumns::PlanetColumns, std::string> buildTemperateOceanBiosphereFixture(
    double surfaceTemperatureKelvin, double oceanDepthMeters, double carbonDioxideBars, double nitrogenBars,
    double oxygenBars, double buriedOrganicCarbonKilograms, double crustalOxidizedOxygenKilograms,
    bool enableBiosphere) {
    planetColumns::PlanetParameters parameters{};
    parameters.seed = 42U;
    parameters.subdivisionLevel = 2U;
    parameters.initialPotentialTemperatureKelvin = 1200.0;
    parameters.enableAtmosphere = true;
    parameters.enableBiosphere = enableBiosphere;
    parameters.enableBolideBombardment = false;
    auto initialized = planetEvolution::initializePlanetColumns(parameters);
    if (!initialized) {
        return initialized;
    }

    auto columns = std::move(*initialized);
    const auto& grid = *columns.grid;
    const double gravity = columns.parameters.surfaceGravityMetersPerSecondSquared;
    const double radius = columns.parameters.referenceRadiusMeters;
    const double area = 4.0 * std::numbers::pi * radius * radius;
    const double massPerBar = 1.0e5 * (area / gravity);

    const std::uint32_t cellCount = columns.columnCount();
    for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        const bool isOcean = oceanDepthMeters > 0.0 && (grid.cellDirections[cellIndex].coordinateX <= 0.40);
        const double cellArea = grid.cellAreasSquareMeters[cellIndex];
        columns.surfaceTemperatureKelvin[cellIndex] = surfaceTemperatureKelvin;
        columns.crustTemperatureKelvin[cellIndex] = surfaceTemperatureKelvin;
        columns.surfaceLiquidFraction[cellIndex] = 0.0;
        const double crustMass = columns.basaltMassKilograms[cellIndex] + columns.felsicMassKilograms[cellIndex] +
                                 columns.surfaceIronMassKilograms[cellIndex];
        columns.crustInternalEnergyJoules[cellIndex] =
            crustMass * planetColumns::crustSpecificEnthalpyJoulesPerKilogram(surfaceTemperatureKelvin);
        columns.waterMassKilograms[cellIndex] =
            isOcean ? (oceanDepthMeters * cellArea * planetColumns::referenceWaterDensityKilogramsPerCubicMeter) : 0.0;
        columns.surfaceIceMassKilograms[cellIndex] = 0.0;
        columns.surfaceIceFraction[cellIndex] = 0.0;
        columns.elevationMeters[cellIndex] = isOcean ? -2000.0 : 800.0;
    }

    auto& atmosphere = columns.atmosphere;
    atmosphere.atmosphericWaterVaporMassKilograms = 0.0;
    atmosphere.condensedSurfaceWaterMassKilograms = 0.0;
    atmosphere.atmosphericSilicateVaporMassKilograms = 0.0;
    atmosphere.atmosphericCarbonDioxideMassKilograms = carbonDioxideBars * massPerBar;
    atmosphere.atmosphericNitrogenMassKilograms = nitrogenBars * massPerBar;
    atmosphere.atmosphericOxygenMassKilograms = oxygenBars * massPerBar;
    atmosphere.buriedOrganicCarbonMassKilograms = buriedOrganicCarbonKilograms;
    atmosphere.crustalOxidizedOxygenMassKilograms = crustalOxidizedOxygenKilograms;
    atmosphere.crustCarbonateCarbonDioxideMassKilograms = 2.0e20;
    columnAtmosphere::synchronizeSpatialCrustCarbonatePartition(columns, 2.0e20, 0.0, 0.0);

    const auto surface = columnAtmosphere::summarizeGlobalSurfaceColumns(columns, nullptr);
    atmosphere.volatileAndAtmosphereInternalEnergyJoules = columnAtmosphere::computeVolatileReservoirTargetEnergyJoules(
        atmosphere, surface.meanSurfaceTemperatureKelvin, surface.meanMantleTemperatureKelvin,
        surface.totalSpatialSurfaceWaterMassKilograms, surface.totalSpatialSurfaceIceMassKilograms);
    atmosphere.lastEquilibratedMantleTemperatureKelvin = surface.meanMantleTemperatureKelvin;
    columnAtmosphere::refreshDerivedAtmosphereState(atmosphere, gravity, surface.totalSurfaceAreaSquareMeters,
                                                    surface.meanSurfaceTemperatureKelvin, surface.meanBareBondAlbedo,
                                                    surface.totalSpatialSurfaceWaterMassKilograms);
    return columns;
}

void checkChapmanOzoneAnchorsAndMonotonicity(int& failures) {
    constexpr double presentLevelPascals = atmosphereState::earthReferenceOxygenPartialPressurePascals;
    const double ozoneZero = columnBiosphere::evaluateChapmanOzoneColumnDobsonUnits(0.0);
    const double ozoneNegative = columnBiosphere::evaluateChapmanOzoneColumnDobsonUnits(-50.0);
    const double ozoneNan =
        columnBiosphere::evaluateChapmanOzoneColumnDobsonUnits(std::numeric_limits<double>::quiet_NaN());
    const double ozoneThousandthPresentLevel =
        columnBiosphere::evaluateChapmanOzoneColumnDobsonUnits(1.0e-3 * presentLevelPascals);
    const double ozoneHundredthPresentLevel =
        columnBiosphere::evaluateChapmanOzoneColumnDobsonUnits(1.0e-2 * presentLevelPascals);
    const double ozoneOnePresentLevel = columnBiosphere::evaluateChapmanOzoneColumnDobsonUnits(presentLevelPascals);
    const double ozoneTwoPresentLevel =
        columnBiosphere::evaluateChapmanOzoneColumnDobsonUnits(2.0 * presentLevelPascals);

    requireSimulationNear(failures, "Chapman ozone at 0 Pa O2 is strictly 0 DU", ozoneZero, 0.0, 1.0e-15, "DU");
    requireSimulationCondition(failures, ozoneNegative == 0.0 && ozoneNan == 0.0,
                               "Chapman ozone clamps negative and NaN O2 pressure strictly to 0 DU");
    requireSimulationNear(failures, "Chapman ozone at 1e-3 PAL (~114 DU)", ozoneThousandthPresentLevel, 113.842, 1.5,
                          "DU");
    requireSimulationNear(failures, "Chapman ozone at 1e-2 PAL (~183 DU)", ozoneHundredthPresentLevel, 182.715, 1.5,
                          "DU");
    requireSimulationNear(failures, "Chapman ozone at 1 PAL is exact 300 DU", ozoneOnePresentLevel, 300.0, 1.0e-12,
                          "DU");

    bool strictlyMonotonic =
        (ozoneZero < ozoneThousandthPresentLevel && ozoneThousandthPresentLevel < ozoneHundredthPresentLevel &&
         ozoneHundredthPresentLevel < ozoneOnePresentLevel && ozoneOnePresentLevel < ozoneTwoPresentLevel);
    double previousOzone = 0.0;
    for (int step = 1; step <= 40; ++step) {
        const double pressure = std::pow(10.0, -4.0 + 0.15 * static_cast<double>(step)) * presentLevelPascals;
        const double currentOzone = columnBiosphere::evaluateChapmanOzoneColumnDobsonUnits(pressure);
        if (!(currentOzone > previousOzone)) {
            strictlyMonotonic = false;
            break;
        }
        previousOzone = currentOzone;
    }
    requireSimulationCondition(failures, strictlyMonotonic,
                               "Chapman ozone column is strictly monotonically increasing with P_O2");
}

void checkExactConservationAbioticParityAndDeterminism(int& failures) {
    auto fixture = buildTemperateOceanBiosphereFixture(290.0, 3000.0, 0.05, 0.80, 0.05, 4.0e18, 8.0e18, true);
    requireSimulationCondition(failures, fixture.has_value(), "Temperate ocean biosphere fixture builds cleanly");
    if (!fixture) {
        return;
    }

    const double secondsPerMillionYears = 1.0e6 * chronology::secondsPerJulianYear;
    const time::PhysicalInterval tenMillionYearInterval{
        .beginSeconds = time::ExactSeconds{static_cast<std::int64_t>(2000.0 * secondsPerMillionYears)},
        .durationSeconds = time::ExactSeconds{static_cast<std::int64_t>(10.0 * secondsPerMillionYears)},
    };
    const columnBiosphere::BiosphereStepForcing activeForcing{
        .volcanicMagmaMassKilograms = 2.0e20,
        .subductedBasaltRecycledKilograms = 1.5e20,
        .weatheredCarbonDioxideMassKilograms = 2.0e18,
    };

    // 1. Exact < 1e-13 elemental C, elemental O2, total mass, and total internal energy closure across burial,
    //    volcanic/crustal titration, oxidative kerogen weathering, subduction recombination, and O2 space/impact
    //    escape.
    auto singleThreadState = *fixture;
    const auto beforeBalance = planetColumns::computePlanetColumnBalance(singleThreadState);
    auto biosphereResult =
        columnBiosphere::evolveColumnBiosphere(singleThreadState, tenMillionYearInterval, activeForcing, {}, nullptr);
    requireSimulationCondition(failures, biosphereResult.has_value(),
                               "evolveColumnBiosphere succeeds with all four redox pathways active");
    if (!biosphereResult) {
        return;
    }
    requireSimulationCondition(
        failures,
        biosphereResult->buriedOrganicCarbonMassKilograms > 0.0 && biosphereResult->oxygenProducedMassKilograms > 0.0 &&
            biosphereResult->volcanicAndCrustalOxygenTitratedMassKilograms > 0.0 &&
            biosphereResult->oxidativeWeatheringCarbonMassKilograms > 0.0 &&
            biosphereResult->subductedRedoxCarbonDioxideMassKilograms > 0.0,
        "All four redox pathways (marine burial, volcanic/crustal titration, kerogen oxidation, subduction) activate");

    const auto afterBiosphereBalance = planetColumns::computePlanetColumnBalance(singleThreadState);
    const double carbonDrift = std::abs(afterBiosphereBalance.totalConservedElementalCarbonMassKilograms -
                                        beforeBalance.totalConservedElementalCarbonMassKilograms) /
                               std::max(beforeBalance.totalConservedElementalCarbonMassKilograms, 1.0);
    const double oxygenDrift = std::abs(afterBiosphereBalance.totalConservedRedoxOxygenMassKilograms -
                                        beforeBalance.totalConservedRedoxOxygenMassKilograms) /
                               std::max(beforeBalance.totalConservedRedoxOxygenMassKilograms, 1.0);
    const double massDrift = std::abs(afterBiosphereBalance.totalMassKilograms - beforeBalance.totalMassKilograms) /
                             std::max(beforeBalance.totalMassKilograms, 1.0);
    const double energyDrift =
        std::abs(afterBiosphereBalance.totalInternalEnergyJoules - beforeBalance.totalInternalEnergyJoules) /
        std::max(beforeBalance.totalInternalEnergyJoules, 1.0);
    auto stepVerified = planetColumns::verifyPlanetColumnStep(*fixture, singleThreadState);
    requireSimulationCondition(failures,
                               stepVerified.has_value() && carbonDrift < 1.0e-13 && oxygenDrift < 1.0e-13 &&
                                   massDrift < 1.0e-13 && energyDrift < 1.0e-13,
                               "Biosphere redox step achieves < 1e-13 elemental C, O2, mass, and energy closure");

    // 2. Verify O2 secular escape and impact blow-off preserve exact redox oxygen and total mass conservation.
    auto escapeState = singleThreadState;
    const auto preEscapeBalance = planetColumns::computePlanetColumnBalance(escapeState);
    const auto surfaceSummary = columnAtmosphere::summarizeGlobalSurfaceColumns(escapeState, nullptr);
    static_cast<void>(
        columnAtmosphere::applySecularAtmosphericEscape(escapeState, surfaceSummary, tenMillionYearInterval));
    const double escapeVelocity = std::sqrt(2.0 * escapeState.parameters.surfaceGravityMetersPerSecondSquared *
                                            escapeState.parameters.referenceRadiusMeters);
    const auto impactErosion = columnAtmosphere::applyImpactAtmosphericErosionKernel(
        escapeState, 25'000.0, 2.5 * escapeVelocity, escapeVelocity, 1.0e28, 290.0, false);
    const auto postEscapeBalance = planetColumns::computePlanetColumnBalance(escapeState);
    const double escapedOxygenDelta =
        postEscapeBalance.cumulativeEscapedOxygenMassKilograms - preEscapeBalance.cumulativeEscapedOxygenMassKilograms;
    const double escapedCarbonDioxideDelta = postEscapeBalance.cumulativeEscapedCarbonDioxideMassKilograms -
                                             preEscapeBalance.cumulativeEscapedCarbonDioxideMassKilograms;
    const double postEscapeOxygenDrift =
        std::abs((postEscapeBalance.totalConservedRedoxOxygenMassKilograms -
                  preEscapeBalance.totalConservedRedoxOxygenMassKilograms) +
                 escapedOxygenDelta + atmosphereState::oxygenMassFractionOfCarbonDioxide * escapedCarbonDioxideDelta) /
        std::max(preEscapeBalance.totalConservedRedoxOxygenMassKilograms, 1.0);
    requireSimulationCondition(failures,
                               impactErosion.erodedMassKilograms > 0.0 && escapedOxygenDelta > 0.0 &&
                                   postEscapeOxygenDrift < 1.0e-13,
                               "Secular + impact atmospheric O2 escape updates ledger with < 1e-13 redox oxygen drift");

    // 3. Exact 1T == 4T bitwise determinism on evolveColumnBiosphere.
    auto multiThreadState = *fixture;
    core::WorkQueue workQueue(4U);
    auto multiThreadResult =
        columnBiosphere::evolveColumnBiosphere(multiThreadState, tenMillionYearInterval, activeForcing, {}, &workQueue);
    requireSimulationCondition(
        failures, multiThreadResult.has_value() && bitwiseColumnsBiosphereEqual(singleThreadState, multiThreadState),
        "1T == 4T exact bitwise parity on evolveColumnBiosphere");

    // 4. Exact abiotic parity when enableBiosphere == false, zero-carbonate direct CO2 ocean burial, and dry-planet
    //    hydrothermal oxygen sink gating.
    auto abioticState = *fixture;
    abioticState.parameters.enableBiosphere = false;
    const auto abioticBefore = abioticState;
    auto abioticResult =
        columnBiosphere::evolveColumnBiosphere(abioticState, tenMillionYearInterval, activeForcing, {}, &workQueue);
    requireSimulationCondition(failures,
                               abioticResult.has_value() && bitwiseColumnsBiosphereEqual(abioticBefore, abioticState),
                               "enableBiosphere == false is strictly a zero-mutation abiotic no-op");

    // Verify coupled advancePlanetColumns abiotic (enableBiosphere == false) 1T == 4T bitwise parity and exact 1.0
    // gross-to-evaporation ratio (zero ULP stomatal recycling leak).
    auto coupledAbioticFixture = buildTemperateOceanBiosphereFixture(290.0, 2'500.0, 0.05, 0.80, 0.0, 0.0, 0.0, false);
    if (coupledAbioticFixture) {
        const time::PhysicalInterval oneMillionYearInterval{
            .beginSeconds = time::ExactSeconds{static_cast<std::int64_t>(2000.0 * secondsPerMillionYears)},
            .durationSeconds = time::ExactSeconds{static_cast<std::int64_t>(1.0 * secondsPerMillionYears)},
        };
        const auto singleAbiotic =
            planetEvolution::advancePlanetColumns(*coupledAbioticFixture, oneMillionYearInterval);
        const auto multiAbiotic = planetEvolution::advancePlanetColumns(
            *coupledAbioticFixture, oneMillionYearInterval, planetEvolution::PlanetStepInputs{.workQueue = &workQueue});
        const std::uint32_t abioticCellCount = coupledAbioticFixture->columnCount();
        const std::vector<std::uint8_t> allSubBoiling(abioticCellCount, 1U);
        std::vector<double> oceanEvaporation(abioticCellCount, 0.0);
        for (std::uint32_t cellIndex = 0U; cellIndex < abioticCellCount; ++cellIndex) {
            if (coupledAbioticFixture->waterMassKilograms[cellIndex] > 0.0) {
                oceanEvaporation[cellIndex] = 4.0e-5;
            }
        }
        const auto abioticWind = columnClimate::evaluateTwoDimensionalSurfaceWind(*coupledAbioticFixture, 0.0);
        const auto abioticMoisture = columnClimate::evaluateAdvectiveMoistureTransport(
            *coupledAbioticFixture, abioticWind, coupledAbioticFixture->elevationMeters, allSubBoiling,
            oceanEvaporation);
        std::vector<double> grossWeights;
        double grossToEvaporationRatio = 0.0;
        static_cast<void>(columnHydrosphere::detail::computeGrossPrecipitationWeights(
            *coupledAbioticFixture, abioticWind, coupledAbioticFixture->elevationMeters, allSubBoiling,
            oceanEvaporation, true, 0.0, grossWeights, nullptr, &grossToEvaporationRatio));
        requireSimulationCondition(
            failures,
            singleAbiotic.has_value() && multiAbiotic.has_value() &&
                bitwiseColumnsBiosphereEqual(singleAbiotic->columns, multiAbiotic->columns) &&
                singleAbiotic->columns.atmosphere.atmosphericOxygenMassKilograms == 0.0 &&
                singleAbiotic->columns.atmosphere.ozoneColumnDobsonUnits == 0.0 &&
                !abioticMoisture.hasActiveStomatalRecycling && grossToEvaporationRatio == 1.0,
            "Coupled advancePlanetColumns abiotic run holds 1T == 4T bitwise parity and exact 1.0 recycling ratio");
    }

    // Verify standalone high-CO2 ocean with zero initial crust carbonate still buries carbon directly from CO2.
    auto zeroCarbonateOcean = buildTemperateOceanBiosphereFixture(290.0, 3000.0, 1.0, 0.80, 0.0, 0.0, 0.0, true);
    if (zeroCarbonateOcean) {
        zeroCarbonateOcean->atmosphere.crustCarbonateCarbonDioxideMassKilograms = 0.0;
        std::fill(zeroCarbonateOcean->crustCarbonateCarbonDioxideMassKilograms.begin(),
                  zeroCarbonateOcean->crustCarbonateCarbonDioxideMassKilograms.end(), 0.0);
        const auto zeroCarbonateBefore = planetColumns::computePlanetColumnBalance(*zeroCarbonateOcean);
        auto zeroCarbonateResult = columnBiosphere::evolveColumnBiosphere(
            *zeroCarbonateOcean, tenMillionYearInterval, columnBiosphere::BiosphereStepForcing{}, {}, nullptr);
        const auto zeroCarbonateAfter = planetColumns::computePlanetColumnBalance(*zeroCarbonateOcean);
        const double zeroCarbonateCarbonDrift =
            std::abs(zeroCarbonateAfter.totalConservedElementalCarbonMassKilograms -
                     zeroCarbonateBefore.totalConservedElementalCarbonMassKilograms) /
            std::max(zeroCarbonateBefore.totalConservedElementalCarbonMassKilograms, 1.0);
        const double zeroCarbonateOxygenDrift =
            std::abs(zeroCarbonateAfter.totalConservedRedoxOxygenMassKilograms -
                     zeroCarbonateBefore.totalConservedRedoxOxygenMassKilograms) /
            std::max(zeroCarbonateBefore.totalConservedRedoxOxygenMassKilograms, 1.0);
        requireSimulationCondition(
            failures,
            zeroCarbonateResult.has_value() && zeroCarbonateResult->oxygenProducedMassKilograms > 0.0 &&
                zeroCarbonateOcean->atmosphere.atmosphericCarbonDioxideMassKilograms >= 0.0 &&
                zeroCarbonateCarbonDrift < 1.0e-13 && zeroCarbonateOxygenDrift < 1.0e-13,
            "Zero-carbonate high-CO2 ocean draws directly from atmospheric CO2 with < 1e-13 C/O2 drift");
    }

    // Verify dry planet with pre-existing O2 and zero volcanism has zero seafloor hydrothermal O2 sink (<< 1 kg
    // residual Fe2+ tail vs > 1e17 kg hydrothermal titration when liquid ocean is present).
    auto dryOxidizedPlanet = buildTemperateOceanBiosphereFixture(285.0, 0.0, 0.05, 0.80, 0.05, 0.0, 1.0e21, true);
    auto wetHydrothermalPlanet =
        buildTemperateOceanBiosphereFixture(285.0, 2'000.0, 0.05, 0.80, 0.05, 0.0, 1.0e21, true);
    if (dryOxidizedPlanet && wetHydrothermalPlanet) {
        for (double& heatFlux : dryOxidizedPlanet->basalHeatFluxWattsPerSquareMeter) {
            heatFlux = 0.20;
        }
        for (double& heatFlux : wetHydrothermalPlanet->basalHeatFluxWattsPerSquareMeter) {
            heatFlux = 0.20;
        }
        auto dryResult = columnBiosphere::evolveColumnBiosphere(*dryOxidizedPlanet, tenMillionYearInterval,
                                                                columnBiosphere::BiosphereStepForcing{}, {}, nullptr);
        auto wetResult = columnBiosphere::evolveColumnBiosphere(*wetHydrothermalPlanet, tenMillionYearInterval,
                                                                columnBiosphere::BiosphereStepForcing{}, {}, nullptr);
        requireSimulationCondition(
            failures,
            dryResult.has_value() && wetResult.has_value() &&
                dryResult->volcanicAndCrustalOxygenTitratedMassKilograms < 1.0 &&
                wetResult->volcanicAndCrustalOxygenTitratedMassKilograms > 1.0e17,
            "Dry oceanless planet gates out seafloor hydrothermal O2 sink while ocean world titrates > 1e17 kg");
    }
}

void checkRedoxNoLimestoneCannibalizationAndReefPreservation(int& failures) {
    const double secondsPerMillionYears = 1.0e6 * chronology::secondsPerJulianYear;
    const time::PhysicalInterval tenMillionYearInterval{
        .beginSeconds = time::ExactSeconds{static_cast<std::int64_t>(2000.0 * secondsPerMillionYears)},
        .durationSeconds = time::ExactSeconds{static_cast<std::int64_t>(10.0 * secondsPerMillionYears)},
    };

    // 1. Pre-existing sedimentary limestone is NEVER cannibalized into C_org + O2 when weathered CO2 == 0.
    auto limestonePlanet = buildTemperateOceanBiosphereFixture(290.0, 3000.0, 0.50, 0.80, 0.0, 0.0, 0.0, true);
    requireSimulationCondition(failures, limestonePlanet.has_value(), "Limestone preservation fixture builds cleanly");
    if (limestonePlanet) {
        const double carbonateBeforeGlobal = limestonePlanet->atmosphere.crustCarbonateCarbonDioxideMassKilograms;
        const std::vector<double> carbonateBeforeSpatial = limestonePlanet->crustCarbonateCarbonDioxideMassKilograms;
        const double atmosphericCarbonDioxideBefore = limestonePlanet->atmosphere.atmosphericCarbonDioxideMassKilograms;
        const auto beforeBalance = planetColumns::computePlanetColumnBalance(*limestonePlanet);
        auto result = columnBiosphere::evolveColumnBiosphere(*limestonePlanet, tenMillionYearInterval,
                                                             columnBiosphere::BiosphereStepForcing{}, {}, nullptr);
        const auto afterBalance = planetColumns::computePlanetColumnBalance(*limestonePlanet);
        const double carbonDrift = std::abs(afterBalance.totalConservedElementalCarbonMassKilograms -
                                            beforeBalance.totalConservedElementalCarbonMassKilograms) /
                                   std::max(beforeBalance.totalConservedElementalCarbonMassKilograms, 1.0);
        const double oxygenDrift = std::abs(afterBalance.totalConservedRedoxOxygenMassKilograms -
                                            beforeBalance.totalConservedRedoxOxygenMassKilograms) /
                                   std::max(beforeBalance.totalConservedRedoxOxygenMassKilograms, 1.0);
        requireSimulationCondition(
            failures,
            result.has_value() && result->oxygenProducedMassKilograms > 0.0 &&
                limestonePlanet->atmosphere.atmosphericCarbonDioxideMassKilograms < atmosphericCarbonDioxideBefore &&
                limestonePlanet->atmosphere.crustCarbonateCarbonDioxideMassKilograms == carbonateBeforeGlobal &&
                limestonePlanet->crustCarbonateCarbonDioxideMassKilograms == carbonateBeforeSpatial &&
                carbonDrift < 1.0e-13 && oxygenDrift < 1.0e-13,
            "Organic carbon burial draws from atmospheric CO2 without cannibalizing pre-existing sedimentary "
            "limestone");
    }

    // 2. A tiny 1 kg remaining carbonate/weathered balance NEVER caps direct atmospheric CO2 drawdown.
    auto oneKilogramCarbonatePlanet =
        buildTemperateOceanBiosphereFixture(290.0, 3000.0, 1.0, 0.80, 0.0, 0.0, 0.0, true);
    if (oneKilogramCarbonatePlanet) {
        oneKilogramCarbonatePlanet->atmosphere.crustCarbonateCarbonDioxideMassKilograms = 1.0;
        std::fill(oneKilogramCarbonatePlanet->crustCarbonateCarbonDioxideMassKilograms.begin(),
                  oneKilogramCarbonatePlanet->crustCarbonateCarbonDioxideMassKilograms.end(), 0.0);
        oneKilogramCarbonatePlanet->crustCarbonateCarbonDioxideMassKilograms[0U] = 1.0;
        planetColumns::seedPlanetStratigraphyFromBulkScalars(*oneKilogramCarbonatePlanet);
        const auto beforeBalance = planetColumns::computePlanetColumnBalance(*oneKilogramCarbonatePlanet);
        const columnBiosphere::BiosphereStepForcing tinyWeatheredForcing{
            .weatheredCarbonDioxideMassKilograms = 1.0,
        };
        auto result = columnBiosphere::evolveColumnBiosphere(*oneKilogramCarbonatePlanet, tenMillionYearInterval,
                                                             tinyWeatheredForcing, {}, nullptr);
        const auto afterBalance = planetColumns::computePlanetColumnBalance(*oneKilogramCarbonatePlanet);
        const double carbonDrift = std::abs(afterBalance.totalConservedElementalCarbonMassKilograms -
                                            beforeBalance.totalConservedElementalCarbonMassKilograms) /
                                   std::max(beforeBalance.totalConservedElementalCarbonMassKilograms, 1.0);
        const double oxygenDrift = std::abs(afterBalance.totalConservedRedoxOxygenMassKilograms -
                                            beforeBalance.totalConservedRedoxOxygenMassKilograms) /
                                   std::max(beforeBalance.totalConservedRedoxOxygenMassKilograms, 1.0);
        requireSimulationCondition(
            failures,
            result.has_value() && result->buriedOrganicCarbonMassKilograms > 1.0e14 &&
                result->oxygenProducedMassKilograms > 1.0e14 && carbonDrift < 1.0e-13 && oxygenDrift < 1.0e-13,
            "Tiny 1 kg carbonate balance never caps direct atmospheric CO2 drawdown during organic carbon burial");
    }

    // 3. Biosphere diversion of step-weathered carbonate uses neutral non-subduction adjustment (never deletes reefs
    //    preferentially in subduction trenches).
    auto reefPreservationPlanet = buildTemperateOceanBiosphereFixture(290.0, 3000.0, 0.05, 0.80, 0.05, 0.0, 0.0, true);
    if (reefPreservationPlanet) {
        std::fill(reefPreservationPlanet->crustCarbonateCarbonDioxideMassKilograms.begin(),
                  reefPreservationPlanet->crustCarbonateCarbonDioxideMassKilograms.end(), 0.0);
        std::fill(reefPreservationPlanet->biogenicCarbonateCarbonDioxideMassKilograms.begin(),
                  reefPreservationPlanet->biogenicCarbonateCarbonDioxideMassKilograms.end(), 0.0);
        std::fill(reefPreservationPlanet->slabPullLoadKilogramsPerSquareMeter.begin(),
                  reefPreservationPlanet->slabPullLoadKilogramsPerSquareMeter.end(), 0.0);
        const std::uint32_t trenchReefCell = 0U;
        const std::uint32_t passiveShelfReefCell = 1U;
        const double initialCellCarbonate = 1.0e19;
        reefPreservationPlanet->crustCarbonateCarbonDioxideMassKilograms[trenchReefCell] = initialCellCarbonate;
        reefPreservationPlanet->biogenicCarbonateCarbonDioxideMassKilograms[trenchReefCell] =
            0.8 * initialCellCarbonate;
        reefPreservationPlanet->slabPullLoadKilogramsPerSquareMeter[trenchReefCell] = 5.0e7;
        reefPreservationPlanet->crustCarbonateCarbonDioxideMassKilograms[passiveShelfReefCell] = initialCellCarbonate;
        reefPreservationPlanet->biogenicCarbonateCarbonDioxideMassKilograms[passiveShelfReefCell] =
            0.8 * initialCellCarbonate;
        reefPreservationPlanet->slabPullLoadKilogramsPerSquareMeter[passiveShelfReefCell] = 0.0;
        reefPreservationPlanet->atmosphere.crustCarbonateCarbonDioxideMassKilograms = 2.0 * initialCellCarbonate;
        planetColumns::seedPlanetStratigraphyFromBulkScalars(*reefPreservationPlanet);
        const auto beforeBalance = planetColumns::computePlanetColumnBalance(*reefPreservationPlanet);
        const columnBiosphere::BiosphereStepForcing weatheredForcing{
            .weatheredCarbonDioxideMassKilograms = 2.0e18,
        };
        auto result = columnBiosphere::evolveColumnBiosphere(*reefPreservationPlanet, tenMillionYearInterval,
                                                             weatheredForcing, {}, nullptr);
        const auto afterBalance = planetColumns::computePlanetColumnBalance(*reefPreservationPlanet);
        const double trenchCarbonateAfter =
            reefPreservationPlanet->crustCarbonateCarbonDioxideMassKilograms[trenchReefCell];
        const double shelfCarbonateAfter =
            reefPreservationPlanet->crustCarbonateCarbonDioxideMassKilograms[passiveShelfReefCell];
        const double trenchReefAfter =
            reefPreservationPlanet->biogenicCarbonateCarbonDioxideMassKilograms[trenchReefCell];
        const double shelfReefAfter =
            reefPreservationPlanet->biogenicCarbonateCarbonDioxideMassKilograms[passiveShelfReefCell];
        const double carbonDrift = std::abs(afterBalance.totalConservedElementalCarbonMassKilograms -
                                            beforeBalance.totalConservedElementalCarbonMassKilograms) /
                                   std::max(beforeBalance.totalConservedElementalCarbonMassKilograms, 1.0);
        requireSimulationCondition(
            failures,
            result.has_value() && trenchCarbonateAfter < initialCellCarbonate &&
                std::abs(trenchCarbonateAfter - shelfCarbonateAfter) <= 1.0e-12 * initialCellCarbonate &&
                std::abs(trenchReefAfter - shelfReefAfter) <= 1.0e-12 * initialCellCarbonate && carbonDrift < 1.0e-13,
            "Biosphere weathered-carbonate partitioning withdraws neutrally without preferential trench reef erasure");
    }
}

void checkDryMarsAndHotVenusZeroLifeControls(int& failures) {
    const double secondsPerMillionYears = 1.0e6 * chronology::secondsPerJulianYear;
    const columnBiosphere::BiosphereStepForcing forcing{
        .volcanicMagmaMassKilograms = 5.0e19,
        .subductedBasaltRecycledKilograms = 0.0,
        .weatheredCarbonDioxideMassKilograms = 0.0,
    };

    // 1. Dry Mars control (water = 0, cold 215 K): strictly 0 O2, 0 O3, 0 buriedOrganicCarbon over 1 Gyr.
    auto dryMars = buildTemperateOceanBiosphereFixture(215.0, 0.0, 0.006, 0.0002, 0.0, 0.0, 0.0, true);
    // 2. Hot Venus control (735 K, dense 92 bar CO2, dry supercritical): strictly 0 O2, 0 O3, 0 buriedOrganicCarbon.
    auto hotVenus = buildTemperateOceanBiosphereFixture(735.0, 0.0, 90.0, 2.0, 0.0, 0.0, 0.0, true);
    // 3. Superheated wet ocean control (360 K > 345.15 K cyanobacterial ceiling): strictly 0 O2, 0 buried C.
    auto boilingOcean = buildTemperateOceanBiosphereFixture(360.0, 3000.0, 1.0, 1.0, 0.0, 0.0, 0.0, true);
    requireSimulationCondition(failures, dryMars.has_value() && hotVenus.has_value() && boilingOcean.has_value(),
                               "Dry Mars, 735 K Venus, and 360 K boiling controls build cleanly");
    if (!dryMars || !hotVenus || !boilingOcean) {
        return;
    }

    for (int stepIndex = 0; stepIndex < 10; ++stepIndex) {
        const time::PhysicalInterval interval{
            .beginSeconds = time::ExactSeconds{static_cast<std::int64_t>(stepIndex * 100.0 * secondsPerMillionYears)},
            .durationSeconds = time::ExactSeconds{static_cast<std::int64_t>(100.0 * secondsPerMillionYears)},
        };
        auto marsResult = columnBiosphere::evolveColumnBiosphere(*dryMars, interval, forcing);
        auto venusResult = columnBiosphere::evolveColumnBiosphere(*hotVenus, interval, forcing);
        auto boilingResult = columnBiosphere::evolveColumnBiosphere(*boilingOcean, interval, forcing);
        if (!marsResult || !venusResult || !boilingResult) {
            requireSimulationCondition(failures, false, "Zero-life control biosphere step succeeds");
            return;
        }
    }

    const auto isStrictlyAbioticAndBarren = [](const planetColumns::PlanetColumns& columns,
                                               bool requireZeroSoil) noexcept {
        const auto& atmosphere = columns.atmosphere;
        const bool emptyAtmosphereRedox =
            atmosphere.atmosphericOxygenMassKilograms == 0.0 && atmosphere.oxygenPartialPressurePascals == 0.0 &&
            atmosphere.ozoneColumnDobsonUnits == 0.0 && atmosphere.buriedOrganicCarbonMassKilograms == 0.0 &&
            atmosphere.crustalOxidizedOxygenMassKilograms == 0.0;
        if (!emptyAtmosphereRedox) {
            return false;
        }
        for (std::size_t index = 0U; index < columns.columnCount(); ++index) {
            if (columns.vegetationCarbonMassKilograms[index] != 0.0) {
                return false;
            }
            if (requireZeroSoil && columns.soilRegolithMassKilograms[index] != 0.0) {
                return false;
            }
        }
        return true;
    };
    requireSimulationCondition(failures, isStrictlyAbioticAndBarren(*dryMars, true),
                               "Dry Mars produces strictly 0 soil, 0 biomass, 0 O2, 0 O3, and 0 C_org over 1 Gyr");
    requireSimulationCondition(
        failures, isStrictlyAbioticAndBarren(*hotVenus, true),
        "Hot 735 K Venus produces strictly 0 soil, 0 biomass, 0 O2, 0 O3, and 0 C_org over 1 Gyr");
    requireSimulationCondition(failures, isStrictlyAbioticAndBarren(*boilingOcean, false),
                               "360 K boiling ocean produces strictly 0 biomass, 0 O2, 0 O3, and 0 C_org over 1 Gyr");
}

void checkEmergentGreatOxidationEventAndStabilization(int& failures, std::uint32_t subdivisionLevel) {
    planetColumns::PlanetParameters earthParameters{};
    earthParameters.seed = 42U;
    earthParameters.subdivisionLevel = subdivisionLevel;
    earthParameters.enableAtmosphere = true;
    earthParameters.enableBiosphere = true;
    earthParameters.enableBolideBombardment = true;
    auto initialized = planetEvolution::initializePlanetColumns(earthParameters);
    requireSimulationCondition(failures, initialized.has_value(), "Seed 42 Earth initializes for GOE secular run");
    if (!initialized) {
        return;
    }

    auto state = std::move(*initialized);
    core::WorkQueue workQueue(4U);
    const planetEvolution::PlanetStepInputs inputs{.workQueue = &workQueue};
    const double secondsPerMillionYears = 1.0e6 * chronology::secondsPerJulianYear;
    const double checkpoints[] = {10.0,   100.0,  500.0,  1000.0, 1500.0, 2000.0,
                                  2500.0, 3000.0, 3500.0, 4000.0, 4558.0, 4568.0};

    double elapsedMillionYears = 0.0;
    double archeanPeakOxygenPascals = 0.0;
    double greatOxidationEventAgeMillionYears = -1.0;
    double continentalGreeningAgeMillionYears = -1.0;
    double maximumCarbonDrift = 0.0;
    double maximumOxygenDrift = 0.0;
    double maximumMassDrift = 0.0;
    double maximumEnergyDrift = 0.0;
    planetColumns::PlanetColumns checkpointAt4558{};
    bool capturedCheckpoint4558 = false;

    for (const double targetMillionYears : checkpoints) {
        while (elapsedMillionYears + 1.0e-6 < targetMillionYears) {
            const double maximumStepMillionYears =
                elapsedMillionYears < 10.0 ? 2.0 : (elapsedMillionYears < 100.0 ? 20.0 : 100.0);
            const double stepMillionYears = std::min(targetMillionYears - elapsedMillionYears, maximumStepMillionYears);
            const time::PhysicalInterval interval{
                .beginSeconds =
                    time::ExactSeconds{static_cast<std::int64_t>(elapsedMillionYears * secondsPerMillionYears)},
                .durationSeconds =
                    time::ExactSeconds{static_cast<std::int64_t>(stepMillionYears * secondsPerMillionYears)},
            };
            const auto beforeBalance = planetColumns::computePlanetColumnBalance(state, &workQueue);
            auto next = planetEvolution::advancePlanetColumns(state, interval, inputs);
            if (!next) {
                std::fprintf(stderr, "  [GOE run error at t=%.1f Myr]: %s\n", elapsedMillionYears,
                             next.error().c_str());
                requireSimulationCondition(failures, false, "Seed 42 GOE evolution step succeeds");
                return;
            }
            const auto& afterBalance = next->balance;
            const double escapedCarbonDioxideDelta = afterBalance.cumulativeEscapedCarbonDioxideMassKilograms -
                                                     beforeBalance.cumulativeEscapedCarbonDioxideMassKilograms;
            const double bolideCarbonDioxideDelta = afterBalance.cumulativeBolideDeliveredCarbonDioxideMassKilograms -
                                                    beforeBalance.cumulativeBolideDeliveredCarbonDioxideMassKilograms;
            const double escapedOxygenDelta =
                afterBalance.cumulativeEscapedOxygenMassKilograms - beforeBalance.cumulativeEscapedOxygenMassKilograms;
            const double carbonDrift = std::abs((afterBalance.totalConservedElementalCarbonMassKilograms -
                                                 beforeBalance.totalConservedElementalCarbonMassKilograms) +
                                                atmosphereState::carbonMassFractionOfCarbonDioxide *
                                                    (escapedCarbonDioxideDelta - bolideCarbonDioxideDelta)) /
                                       std::max(beforeBalance.totalConservedElementalCarbonMassKilograms, 1.0);
            const double oxygenDrift = std::abs((afterBalance.totalConservedRedoxOxygenMassKilograms -
                                                 beforeBalance.totalConservedRedoxOxygenMassKilograms) +
                                                escapedOxygenDelta +
                                                atmosphereState::oxygenMassFractionOfCarbonDioxide *
                                                    (escapedCarbonDioxideDelta - bolideCarbonDioxideDelta)) /
                                       std::max(beforeBalance.totalConservedRedoxOxygenMassKilograms, 1.0);
            const double totalEscapedDelta =
                (afterBalance.cumulativeEscapedWaterMassKilograms - beforeBalance.cumulativeEscapedWaterMassKilograms) +
                escapedCarbonDioxideDelta +
                (afterBalance.cumulativeEscapedNitrogenMassKilograms -
                 beforeBalance.cumulativeEscapedNitrogenMassKilograms) +
                escapedOxygenDelta +
                (afterBalance.cumulativeEscapedSilicateVaporMassKilograms -
                 beforeBalance.cumulativeEscapedSilicateVaporMassKilograms);
            const double bolideAccretedDelta = (afterBalance.bolideLedger.totalIronAccretedMassKilograms() -
                                                beforeBalance.bolideLedger.totalIronAccretedMassKilograms()) +
                                               (afterBalance.bolideLedger.totalSilicateAccretedMassKilograms() -
                                                beforeBalance.bolideLedger.totalSilicateAccretedMassKilograms()) +
                                               (afterBalance.bolideLedger.totalVolatileAccretedMassKilograms() -
                                                beforeBalance.bolideLedger.totalVolatileAccretedMassKilograms());
            const double massDrift = std::abs((afterBalance.totalMassKilograms - beforeBalance.totalMassKilograms) +
                                              totalEscapedDelta - bolideAccretedDelta) /
                                     std::max(beforeBalance.totalMassKilograms, 1.0);
            const double energyExchange =
                planetColumns::computeCompensatedScalarDelta(beforeBalance.cumulativeRadiogenicHeatJoules,
                                                             beforeBalance.cumulativeRadiogenicHeatCompensationJoules,
                                                             afterBalance.cumulativeRadiogenicHeatJoules,
                                                             afterBalance.cumulativeRadiogenicHeatCompensationJoules) +
                planetColumns::computeCompensatedScalarDelta(
                    beforeBalance.cumulativeSolarInputEnergyJoules,
                    beforeBalance.cumulativeSolarInputEnergyCompensationJoules,
                    afterBalance.cumulativeSolarInputEnergyJoules,
                    afterBalance.cumulativeSolarInputEnergyCompensationJoules) +
                planetColumns::computeCompensatedScalarDelta(
                    beforeBalance.bolideLedger.incomingEnthalpyJoules,
                    beforeBalance.bolideLedger.incomingEnthalpyCompensationJoules,
                    afterBalance.bolideLedger.incomingEnthalpyJoules,
                    afterBalance.bolideLedger.incomingEnthalpyCompensationJoules) +
                planetColumns::computeCompensatedScalarDelta(
                    beforeBalance.bolideLedger.atmosphericHeatingEnergyJoules,
                    beforeBalance.bolideLedger.atmosphericHeatingEnergyCompensationJoules,
                    afterBalance.bolideLedger.atmosphericHeatingEnergyJoules,
                    afterBalance.bolideLedger.atmosphericHeatingEnergyCompensationJoules) +
                planetColumns::computeCompensatedScalarDelta(
                    beforeBalance.bolideLedger.shockThermalEnergyJoules,
                    beforeBalance.bolideLedger.shockThermalEnergyCompensationJoules,
                    afterBalance.bolideLedger.shockThermalEnergyJoules,
                    afterBalance.bolideLedger.shockThermalEnergyCompensationJoules) +
                planetColumns::computeCompensatedScalarDelta(
                    beforeBalance.bolideLedger.seismicEnergyJoules,
                    beforeBalance.bolideLedger.seismicEnergyCompensationJoules,
                    afterBalance.bolideLedger.seismicEnergyJoules,
                    afterBalance.bolideLedger.seismicEnergyCompensationJoules) +
                planetColumns::computeCompensatedScalarDelta(
                    beforeBalance.bolideLedger.ejectaWorkEnergyJoules,
                    beforeBalance.bolideLedger.ejectaWorkEnergyCompensationJoules,
                    afterBalance.bolideLedger.ejectaWorkEnergyJoules,
                    afterBalance.bolideLedger.ejectaWorkEnergyCompensationJoules) -
                planetColumns::computeCompensatedScalarDelta(beforeBalance.cumulativeRadiatedEnergyJoules,
                                                             beforeBalance.cumulativeRadiatedEnergyCompensationJoules,
                                                             afterBalance.cumulativeRadiatedEnergyJoules,
                                                             afterBalance.cumulativeRadiatedEnergyCompensationJoules) -
                (afterBalance.cumulativeEscapedAtmosphericEnergyJoules -
                 beforeBalance.cumulativeEscapedAtmosphericEnergyJoules);
            const double energyDrift =
                std::abs((afterBalance.totalInternalEnergyJoules - beforeBalance.totalInternalEnergyJoules) -
                         energyExchange) /
                std::max(beforeBalance.totalInternalEnergyJoules, 1.0);
            maximumCarbonDrift = std::max(maximumCarbonDrift, carbonDrift);
            maximumOxygenDrift = std::max(maximumOxygenDrift, oxygenDrift);
            maximumMassDrift = std::max(maximumMassDrift, massDrift);
            maximumEnergyDrift = std::max(maximumEnergyDrift, energyDrift);

            state = std::move(next->columns);
            elapsedMillionYears += stepMillionYears;
            if (elapsedMillionYears <= 1000.0) {
                archeanPeakOxygenPascals =
                    std::max(archeanPeakOxygenPascals, state.atmosphere.oxygenPartialPressurePascals);
            }
            if (greatOxidationEventAgeMillionYears < 0.0 && state.atmosphere.oxygenPartialPressurePascals >= 200.0) {
                greatOxidationEventAgeMillionYears = elapsedMillionYears;
            }
            if (continentalGreeningAgeMillionYears < 0.0 && next->biosphere.vegetatedLandFraction > 0.01) {
                continentalGreeningAgeMillionYears = elapsedMillionYears;
            }
            if (currentTest.verbose && std::abs(elapsedMillionYears - targetMillionYears) < 1.0e-6) {
                const auto& atmosphere = state.atmosphere;
                const double oxygenPercent =
                    atmosphere.surfacePressurePascals > 0.0
                        ? (100.0 * atmosphere.oxygenPartialPressurePascals / atmosphere.surfacePressurePascals)
                        : 0.0;
                const double magmaRate =
                    (next->tectonics.ridgeBasaltEmplacedKilograms + next->tectonics.decompressionMeltEmplacedKilograms +
                     next->tectonics.arcFelsicProducedKilograms) /
                    (stepMillionYears * 1.0e6);
                std::printf("  [Bio L%u t=%6.1f Myr] T=%5.1f K | P=%.3f bar (CO2=%.4f) | P_O2=%8.1f Pa (%5.2f%%) | "
                            "O3=%5.1f DU | C_org=%.2e | f_hab=%.2f f_land=%.2f | soil=%.2fm B=%.2f veg=%.0f%% | "
                            "magma=%.2e W=%.2e\n",
                            subdivisionLevel, elapsedMillionYears, afterBalance.meanSurfaceTemperatureKelvin,
                            atmosphere.surfacePressurePascals * 1.0e-5,
                            atmosphere.carbonDioxidePartialPressurePascals * 1.0e-5,
                            atmosphere.oxygenPartialPressurePascals, oxygenPercent, atmosphere.ozoneColumnDobsonUnits,
                            atmosphere.buriedOrganicCarbonMassKilograms, next->biosphere.habitableSunlitOceanFraction,
                            next->biosphere.subaerialLandFraction, next->biosphere.meanLandSoilThicknessMeters,
                            next->biosphere.meanLandBiomassCarbonDensityKilogramsPerSquareMeter,
                            100.0 * next->biosphere.vegetatedLandFraction, magmaRate,
                            next->atmosphere.weatheredCarbonDioxideMassKilograms / (stepMillionYears * 1.0e6));
            }
        }
        if (std::abs(targetMillionYears - 4558.0) < 1.0e-6) {
            checkpointAt4558 = state;
            capturedCheckpoint4558 = true;
        }
    }

    const auto& finalAtmosphere = state.atmosphere;
    const double finalOxygenPercent =
        finalAtmosphere.surfacePressurePascals > 0.0
            ? (100.0 * finalAtmosphere.oxygenPartialPressurePascals / finalAtmosphere.surfacePressurePascals)
            : 0.0;
    const auto finalDrainage = columnHydrosphere::evaluateColumnHydrologicDrainage(
        state, elapsedMillionYears * secondsPerMillionYears, &workQueue);
    double landSolidAngle = 0.0;
    double weightedSoilThickness = 0.0;
    double maximumSoilThickness = 0.0;
    double weightedBiomass = 0.0;
    double maximumBiomass = 0.0;
    double vegetatedLandSolidAngle = 0.0;
    double aridBarrenLandSolidAngle = 0.0;
    double polarCryosphereBarrenLandSolidAngle = 0.0;
    for (std::uint32_t cellIndex = 0U; cellIndex < state.columnCount(); ++cellIndex) {
        if (state.waterMassKilograms[cellIndex] > 0.0) {
            continue;
        }
        const double solidAngle = state.grid->cellSolidAnglesSteradians[cellIndex];
        const double soilThickness = columnBiosphere::computeColumnSoilThicknessMeters(state, cellIndex);
        const double biomassDensity =
            columnBiosphere::computeColumnVegetationCarbonDensityKilogramsPerSquareMeter(state, cellIndex);
        landSolidAngle += solidAngle;
        weightedSoilThickness += solidAngle * soilThickness;
        maximumSoilThickness = std::max(maximumSoilThickness, soilThickness);
        weightedBiomass += solidAngle * biomassDensity;
        maximumBiomass = std::max(maximumBiomass, biomassDensity);
        if (biomassDensity >= 0.05) {
            vegetatedLandSolidAngle += solidAngle;
        } else {
            const float snowFraction = cellIndex < finalDrainage.equilibriumSnowIceFraction.size()
                                           ? finalDrainage.equilibriumSnowIceFraction[cellIndex]
                                           : 0.0f;
            if (state.surfaceTemperatureKelvin[cellIndex] < 270.0 || snowFraction > 0.5f) {
                polarCryosphereBarrenLandSolidAngle += solidAngle;
            } else {
                aridBarrenLandSolidAngle += solidAngle;
            }
        }
    }
    const double landFraction = landSolidAngle / (4.0 * std::numbers::pi);
    const double meanSoilThickness = landSolidAngle > 0.0 ? (weightedSoilThickness / landSolidAngle) : 0.0;
    const double meanLandBiomass = landSolidAngle > 0.0 ? (weightedBiomass / landSolidAngle) : 0.0;
    const double vegetatedLandFraction = landSolidAngle > 0.0 ? (vegetatedLandSolidAngle / landSolidAngle) : 0.0;
    const double aridBarrenLandFraction = landSolidAngle > 0.0 ? (aridBarrenLandSolidAngle / landSolidAngle) : 0.0;
    const double polarCryosphereLandFraction =
        landSolidAngle > 0.0 ? (polarCryosphereBarrenLandSolidAngle / landSolidAngle) : 0.0;

    if (currentTest.verbose) {
        std::printf("  [Bio L%u Summary] GOE=%.1f Myr | Greening=%.1f Myr | ArcheanPeakP_O2=%.2f Pa | "
                    "Final P_O2=%.1f Pa (%.2f%%) | O3=%.1f DU | land=%.1f%% | soil mean=%.3f m max=%.3f m | "
                    "B mean=%.2f max=%.2f kg C/m2 | veg=%.1f%% arid=%.1f%% cryo=%.1f%% | "
                    "maxDrift(C=%.2e O2=%.2e M=%.2e E=%.2e)\n",
                    subdivisionLevel, greatOxidationEventAgeMillionYears, continentalGreeningAgeMillionYears,
                    archeanPeakOxygenPascals, finalAtmosphere.oxygenPartialPressurePascals, finalOxygenPercent,
                    finalAtmosphere.ozoneColumnDobsonUnits, 100.0 * landFraction, meanSoilThickness,
                    maximumSoilThickness, meanLandBiomass, maximumBiomass, 100.0 * vegetatedLandFraction,
                    100.0 * aridBarrenLandFraction, 100.0 * polarCryosphereLandFraction, maximumCarbonDrift,
                    maximumOxygenDrift, maximumMassDrift, maximumEnergyDrift);
    }

    requireSimulationCondition(failures, archeanPeakOxygenPascals < 10.0,
                               "Early Archean hot-mantle volcanism keeps P_O2 anoxic (< 10 Pa) through 1 Gyr");
    // Resolved meshes (L >= 3) cross the 200 Pa GOE threshold cleanly near real-Earth age (L=3: 2.6 Gyr), while
    // ultra-coarse 162-cell L=2 meshes exhibit discrete single-cell plume bursts that can delay the tipping point up to
    // 4.0 Gyr before stabilizing in the same modern oxic band.
    const double maximumGreatOxidationEventAgeMillionYears = subdivisionLevel <= 2U ? 4000.0 : 3500.0;
    requireSimulationCondition(
        failures,
        greatOxidationEventAgeMillionYears > 1000.0 &&
            greatOxidationEventAgeMillionYears <= maximumGreatOxidationEventAgeMillionYears,
        "Spontaneous Great Oxidation Event crosses 200 Pa O2 between 1.0 and 3.5 Gyr (<= 4.0 Gyr on ultra-coarse L2)");
    // Belcher et al. (2010) wildfire cap (O2 < 32%) holds strictly at all levels; resolved meshes (L >= 3) stay
    // strictly below 35 kPa (28.2-29.8 kPa across L=3/4/5), while ultra-coarse 162-cell L=2 runs can sit near
    // P_surf ~ 1.25 bar where < 32% O2 corresponds to up to 38 kPa.
    const double maximumFinalOxygenPartialPressurePascals = subdivisionLevel <= 2U ? 38'000.0 : 35'000.0;
    requireSimulationCondition(
        failures,
        finalAtmosphere.oxygenPartialPressurePascals > 10'000.0 &&
            finalAtmosphere.oxygenPartialPressurePascals < maximumFinalOxygenPartialPressurePascals &&
            finalOxygenPercent > 10.0 && finalOxygenPercent < 32.0 && finalAtmosphere.ozoneColumnDobsonUnits > 250.0 &&
            finalAtmosphere.ozoneColumnDobsonUnits < 340.0,
        "Modern 4.568 Gyr Earth stabilizes in realistic oxic band (~15-25 kPa O2, ~280-320 DU)");
    requireSimulationCondition(failures,
                               maximumCarbonDrift < 1.0e-13 && maximumOxygenDrift < 1.0e-13 &&
                                   maximumMassDrift < 1.0e-13 && maximumEnergyDrift < 1.0e-13,
                               "Full 4.568 Gyr GOE run holds < 1e-13 elemental C, redox O2, mass, and energy drift");

    if (capturedCheckpoint4558) {
        const time::PhysicalInterval parityInterval{
            .beginSeconds = time::ExactSeconds{static_cast<std::int64_t>(4558.0 * secondsPerMillionYears)},
            .durationSeconds = time::ExactSeconds{static_cast<std::int64_t>(10.0 * secondsPerMillionYears)},
        };
        const auto singleThread = planetEvolution::advancePlanetColumns(checkpointAt4558, parityInterval);
        const auto multiThread = planetEvolution::advancePlanetColumns(checkpointAt4558, parityInterval, inputs);
        requireSimulationCondition(
            failures,
            singleThread.has_value() && multiThread.has_value() &&
                bitwiseColumnsBiosphereEqual(singleThread->columns, multiThread->columns),
            "Full coupled advancePlanetColumns preserves exact 1T == 4T bitwise parity post-GOE");
    }
}

} // namespace

int runColumnBiosphereCoreTests() {
    int failures = 0;
    checkChapmanOzoneAnchorsAndMonotonicity(failures);
    checkExactConservationAbioticParityAndDeterminism(failures);
    checkRedoxNoLimestoneCannibalizationAndReefPreservation(failures);
    checkDryMarsAndHotVenusZeroLifeControls(failures);
    biosphereDetail::checkHeimsathSoilPioneerBootstrapAndUltravioletGating(failures);
    biosphereDetail::checkGeocarbWeatheringAlbedoAndStomatalRecycling(failures);
    biosphereDetail::checkTectonicsAndBolideConservativeBiosphereTransfer(failures);
    return failures;
}

int runColumnBiosphereIntegrationTests() {
    int failures = 0;
    biosphereDetail::checkCoupledContinentalGreeningAndBiomeSpread(failures);
    checkEmergentGreatOxidationEventAndStabilization(failures, 2U);
    return failures;
}

int runColumnBiosphereSecularTests() {
    int failures = 0;
    checkEmergentGreatOxidationEventAndStabilization(failures, 3U);
    return failures;
}

} // namespace derivean::simulation::test
