// Cohesive Slice A2 verification suite (2153 lines): validates Collins/Chyba/Hills atmospheric bolide entry & airburst
// filtering (Tunguska, Barringer, Chicxulub, Venusian screening, sub-hypervelocity falls), exact vacuum invariance,
// Shao & Lu (2000) / Kok et al. (2012) aeolian thresholds, Golombek et al. (2014) Mars & Venus regimes, P -> 0+
// continuity, coastal Hermite taper & shallow hypsometric ocean/sea-ice gating, Pratt mixed-crust uphill guard, 500 m
// bedrock floor, CMB energy clamp, high-iron stability & iron immobility, surface-skin enthalpy conservation with
// 1T == NT parity, semigroup-invariant aeolian crater abrasion, and coupled evolution.
#include "SimulationTestSupport.hpp"
#include "chronology/constant/JulianTime.hpp"
#include "column-aeolian/constant/ColumnAeolianConstants.hpp"
#include "column-aeolian/fn/EvaluateAeolianMoistureAndBedformLaws.hpp"
#include "column-aeolian/fn/EvaluateAeolianSubaerialExposure.hpp"
#include "column-aeolian/fn/EvaluateAeolianTransportPhysics.hpp"
#include "column-aeolian/fn/EvaluateColumnAeolianTransport.hpp"
#include "column-aeolian/fn/EvolveColumnAeolian.hpp"
#include "column-atmosphere/fn/AtmosphericRadiativeTransfer.hpp"
#include "column-atmosphere/fn/VolatileSaturationLaws.hpp"
#include "column-hydrosphere/fn/EvaluateColumnHydrologicDrainage.hpp"
#include "column-hydrosphere/fn/EvaluatePlanetarySurfaceWindField.hpp"
#include "column-impacts/fn/ApplyColumnImpactBasin.hpp"
#include "column-impacts/fn/EvolveColumnImpacts.hpp"
#include "column-impacts/fn/SampleColumnImpactProperties.hpp"
#include "column-thermal/fn/ColumnThermalSolver.hpp"
#include "crustal-impacts/constant/ImpactScalingConstants.hpp"
#include "crustal-impacts/fn/BolideImpactPhysics.hpp"
#include "crustal-impacts/fn/EvaluateBolideAtmosphericEntry.hpp"
#include "crustal-impacts/fn/GenerateBolideImpactStream.hpp"
#include "history/schema/HistoryEventRecord.hpp"
#include "history/service/CausalHistoryLedger.hpp"
#include "matter/fn/MaterialTotals.hpp"
#include "planet-chronology/constant/PlanetGenerationTime.hpp"
#include "planet-columns/SeedPlanetColumnStratigraphyTestHelper.hpp"
#include "planet-columns/fn/ColumnCrustProperties.hpp"
#include "planet-columns/fn/ColumnEnthalpy.hpp"
#include "planet-columns/fn/ColumnIsostasy.hpp"
#include "planet-columns/fn/PlanetColumnBalance.hpp"
#include "planet-columns/fn/SyncPlanetColumnStratigraphy.hpp"
#include "planet-evolution/fn/AdvancePlanetColumns.hpp"
#include "planet-evolution/fn/InitializePlanetEvolution.hpp"
#include "thermodynamics/fn/ComponentLaws.hpp"
#include "vector/fn/Vector3DoubleOperations.hpp"
#include "work-queue/service/WorkQueue.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <limits>
#include <numbers>
#include <vector>

namespace derivean::simulation::test {
namespace {

[[nodiscard]] crustalImpacts::PhysicalBolideImpactEvent makeTestBolide(double diameterMeters,
                                                                       double densityKilogramsPerCubicMeter,
                                                                       double impactSpeedMetersPerSecond,
                                                                       double impactAngleRadians,
                                                                       std::uint8_t speciesKey) noexcept {
    const double volume = (std::numbers::pi / 6.0) * diameterMeters * diameterMeters * diameterMeters;
    const double mass = volume * densityKilogramsPerCubicMeter;
    crustalImpacts::PhysicalBolideImpactEvent event{};
    event.impactTimeSeconds = 1000.0;
    event.impactDirectionUnit = {1.0, 0.0, 0.0};
    event.projectileMassKilograms = mass;
    event.projectileDensityKilogramsPerCubicMeter = densityKilogramsPerCubicMeter;
    event.projectileSpeciesKey = speciesKey;
    event.impactSpeedMetersPerSecond = impactSpeedMetersPerSecond;
    event.impactAngleRadians = impactAngleRadians;
    event.impactAzimuthRadians = 0.0;
    event.kineticEnergyJoules = 0.5 * mass * impactSpeedMetersPerSecond * impactSpeedMetersPerSecond;
    return event;
}

void commitSummaryToLedger(planetColumns::PlanetColumns& target,
                           const columnImpacts::ColumnImpactStepSummary& summary) noexcept {
    auto& ledger = target.bolideLedger;
    planetColumns::accumulateCompensatedScalar(ledger.incomingMassKilograms, ledger.incomingMassCompensationKilograms,
                                               summary.incomingMassKilograms);
    planetColumns::accumulateCompensatedScalar(ledger.coreAccretedMassKilograms,
                                               ledger.coreAccretedMassCompensationKilograms,
                                               summary.accretedCoreMassKilograms);
    planetColumns::accumulateCompensatedScalar(ledger.ironAccretedMassKilograms,
                                               ledger.ironAccretedMassCompensationKilograms,
                                               summary.accretedIronMassKilograms);
    planetColumns::accumulateCompensatedScalar(ledger.silicateAccretedMassKilograms,
                                               ledger.silicateAccretedMassCompensationKilograms,
                                               summary.accretedSilicateMassKilograms);
    planetColumns::accumulateCompensatedScalar(ledger.volatileAccretedMassKilograms,
                                               ledger.volatileAccretedMassCompensationKilograms,
                                               summary.accretedVolatileMassKilograms);
    planetColumns::accumulateCompensatedScalar(ledger.escapedMassKilograms, ledger.escapedMassCompensationKilograms,
                                               summary.escapedMassKilograms);
    planetColumns::accumulateCompensatedScalar(ledger.atmosphericEscapeMassKilograms,
                                               ledger.atmosphericEscapeMassCompensationKilograms,
                                               summary.atmosphericEscapeMassKilograms);
    planetColumns::accumulateCompensatedScalar(ledger.incomingEnthalpyJoules, ledger.incomingEnthalpyCompensationJoules,
                                               summary.incomingEnthalpyJoules);
    planetColumns::accumulateCompensatedScalar(ledger.atmosphericHeatingEnergyJoules,
                                               ledger.atmosphericHeatingEnergyCompensationJoules,
                                               summary.atmosphericHeatingEnergyJoules);
    planetColumns::accumulateCompensatedScalar(
        ledger.shockThermalEnergyJoules, ledger.shockThermalEnergyCompensationJoules, summary.shockThermalEnergyJoules);
    planetColumns::accumulateCompensatedScalar(ledger.seismicEnergyJoules, ledger.seismicEnergyCompensationJoules,
                                               summary.seismicRadiatedEnergyJoules);
    planetColumns::accumulateCompensatedScalar(ledger.ejectaWorkEnergyJoules, ledger.ejectaWorkEnergyCompensationJoules,
                                               summary.ejectaAndExcavationEnergyJoules);
    planetColumns::accumulateCompensatedScalar(ledger.escapedEnergyJoules, ledger.escapedEnergyCompensationJoules,
                                               summary.escapedEjectaKineticEnergyJoules);
    planetColumns::accumulateCompensatedScalar(ledger.atmosphericEscapeKineticEnergyJoules,
                                               ledger.atmosphericEscapeKineticEnergyCompensationJoules,
                                               summary.atmosphericEscapeKineticEnergyJoules);
    planetColumns::accumulateCompensatedScalar(ledger.deliveredKineticEnergyJoules,
                                               ledger.deliveredKineticEnergyCompensationJoules,
                                               summary.deliveredKineticEnergyJoules);
    ledger.incomingLinearMomentumKilogramMetersPerSecond = core::addVectors(
        ledger.incomingLinearMomentumKilogramMetersPerSecond, summary.incomingLinearMomentumKilogramMetersPerSecond);
    ledger.deliveredLinearMomentumKilogramMetersPerSecond = core::addVectors(
        ledger.deliveredLinearMomentumKilogramMetersPerSecond, summary.deliveredLinearMomentumKilogramMetersPerSecond);
    ledger.escapedLinearMomentumKilogramMetersPerSecond = core::addVectors(
        ledger.escapedLinearMomentumKilogramMetersPerSecond, summary.escapedLinearMomentumKilogramMetersPerSecond);
    planetColumns::accumulateCompensatedScalar(ledger.escapedLinearMomentumBoundKilogramMetersPerSecond,
                                               ledger.escapedLinearMomentumBoundCompensationKilogramMetersPerSecond,
                                               summary.escapedLinearMomentumBoundKilogramMetersPerSecond);
    ledger.incomingAngularMomentumKilogramMetersSquaredPerSecond =
        core::addVectors(ledger.incomingAngularMomentumKilogramMetersSquaredPerSecond,
                         summary.incomingAngularMomentumKilogramMetersSquaredPerSecond);
    ledger.deliveredAngularMomentumKilogramMetersSquaredPerSecond =
        core::addVectors(ledger.deliveredAngularMomentumKilogramMetersSquaredPerSecond,
                         summary.deliveredAngularMomentumKilogramMetersSquaredPerSecond);
    ledger.escapedAngularMomentumKilogramMetersSquaredPerSecond =
        core::addVectors(ledger.escapedAngularMomentumKilogramMetersSquaredPerSecond,
                         summary.escapedAngularMomentumKilogramMetersSquaredPerSecond);
}

[[nodiscard]] std::expected<planetColumns::PlanetColumns, std::string> buildSolidOneBarPlanet(
    std::uint32_t subdivisionLevel, double targetAtmospherePressurePascals, bool enableAtmosphere) {
    planetColumns::PlanetParameters parameters{};
    parameters.seed = 42U;
    parameters.subdivisionLevel = subdivisionLevel;
    parameters.initialPotentialTemperatureKelvin = 1150.0;
    parameters.enableAtmosphere = enableAtmosphere;
    parameters.enableBolideBombardment = false;
    auto initialized = planetEvolution::initializePlanetColumns(parameters);
    if (!initialized) {
        return initialized;
    }
    auto& columns = *initialized;
    for (std::uint32_t cellIndex = 0U; cellIndex < columns.columnCount(); ++cellIndex) {
        columns.surfaceTemperatureKelvin[cellIndex] = 290.0;
        columns.crustTemperatureKelvin[cellIndex] = 500.0;
        columns.surfaceLiquidFraction[cellIndex] = 0.0;
        columns.lithosphereThicknessMeters[cellIndex] = 60'000.0;
        const auto bulk = planetColumns::computeColumnCrustBulkProperties(columns, cellIndex);
        columns.crustInternalEnergyJoules[cellIndex] =
            bulk.totalMassKilograms * planetColumns::crustSpecificEnthalpyJoulesPerKilogram(
                                          500.0, bulk.felsicMassFraction, bulk.ironMassFraction);
        columns.impactCraters.cellSurfaceGenerationId[cellIndex] = 0U;
    }
    if (enableAtmosphere) {
        const double radius = columns.parameters.referenceRadiusMeters;
        const double surfaceArea = 4.0 * std::numbers::pi * radius * radius;
        const double gravity = columns.parameters.surfaceGravityMetersPerSecondSquared;
        columns.atmosphere.atmosphericCarbonDioxideMassKilograms = 0.0;
        columns.atmosphere.atmosphericWaterVaporMassKilograms = 0.0;
        columns.atmosphere.atmosphericSilicateVaporMassKilograms = 0.0;
        columns.atmosphere.atmosphericNitrogenMassKilograms = (targetAtmospherePressurePascals * surfaceArea) / gravity;
        columns.atmosphere.condensedSurfaceWaterMassKilograms = 0.0;
        columns.atmosphere.crustCarbonateCarbonDioxideMassKilograms = 0.0;
        columns.atmosphere.volatileAndAtmosphereInternalEnergyJoules =
            columnAtmosphere::computeVolatileReservoirTargetEnergyJoules(columns.atmosphere, 290.0, 1150.0);
        columnAtmosphere::refreshDerivedAtmosphereState(columns.atmosphere, gravity, surfaceArea, 290.0);
    }
    planetColumns::computeColumnIsostasy(columns);
    return initialized;
}

void checkBolideAtmosphericEntryLaws(int& failures) {
    const auto speciesCatalog = crustalImpacts::resolveBolideSpeciesCatalog(thermodynamics::defaultComponentLaws());

    // 1. Exact Lambert-W breakup root solver accuracy (< 1e-14 residual).
    for (const double breakupParameter : std::array<double, 6>{0.001, 0.05, 0.25, 0.50, 0.85, 0.99}) {
        const double root = crustalImpacts::solveAscendingLambertBreakupProduct(breakupParameter);
        const double residual = std::abs(root * std::exp(-root) - breakupParameter / std::numbers::e);
        requireSimulationNear(failures, "Lambert-W breakup root satisfies x*exp(-x) == I_f/e", residual, 0.0, 1.0e-14,
                              "");
    }

    // 2. Yield strength Eq. 8 (Collins, Melosh & Marcus 2005).
    const double rockyYield = crustalImpacts::computeBolideYieldStrengthPascals(3300.0);
    const double expectedRockyYield = std::pow(10.0, 2.107 + 0.0624 * std::sqrt(3300.0));
    const double ironYield = crustalImpacts::computeBolideYieldStrengthPascals(7874.0);
    requireSimulationNear(failures, "Chondritic bolide yield strength matches Collins Eq. 8", rockyYield,
                          expectedRockyYield, 1.0e-9 * expectedRockyYield, "Pa");
    requireSimulationCondition(failures, ironYield > 50.0 * rockyYield,
                               "Metallic iron bolide yield strength exceeds stony chondrite by > 50x");

    // 3. Exact vacuum invariance (rho_0 == 0.0).
    const auto tunguskaBolide =
        makeTestBolide(50.0, 3300.0, 15'000.0, 0.25 * std::numbers::pi, speciesCatalog.silicateChondriticSpeciesKey);
    const auto vacuumEntry = crustalImpacts::evaluateBolideAtmosphericEntry(tunguskaBolide, 0.0, 8'400.0);
    requireSimulationCondition(
        failures,
        !vacuumEntry.enteredAtmosphere && !vacuumEntry.fragmented && !vacuumEntry.airburstOccurred &&
            vacuumEntry.surfaceImpactSpeedMetersPerSecond == tunguskaBolide.impactSpeedMetersPerSecond &&
            vacuumEntry.surfaceDeliveredKineticEnergyJoules == tunguskaBolide.kineticEnergyJoules &&
            vacuumEntry.atmosphericHeatingEnergyJoules == 0.0,
        "Bolide atmospheric entry obeys exact vacuum invariance");
    requireSimulationCondition(
        failures, crustalImpacts::computeAtmosphericMesoscaleFluenceTransmission(0.0, 8'400.0, 11'186.0) == 1.0,
        "Mesoscale atmospheric fluence transmission equals exact 1.0 in vacuum");

    // 4. Tunguska 1908 control (50 m stony @ 15 km/s, 45 deg in 1 bar Earth) vs Barringer control (50 m iron).
    constexpr double earthAirDensity = 1.225;
    constexpr double earthScaleHeight = 8'400.0;
    const auto tunguskaEntry =
        crustalImpacts::evaluateBolideAtmosphericEntry(tunguskaBolide, earthAirDensity, earthScaleHeight);
    requireSimulationCondition(
        failures,
        tunguskaEntry.enteredAtmosphere && tunguskaEntry.fragmented && tunguskaEntry.airburstOccurred &&
            tunguskaEntry.airburstAltitudeMeters >= 6'000.0 && tunguskaEntry.airburstAltitudeMeters <= 14'000.0 &&
            tunguskaEntry.surfaceImpactSpeedMetersPerSecond == 0.0 &&
            tunguskaEntry.surfaceDeliveredKineticEnergyJoules == 0.0 &&
            tunguskaEntry.atmosphericHeatingEnergyJoules == tunguskaBolide.kineticEnergyJoules,
        "1908 Tunguska control (50 m stony @ 15 km/s, 45 deg, 1 bar Earth) airbursts at 6..14 km with 100% KE to air");

    const auto barringerBolide =
        makeTestBolide(50.0, 7874.0, 15'000.0, 0.25 * std::numbers::pi, speciesCatalog.metallicIronSpeciesKey);
    crustalImpacts::LocalImpactTargetProperties earthTarget{};
    earthTarget.surfaceAtmosphericDensityKilogramsPerCubicMeter = earthAirDensity;
    earthTarget.atmosphericScaleHeightMeters = earthScaleHeight;
    const auto barringerResponse = crustalImpacts::computeBolideImpactResponse(barringerBolide, earthTarget);
    const double barringerPartitionedEnergy =
        barringerResponse.atmosphericHeatingEnergyJoules + barringerResponse.shockThermalEnergyJoules +
        barringerResponse.seismicRadiatedEnergyJoules + barringerResponse.ejectaAndExcavationEnergyJoules +
        barringerResponse.escapedEjectaKineticEnergyJoules;
    // Melosh & Collins (2005) / Collins, Melosh & Marcus (2005): a 50 m iron meteoroid entering 1 bar Earth at 15 km/s,
    // 45 deg fragments around ~15 km altitude, slows via pancake drag to ~8.9 km/s, and excavates a ~1.0-1.3 km
    // Barringer-scale simple crater.
    requireSimulationCondition(failures,
                               !barringerResponse.airburstOccurred && barringerResponse.hitSolidCrust &&
                                   barringerResponse.surfaceImpactSpeedMetersPerSecond >= 7'000.0 &&
                                   barringerResponse.surfaceImpactSpeedMetersPerSecond <= 11'500.0 &&
                                   barringerResponse.atmosphericHeatingEnergyJoules > 0.0 &&
                                   barringerResponse.finalRimDiameterMeters >= 800.0 &&
                                   barringerResponse.finalRimDiameterMeters <= 1'650.0,
                               "Barringer control (50 m iron @ 15 km/s, 45 deg, 1 bar Earth) slows to ~9 km/s and "
                               "forms ~1.1 km simple crater");
    requireSimulationNear(failures, "Barringer response closes 100% kinetic-energy partition",
                          barringerPartitionedEnergy, barringerResponse.deliveredKineticEnergyJoules,
                          1.0e-12 * barringerResponse.deliveredKineticEnergyJoules, "J");

    // 5. Chicxulub 10 km stony control punches through 1 bar Earth at > 99% incoming speed.
    const auto chicxulubBolide =
        makeTestBolide(10'000.0, 3300.0, 20'000.0, std::numbers::pi / 3.0, speciesCatalog.silicateChondriticSpeciesKey);
    const auto chicxulubResponse = crustalImpacts::computeBolideImpactResponse(chicxulubBolide, earthTarget);
    requireSimulationCondition(
        failures,
        !chicxulubResponse.airburstOccurred && chicxulubResponse.hitSolidCrust &&
            chicxulubResponse.surfaceImpactSpeedMetersPerSecond > 0.99 * chicxulubBolide.impactSpeedMetersPerSecond &&
            chicxulubResponse.finalRimDiameterMeters > 100'000.0,
        "Chicxulub control (10 km stony) penetrates 1 bar Earth at >99% speed and forms >100 km complex basin");

    // 6. Venusian 90 bar screening: 500 m stony airbursts, mesoscale transmission drops monotonically with pressure.
    constexpr double venusAirDensity = 65.0;
    constexpr double venusScaleHeight = 15'900.0;
    const auto venusFiveHundredMeter =
        makeTestBolide(500.0, 3300.0, 20'000.0, 0.25 * std::numbers::pi, speciesCatalog.silicateChondriticSpeciesKey);
    const auto venusEntry =
        crustalImpacts::evaluateBolideAtmosphericEntry(venusFiveHundredMeter, venusAirDensity, venusScaleHeight);
    const double marsTransmission =
        crustalImpacts::computeAtmosphericMesoscaleFluenceTransmission(0.015, 11'100.0, 5'027.0);
    const double earthTransmission =
        crustalImpacts::computeAtmosphericMesoscaleFluenceTransmission(earthAirDensity, earthScaleHeight, 11'186.0);
    const double venusTransmission =
        crustalImpacts::computeAtmosphericMesoscaleFluenceTransmission(venusAirDensity, venusScaleHeight, 10'360.0);
    requireSimulationCondition(
        failures,
        venusEntry.airburstOccurred && marsTransmission <= 1.0 && marsTransmission > earthTransmission &&
            earthTransmission > venusTransmission && venusTransmission > 5.0e-5 && venusTransmission < 5.0e-3,
        "Dense 90 bar Venusian atmosphere airbursts 500 m stony bolides and follows broken power-law transmission");

    // 7. High-scale-height Hadean steam (H = 150 km) & early Hadean Earth (H = 141.1 km, rho_0 = 0.289) three-interval
    //    (intact + ascending-z_b + descending-z_b) transmission verification against an independent 4000-bin discrete
    //    quadrature reference, confirming < 1e-3 accuracy and strict monotonicity across the I_f = 1 / z_b peak cliff.
    const auto computeDiscreteQuadratureTransmission = [](double airDensity, double scaleHeight,
                                                          double escapeVelocity) noexcept -> double {
        constexpr int binCount = 4000;
        constexpr double minimumDiameter = crustalImpacts::nominalOneKilometerCraterProjectileDiameterMeters;
        constexpr double maximumDiameter = crustalImpacts::maximumExplicitBolideDiameterMeters;
        const double totalSpan = crustalImpacts::evaluateModernEarthNormalizedCumulativeRate(minimumDiameter) -
                                 crustalImpacts::evaluateModernEarthNormalizedCumulativeRate(maximumDiameter);
        const double nominalSpeed = std::sqrt(escapeVelocity * escapeVelocity + 12'400.0 * 12'400.0);
        const double minimumLogarithm = std::log(minimumDiameter);
        const double maximumLogarithm = std::log(maximumDiameter);
        const auto integrateSpecies = [&](double density) noexcept -> double {
            double survivingSpan = 0.0;
            for (int bin = 0; bin < binCount; ++bin) {
                const double lowerDiameter = std::exp(minimumLogarithm + (maximumLogarithm - minimumLogarithm) *
                                                                             (static_cast<double>(bin) / binCount));
                const double upperDiameter = std::exp(minimumLogarithm + (maximumLogarithm - minimumLogarithm) *
                                                                             (static_cast<double>(bin + 1) / binCount));
                const double midpointDiameter = std::sqrt(lowerDiameter * upperDiameter);
                const double mass =
                    density * (std::numbers::pi / 6.0) * midpointDiameter * midpointDiameter * midpointDiameter;
                crustalImpacts::PhysicalBolideImpactEvent probe{};
                probe.projectileMassKilograms = mass;
                probe.projectileDensityKilogramsPerCubicMeter = density;
                probe.impactSpeedMetersPerSecond = nominalSpeed;
                probe.impactAngleRadians = 0.25 * std::numbers::pi;
                probe.kineticEnergyJoules = 0.5 * mass * nominalSpeed * nominalSpeed;
                const auto entry = crustalImpacts::evaluateBolideAtmosphericEntry(probe, airDensity, scaleHeight);
                if (!entry.airburstOccurred && entry.surfaceImpactSpeedMetersPerSecond >=
                                                   crustalImpacts::minimumCrateringSurfaceSpeedMetersPerSecond) {
                    survivingSpan += crustalImpacts::evaluateModernEarthNormalizedCumulativeRate(lowerDiameter) -
                                     crustalImpacts::evaluateModernEarthNormalizedCumulativeRate(upperDiameter);
                }
            }
            return survivingSpan / totalSpan;
        };
        return (1.0 - crustalImpacts::metallicBolidePopulationFraction) * integrateSpecies(3300.0) +
               crustalImpacts::metallicBolidePopulationFraction * integrateSpecies(7874.0);
    };

    const double tallSteamAtPointSevenZero =
        crustalImpacts::computeAtmosphericMesoscaleFluenceTransmission(0.70, 150'000.0, 5'000.0);
    const double tallSteamAtPointSevenFive =
        crustalImpacts::computeAtmosphericMesoscaleFluenceTransmission(0.75, 150'000.0, 5'000.0);
    const double tallSteamAtPointEightZero =
        crustalImpacts::computeAtmosphericMesoscaleFluenceTransmission(0.80, 150'000.0, 5'000.0);
    const double tallSteamReferencePointSevenFive = computeDiscreteQuadratureTransmission(0.75, 150'000.0, 5'000.0);
    const double hadeanEarthTransmission =
        crustalImpacts::computeAtmosphericMesoscaleFluenceTransmission(0.289, 141'100.0, 11'186.0);
    const double hadeanEarthReference = computeDiscreteQuadratureTransmission(0.289, 141'100.0, 11'186.0);
    requireSimulationNear(failures, "Three-interval mesoscale transmission matches 4000-bin quadrature at rho=0.75",
                          tallSteamAtPointSevenFive, tallSteamReferencePointSevenFive, 1.0e-3, "");
    requireSimulationNear(failures, "Three-interval mesoscale transmission matches 4000-bin quadrature on Hadean Earth",
                          hadeanEarthTransmission, hadeanEarthReference, 1.0e-3, "");
    requireSimulationCondition(failures,
                               tallSteamAtPointSevenZero >= tallSteamAtPointSevenFive &&
                                   tallSteamAtPointSevenFive >= tallSteamAtPointEightZero &&
                                   tallSteamAtPointEightZero > 0.0 && tallSteamAtPointEightZero < 0.15,
                               "Three-interval mesoscale transmission decreases monotonically across rho=0.70, 0.75, "
                               "0.80 on tall Hadean steam");
}

void checkSingleBolideEntryConservation(int& failures) {
    const auto speciesCatalog = crustalImpacts::resolveBolideSpeciesCatalog(thermodynamics::defaultComponentLaws());
    auto oneBarPlanet = buildSolidOneBarPlanet(2U, 101'325.0, true);
    requireSimulationCondition(failures, oneBarPlanet.has_value(), "Solid 1 bar L2 planet initializes");
    if (!oneBarPlanet) {
        return;
    }
    const double escapeVelocity = std::sqrt(2.0 * oneBarPlanet->parameters.surfaceGravityMetersPerSecondSquared *
                                            oneBarPlanet->parameters.referenceRadiusMeters);
    const double cellSpacing = std::sqrt((4.0 * std::numbers::pi * oneBarPlanet->parameters.referenceRadiusMeters *
                                          oneBarPlanet->parameters.referenceRadiusMeters) /
                                         static_cast<double>(oneBarPlanet->columnCount()));

    // A. Tunguska stony airburst: zero crater, 100% KE into atmosphere, dust settled onto solid crust, exact closure.
    {
        auto airburstState = *oneBarPlanet;
        const auto beforeState = airburstState;
        columnImpacts::ColumnImpactApplicationWorkspace workspace{};
        columnImpacts::ColumnImpactStepSummary summary{};
        const auto bolide = makeTestBolide(50.0, 3300.0, 15'000.0, 0.25 * std::numbers::pi,
                                           speciesCatalog.silicateChondriticSpeciesKey);
        const auto applied = columnImpacts::applyBolideImpactToColumns(airburstState, bolide, speciesCatalog,
                                                                       escapeVelocity, cellSpacing, workspace, summary);
        if (applied) {
            commitSummaryToLedger(airburstState, summary);
        }
        const auto verified = planetColumns::verifyPlanetColumnStep(beforeState, airburstState);
        requireSimulationCondition(
            failures,
            applied.has_value() && verified.has_value() && summary.airburstBolideCount == 1U &&
                summary.solidCrustImpactCount == 0U && summary.moltenTargetImpactCount == 0U &&
                airburstState.impactCraters.macroCraters.size() == 0U &&
                summary.atmosphericHeatingEnergyJoules == bolide.kineticEnergyJoules &&
                summary.shockThermalEnergyJoules == 0.0 && summary.atmosphericEscapeMassKilograms == 0.0 &&
                airburstState.atmosphere.volatileAndAtmosphereInternalEnergyJoules >
                    beforeState.atmosphere.volatileAndAtmosphereInternalEnergyJoules,
            "Airburst bolide transfers 100% KE to atmosphere, leaves zero crater, settles dust, and closes ledgers");

        auto perturbed = airburstState;
        perturbed.bolideLedger.atmosphericHeatingEnergyJoules *= 0.9;
        requireSimulationCondition(failures, !planetColumns::verifyPlanetColumnStep(beforeState, perturbed).has_value(),
                                   "verifyPlanetColumnStep rejects perturbed airburst atmosphericHeatingEnergyJoules");
    }

    // B. Decelerated Barringer iron impact: both atmospheric drag heat and ground crater, exact closure.
    {
        auto ironState = *oneBarPlanet;
        const auto beforeState = ironState;
        columnImpacts::ColumnImpactApplicationWorkspace workspace{};
        columnImpacts::ColumnImpactStepSummary summary{};
        const auto bolide =
            makeTestBolide(50.0, 7874.0, 15'000.0, 0.25 * std::numbers::pi, speciesCatalog.metallicIronSpeciesKey);
        const auto applied = columnImpacts::applyBolideImpactToColumns(ironState, bolide, speciesCatalog,
                                                                       escapeVelocity, cellSpacing, workspace, summary);
        if (applied) {
            commitSummaryToLedger(ironState, summary);
        }
        const auto verified = planetColumns::verifyPlanetColumnStep(beforeState, ironState);
        requireSimulationCondition(
            failures,
            applied.has_value() && verified.has_value() && summary.airburstBolideCount == 0U &&
                summary.solidCrustImpactCount == 1U && summary.atmosphericHeatingEnergyJoules > 0.0 &&
                summary.shockThermalEnergyJoules > 0.0 && ironState.impactCraters.macroCraters.size() == 1U,
            "Decelerated iron ground impact partitions drag heat + shock crater with exact conservation");
    }

    // C. Sub-hypervelocity braked meteorite (1 m iron in 90 bar atmosphere): falls gently onto solid crust (no core
    // sinking, no crater, exact closure).
    auto venusPlanet = buildSolidOneBarPlanet(2U, 9.0e6, true);
    if (venusPlanet) {
        auto brakedState = *venusPlanet;
        const auto beforeState = brakedState;
        columnImpacts::ColumnImpactApplicationWorkspace workspace{};
        columnImpacts::ColumnImpactStepSummary summary{};
        const auto bolide =
            makeTestBolide(1.0, 7874.0, 12'000.0, 0.25 * std::numbers::pi, speciesCatalog.metallicIronSpeciesKey);
        const auto applied = columnImpacts::applyBolideImpactToColumns(brakedState, bolide, speciesCatalog,
                                                                       escapeVelocity, cellSpacing, workspace, summary);
        if (applied) {
            commitSummaryToLedger(brakedState, summary);
        }
        const auto verified = planetColumns::verifyPlanetColumnStep(beforeState, brakedState);
        requireSimulationCondition(
            failures,
            applied.has_value() && verified.has_value() && summary.airburstBolideCount == 0U &&
                summary.moltenTargetImpactCount == 0U && summary.solidCrustImpactCount == 1U &&
                summary.accretedCoreMassKilograms == 0.0 && brakedState.impactCraters.macroCraters.size() == 0U &&
                summary.atmosphericHeatingEnergyJoules > 0.99 * bolide.kineticEnergyJoules,
            "Sub-hypervelocity braked meteorite settles onto solid crust without cratering or core sinking");
    }
}

void checkAeolianTransportLawsAndConservation(int& failures) {
    // 1. Shao & Lu (2000) fluid threshold, Kok et al. (2012) impact threshold (0.80 * u_*ft) & saltation flux,
    //    Golombek et al. (2014) Mars calibration (~1e-6 m^2/yr), cold-Mars monotonicity, and P -> 0+ continuity.
    const double earthAirDensity =
        columnAeolian::computeAtmosphericSurfaceDensityKilogramsPerCubicMeter(101'325.0, 0.02897, 288.0);
    const double earthOptimalGrainDiameter =
        columnAeolian::computeShaoLuOptimalGrainDiameterMeters(2750.0, earthAirDensity, 9.81);
    const double earthFluidThreshold = columnAeolian::computeShaoLuThresholdFrictionVelocityMetersPerSecond(
        earthOptimalGrainDiameter, 2750.0, earthAirDensity, 9.81);
    const double earthImpactThreshold =
        columnAeolian::computeKokImpactThresholdFrictionVelocityMetersPerSecond(earthFluidThreshold);
    const double earthWindFrictionVelocity =
        columnAeolian::computePlanetaryWindFrictionVelocityMetersPerSecond(101'325.0, earthAirDensity, 238.0, 1.0);
    const double earthSaltation = columnAeolian::computeKokRayleighSaltationMassFluxKilogramsPerMeterSecond(
        earthAirDensity, 9.81, earthWindFrictionVelocity, earthImpactThreshold);

    const double marsAirDensity =
        columnAeolian::computeAtmosphericSurfaceDensityKilogramsPerCubicMeter(600.0, 0.04401, 215.0);
    const double marsOptimalGrainDiameter =
        columnAeolian::computeShaoLuOptimalGrainDiameterMeters(2750.0, marsAirDensity, 3.72);
    const double marsFluidThreshold = columnAeolian::computeShaoLuThresholdFrictionVelocityMetersPerSecond(
        marsOptimalGrainDiameter, 2750.0, marsAirDensity, 3.72);
    const double marsImpactThreshold =
        columnAeolian::computeKokImpactThresholdFrictionVelocityMetersPerSecond(marsFluidThreshold);
    const double marsWindFrictionVelocity =
        columnAeolian::computePlanetaryWindFrictionVelocityMetersPerSecond(600.0, marsAirDensity, 110.0, 0.15);
    const double marsSaltation = columnAeolian::computeKokRayleighSaltationMassFluxKilogramsPerMeterSecond(
        marsAirDensity, 3.72, marsWindFrictionVelocity, marsImpactThreshold);
    const double marsCraterDiffusivityPerYear =
        (marsSaltation / columnAeolian::referenceSilicateGrainDensityKilogramsPerCubicMeter) *
        columnAeolian::aeolianCraterAbrasionEfficiency * chronology::secondsPerJulianYear;
    const double marsMacroDiffusivityPerYear =
        (marsSaltation / columnAeolian::referenceSilicateGrainDensityKilogramsPerCubicMeter) *
        columnAeolian::aeolianMacroReliefTransportEfficiency * chronology::secondsPerJulianYear;

    const double coldMarsAirDensity =
        columnAeolian::computeAtmosphericSurfaceDensityKilogramsPerCubicMeter(600.0, 0.04401, 190.0);
    const double coldMarsOptimalGrainDiameter =
        columnAeolian::computeShaoLuOptimalGrainDiameterMeters(2750.0, coldMarsAirDensity, 3.72);
    const double coldMarsFluidThreshold = columnAeolian::computeShaoLuThresholdFrictionVelocityMetersPerSecond(
        coldMarsOptimalGrainDiameter, 2750.0, coldMarsAirDensity, 3.72);
    const double coldMarsImpactThreshold =
        columnAeolian::computeKokImpactThresholdFrictionVelocityMetersPerSecond(coldMarsFluidThreshold);
    const double coldMarsWindFrictionVelocity =
        columnAeolian::computePlanetaryWindFrictionVelocityMetersPerSecond(600.0, coldMarsAirDensity, 110.0, 0.15);
    const double coldMarsSaltation = columnAeolian::computeKokRayleighSaltationMassFluxKilogramsPerMeterSecond(
        coldMarsAirDensity, 3.72, coldMarsWindFrictionVelocity, coldMarsImpactThreshold);

    const double vacuumFluidThreshold =
        columnAeolian::computeShaoLuThresholdFrictionVelocityMetersPerSecond(1.0e-4, 2750.0, 0.0, 9.81);
    const double vacuumImpactThreshold =
        columnAeolian::computeKokImpactThresholdFrictionVelocityMetersPerSecond(vacuumFluidThreshold);
    const double vacuumSaltation =
        columnAeolian::computeKokRayleighSaltationMassFluxKilogramsPerMeterSecond(0.0, 9.81, 0.5, earthImpactThreshold);

    requireSimulationCondition(
        failures,
        earthOptimalGrainDiameter >= 90.0e-6 && earthOptimalGrainDiameter <= 120.0e-6 && earthFluidThreshold >= 0.20 &&
            earthFluidThreshold <= 0.28 &&
            std::abs(earthImpactThreshold - columnAeolian::kokImpactToFluidThresholdRatio * earthFluidThreshold) <=
                1.0e-12 &&
            earthWindFrictionVelocity >= 0.30 && earthWindFrictionVelocity <= 0.55 && earthSaltation > 1.0e-3 &&
            marsOptimalGrainDiameter >= 150.0e-6 && marsOptimalGrainDiameter <= 200.0e-6 &&
            marsFluidThreshold > 4.5 * earthFluidThreshold && marsWindFrictionVelocity >= 0.35 &&
            marsWindFrictionVelocity <= 0.65 && marsSaltation > 0.0 && marsSaltation < earthSaltation &&
            marsCraterDiffusivityPerYear >= 3.0e-7 && marsCraterDiffusivityPerYear <= 3.0e-6 &&
            marsCraterDiffusivityPerYear >= marsMacroDiffusivityPerYear &&
            coldMarsWindFrictionVelocity < marsWindFrictionVelocity && coldMarsSaltation > 0.0 &&
            coldMarsSaltation < marsSaltation && std::isinf(vacuumFluidThreshold) &&
            std::isinf(vacuumImpactThreshold) && vacuumSaltation == 0.0,
        "Shao & Lu (2000) / Kok et al. (2012) thresholds & saltation match Earth, Golombek Mars (~1e-6 m^2/yr), "
        "cold-Mars monotonicity, and exact vacuum limits");

    // 1a. P -> 0+ continuity: friction velocity vanishes continuously with zero step cliff and saltation vanishes.
    const auto evaluateThinMarsFrictionVelocity = [](double pressurePascals) noexcept {
        const double density =
            columnAeolian::computeAtmosphericSurfaceDensityKilogramsPerCubicMeter(pressurePascals, 0.04401, 215.0);
        return columnAeolian::computePlanetaryWindFrictionVelocityMetersPerSecond(pressurePascals, density, 110.0, 0.0);
    };
    const double windAtHundredPascals = evaluateThinMarsFrictionVelocity(100.0);
    const double windAtOnePascal = evaluateThinMarsFrictionVelocity(1.0);
    const double windAtMillipascal = evaluateThinMarsFrictionVelocity(1.0e-3);
    const double windAtMicropascal = evaluateThinMarsFrictionVelocity(1.0e-6);
    const double windAtZeroPressure = evaluateThinMarsFrictionVelocity(0.0);
    const double microPascalDensity =
        columnAeolian::computeAtmosphericSurfaceDensityKilogramsPerCubicMeter(1.0e-6, 0.04401, 215.0);
    const double microPascalImpactThreshold = columnAeolian::computeKokImpactThresholdFrictionVelocityMetersPerSecond(
        columnAeolian::computeShaoLuThresholdFrictionVelocityMetersPerSecond(
            columnAeolian::computeShaoLuOptimalGrainDiameterMeters(2750.0, microPascalDensity, 3.72), 2750.0,
            microPascalDensity, 3.72));
    const double microPascalSaltation = columnAeolian::computeKokRayleighSaltationMassFluxKilogramsPerMeterSecond(
        microPascalDensity, 3.72, windAtMicropascal, microPascalImpactThreshold);
    requireSimulationCondition(
        failures,
        windAtHundredPascals > windAtOnePascal && windAtOnePascal > windAtMillipascal &&
            windAtMillipascal > windAtMicropascal && windAtMicropascal > 0.0 && windAtMicropascal < 1.0e-3 &&
            windAtZeroPressure == 0.0 && microPascalSaltation == 0.0,
        "Planetary wind friction velocity vanishes continuously as P -> 0+ with zero vacuum cliff and zero saltation");

    // 1b. Unified crater-abrasion >= macro-relief diffusivity hierarchy, [0.5x..2.0x] sensitivity, and shared 0.0008
    //     impact-gardened regolith saturation fluence.
    const double looseVolumetricDiffusivity =
        earthSaltation / columnAeolian::referenceSilicateGrainDensityKilogramsPerCubicMeter;
    const double lowMacroDiffusivity =
        looseVolumetricDiffusivity * (0.5 * columnAeolian::aeolianMacroReliefTransportEfficiency);
    const double highMacroDiffusivity =
        looseVolumetricDiffusivity * (2.0 * columnAeolian::aeolianMacroReliefTransportEfficiency);
    const double lowCraterDiffusivity =
        looseVolumetricDiffusivity * (0.5 * columnAeolian::aeolianCraterAbrasionEfficiency);
    const double highCraterDiffusivity =
        looseVolumetricDiffusivity * (2.0 * columnAeolian::aeolianCraterAbrasionEfficiency);
    requireSimulationCondition(
        failures,
        columnAeolian::aeolianCraterAbrasionEfficiency >= columnAeolian::aeolianMacroReliefTransportEfficiency &&
            columnAeolian::maximumAeolianCraterDiffusivitySquareMetersPerSecond >=
                columnAeolian::maximumAeolianMacroDiffusivitySquareMetersPerSecond &&
            columnAeolian::aeolianRegolithSaturationFluencePerSquareKilometer ==
                crustalImpacts::gardenedRegolithSaturationFluencePerSquareKilometer &&
            lowMacroDiffusivity > 0.0 && highMacroDiffusivity == 4.0 * lowMacroDiffusivity &&
            highMacroDiffusivity < columnAeolian::maximumAeolianMacroDiffusivitySquareMetersPerSecond &&
            lowCraterDiffusivity >= lowMacroDiffusivity && highCraterDiffusivity == 4.0 * lowCraterDiffusivity &&
            highCraterDiffusivity < columnAeolian::maximumAeolianCraterDiffusivitySquareMetersPerSecond,
        "Aeolian crater-abrasion >= macro-relief diffusivity hierarchy, [0.5x..2.0x] sensitivity, and 0.0008 "
        "regolith saturation fluence hold consistently");

    // 1c. Dense optically-thick Venusian regime (92 bar, 735 K, tau_IR = 100): positive wind & saltation flux and
    //     craterAbrasion >= macro > 0 through evaluatePlanetaryAeolianRegime.
    auto venusRegimePlanet = buildSolidOneBarPlanet(2U, 9.2e6, true);
    if (venusRegimePlanet) {
        venusRegimePlanet->parameters.surfaceGravityMetersPerSecondSquared = 8.87;
        venusRegimePlanet->parameters.presentSolarConstantWattsPerSquareMeter = 2601.3;
        venusRegimePlanet->atmosphere.surfacePressurePascals = 9.2e6;
        venusRegimePlanet->atmosphere.meanMolarMassKilogramsPerMole = 0.04345;
        venusRegimePlanet->atmosphere.infraredOpticalDepth = 100.0;
        venusRegimePlanet->atmosphere.effectiveBondAlbedo = 0.76;
        const auto venusRegime = columnAeolian::evaluatePlanetaryAeolianRegime(
            *venusRegimePlanet, static_cast<double>(chronology::planetGenerationEnd.epochSeconds), 735.0);
        requireSimulationCondition(
            failures,
            venusRegime.surfaceAirDensityKilogramsPerCubicMeter >= 60.0 &&
                venusRegime.surfaceAirDensityKilogramsPerCubicMeter <= 70.0 &&
                venusRegime.optimalGrainDiameterMeters >= 100.0e-6 &&
                venusRegime.optimalGrainDiameterMeters <= 125.0e-6 &&
                venusRegime.characteristicWindFrictionVelocityMetersPerSecond > 0.0 &&
                venusRegime.characteristicWindFrictionVelocityMetersPerSecond < earthWindFrictionVelocity &&
                venusRegime.saltationMassFluxKilogramsPerMeterSecond > 0.0 &&
                venusRegime.macroTopographicDiffusivitySquareMetersPerSecond > 0.0 &&
                venusRegime.craterAbrasionDiffusivitySquareMetersPerSecond >=
                    venusRegime.macroTopographicDiffusivitySquareMetersPerSecond,
            "Venus 92 bar, 735 K, tau_IR = 100 evaluatePlanetaryAeolianRegime yields positive wind/saltation and "
            "craterAbrasion >= macro > 0");
    }

    // 1d. Coastal 50 m C^1 Hermite shoreline exposure taper and non-finite sentinel semantics (-inf -> 1.0,
    //     +inf / NaN -> 0.0).
    {
        constexpr double shorelineSeaLevelMeters = 100.0;
        const double negativeInfinity = -std::numeric_limits<double>::infinity();
        const double positiveInfinity = std::numeric_limits<double>::infinity();
        const double quietNotANumber = std::numeric_limits<double>::quiet_NaN();
        const double exposureBelowShore = columnAeolian::computeSubaerialShorelineExposureFactor(
            shorelineSeaLevelMeters - 1.0, shorelineSeaLevelMeters);
        const double exposureAtShore =
            columnAeolian::computeSubaerialShorelineExposureFactor(shorelineSeaLevelMeters, shorelineSeaLevelMeters);
        const double exposureQuarterTaper = columnAeolian::computeSubaerialShorelineExposureFactor(
            shorelineSeaLevelMeters + 12.5, shorelineSeaLevelMeters);
        const double exposureHalfTaper = columnAeolian::computeSubaerialShorelineExposureFactor(
            shorelineSeaLevelMeters + 25.0, shorelineSeaLevelMeters);
        const double exposureAtTaperTop = columnAeolian::computeSubaerialShorelineExposureFactor(
            shorelineSeaLevelMeters + 50.0, shorelineSeaLevelMeters);
        const double exposureAboveTaper = columnAeolian::computeSubaerialShorelineExposureFactor(
            shorelineSeaLevelMeters + 100.0, shorelineSeaLevelMeters);
        const double exposureDrySentinel =
            columnAeolian::computeSubaerialShorelineExposureFactor(0.0, negativeInfinity);
        const double exposurePositiveInfinity =
            columnAeolian::computeSubaerialShorelineExposureFactor(0.0, positiveInfinity);
        const double exposureNotANumber = columnAeolian::computeSubaerialShorelineExposureFactor(0.0, quietNotANumber);
        requireSimulationCondition(failures,
                                   exposureBelowShore == 0.0 && exposureAtShore == 0.0 && exposureAtTaperTop == 1.0 &&
                                       exposureAboveTaper == 1.0 && exposureDrySentinel == 1.0 &&
                                       exposurePositiveInfinity == 0.0 && exposureNotANumber == 0.0,
                                   "Coastal shoreline exposure taper obeys exact endpoints and non-finite sentinels");
        requireSimulationNear(failures, "Coastal 50 m C^1 Hermite taper equals 0.15625 at 12.5 m freeboard",
                              exposureQuarterTaper, 0.15625, 1.0e-15, "");
        requireSimulationNear(failures, "Coastal 50 m C^1 Hermite taper equals 0.5 at 25 m freeboard",
                              exposureHalfTaper, 0.5, 1.0e-15, "");
    }

    // 2. Conservative zero-scatter Voronoi wind transport, downslope relief beveling, 1T == 4T bitwise parity,
    //    exact vacuum invariance, and zero molten-ocean transport.
    auto solidEarth = buildSolidOneBarPlanet(2U, 101'325.0, true);
    auto vacuumEarth = buildSolidOneBarPlanet(2U, 0.0, false);
    if (!solidEarth || !vacuumEarth) {
        requireSimulationCondition(failures, false, "Solid Earth & vacuum L2 planets initialize for aeolian checks");
        return;
    }

    // Build a synthetic felsic highland plateau on cell 0 to create strong dry crustal Airy relief while keeping
    // (crustInternalEnergyJoules <-> crustTemperatureKelvin, surfaceLiquidFraction) strictly enthalpy-consistent.
    const auto addFelsicHighland = [](planetColumns::PlanetColumns& columns) {
        const double cellArea = columns.grid->cellAreasSquareMeters[0U];
        const double addedMass = 12'000.0 * planetColumns::referenceFelsicDensityKilogramsPerCubicMeter * cellArea;
        const double addedEnergy = addedMass * planetColumns::crustSpecificEnthalpyJoulesPerKilogram(290.0, 1.0, 0.0);
        columns.felsicMassKilograms[0U] += addedMass;
        columns.crustInternalEnergyJoules[0U] += addedEnergy;
        planetColumns::seedColumnStratigraphyFromBulkScalars(columns, 0U);
        const auto bulk = planetColumns::computeColumnCrustBulkProperties(columns, 0U);
        const double specificEnthalpy =
            bulk.totalMassKilograms > 0.0 ? (columns.crustInternalEnergyJoules[0U] / bulk.totalMassKilograms) : 0.0;
        const auto invertedThermalState = planetColumns::invertCrustSpecificEnthalpy(
            specificEnthalpy, bulk.felsicMassFraction, bulk.ironMassFraction);
        columns.crustTemperatureKelvin[0U] = invertedThermalState.temperatureKelvin;
        columns.surfaceLiquidFraction[0U] = invertedThermalState.liquidFraction;
        columns.brittleDamage[0U] = 0.8;
        planetColumns::computeColumnIsostasy(columns);
    };
    addFelsicHighland(*solidEarth);
    addFelsicHighland(*vacuumEarth);

    const time::PhysicalInterval tenMillionYearInterval{
        .beginSeconds = time::ExactSeconds{0},
        .durationSeconds =
            time::ExactSeconds{static_cast<std::int64_t>(10'000'000.0 * chronology::secondsPerJulianYear)},
    };

    // Vacuum control must do zero work and leave arrays bitwise identical.
    auto vacuumBefore = *vacuumEarth;
    const auto vacuumAeolian = columnAeolian::evolveColumnAeolian(*vacuumEarth, tenMillionYearInterval);
    requireSimulationCondition(failures,
                               vacuumAeolian.has_value() && vacuumAeolian->transportedCrustMassKilograms == 0.0 &&
                                   vacuumAeolian->transportSubsteps == 0U &&
                                   vacuumEarth->felsicMassKilograms == vacuumBefore.felsicMassKilograms &&
                                   vacuumEarth->basaltMassKilograms == vacuumBefore.basaltMassKilograms,
                               "evolveColumnAeolian obeys exact zero-cost vacuum invariance");

    // Single-threaded vs 4-threaded exact bitwise parity + verifyPlanetColumnStep exact conservation.
    auto singleThreadState = *solidEarth;
    auto multiThreadState = *solidEarth;
    const auto beforeAeolian = *solidEarth;
    const double peakElevationBefore = singleThreadState.elevationMeters[0U];
    const auto singleResult = columnAeolian::evolveColumnAeolian(singleThreadState, tenMillionYearInterval);
    core::WorkQueue workQueue(4U);
    const auto multiResult =
        columnAeolian::evolveColumnAeolian(multiThreadState, tenMillionYearInterval, {}, &workQueue);
    const auto verified = planetColumns::verifyPlanetColumnStep(beforeAeolian, singleThreadState);

    requireSimulationCondition(
        failures,
        singleResult.has_value() && multiResult.has_value() && verified.has_value() &&
            singleResult->transportedCrustMassKilograms > 0.0 &&
            singleResult->craterAbrasionDiffusivitySquareMetersPerSecond >=
                singleResult->macroTopographicDiffusivitySquareMetersPerSecond &&
            singleThreadState.elevationMeters[0U] < peakElevationBefore &&
            singleThreadState.felsicMassKilograms[0U] < beforeAeolian.felsicMassKilograms[0U] &&
            singleThreadState.felsicMassKilograms == multiThreadState.felsicMassKilograms &&
            singleThreadState.basaltMassKilograms == multiThreadState.basaltMassKilograms &&
            singleThreadState.surfaceIronMassKilograms == multiThreadState.surfaceIronMassKilograms &&
            singleThreadState.crustInternalEnergyJoules == multiThreadState.crustInternalEnergyJoules &&
            singleThreadState.crustTemperatureKelvin == multiThreadState.crustTemperatureKelvin &&
            singleThreadState.elevationMeters == multiThreadState.elevationMeters,
        "evolveColumnAeolian bevels highland relief downslope with exact mass/energy conservation and 1T == 4T parity");

    // Controlled fixture helper: levels mantle temperature and primordial 7 km basalt thickness cleanly across all
    // columns so isolated ocean, Pratt-plume, high-iron, enthalpy, and regolith tests have exact analytical baselines.
    const auto normalizeUniformCrustAndMantle = [](planetColumns::PlanetColumns& columns, double crustTemperatureKelvin,
                                                   double surfaceTemperatureKelvin) {
        const auto& grid = *columns.grid;
        for (std::uint32_t cellIndex = 0U; cellIndex < columns.columnCount(); ++cellIndex) {
            const double cellArea = grid.cellAreasSquareMeters[cellIndex];
            columns.basaltMassKilograms[cellIndex] = planetColumns::initialPrimordialBasaltThicknessMeters *
                                                     planetColumns::referenceBasaltDensityKilogramsPerCubicMeter *
                                                     cellArea;
            columns.felsicMassKilograms[cellIndex] = 0.0;
            columns.surfaceIronMassKilograms[cellIndex] = 0.0;
            columns.mantleTemperatureKelvin[cellIndex] = 1150.0;
            columns.mantleInternalEnergyJoules[cellIndex] =
                columns.mantleMassKilograms[cellIndex] * planetColumns::mantleSpecificEnthalpyJoulesPerKilogram(1150.0);
            columns.surfaceTemperatureKelvin[cellIndex] = surfaceTemperatureKelvin;
            columns.crustTemperatureKelvin[cellIndex] = crustTemperatureKelvin;
            columns.surfaceLiquidFraction[cellIndex] = 0.0;
            columns.brittleDamage[cellIndex] = 0.0;
            columns.crustInternalEnergyJoules[cellIndex] =
                columns.basaltMassKilograms[cellIndex] *
                planetColumns::crustSpecificEnthalpyJoulesPerKilogram(crustTemperatureKelvin, 0.0, 0.0);
        }
        planetColumns::seedPlanetStratigraphyFromBulkScalars(columns);
    };

    // 2a. Surface-skin enthalpy transfer (not deep 900 K interior crust) and < 1e-13 constituent mass & energy closure.
    auto deepWarmCrustPlanet = buildSolidOneBarPlanet(2U, 101'325.0, true);
    if (deepWarmCrustPlanet) {
        normalizeUniformCrustAndMantle(*deepWarmCrustPlanet, 900.0, 290.0);
        const double cellZeroArea = deepWarmCrustPlanet->grid->cellAreasSquareMeters[0U];
        deepWarmCrustPlanet->felsicMassKilograms[0U] +=
            12'000.0 * planetColumns::referenceFelsicDensityKilogramsPerCubicMeter * cellZeroArea;
        deepWarmCrustPlanet->brittleDamage[0U] = 0.8;
        planetColumns::seedColumnStratigraphyFromBulkScalars(*deepWarmCrustPlanet, 0U);
        const auto initializedBulkZero = planetColumns::computeColumnCrustBulkProperties(*deepWarmCrustPlanet, 0U);
        deepWarmCrustPlanet->crustInternalEnergyJoules[0U] =
            initializedBulkZero.totalMassKilograms *
            planetColumns::crustSpecificEnthalpyJoulesPerKilogram(900.0, initializedBulkZero.felsicMassFraction,
                                                                  initializedBulkZero.ironMassFraction);
        planetColumns::computeColumnIsostasy(*deepWarmCrustPlanet);

        const time::PhysicalInterval fiveHundredMillionYearInterval{
            .beginSeconds = time::ExactSeconds{0},
            .durationSeconds =
                time::ExactSeconds{static_cast<std::int64_t>(500'000'000.0 * chronology::secondsPerJulianYear)},
        };
        const auto beforeWarmState = *deepWarmCrustPlanet;
        const auto beforeWarmBalance = planetColumns::computePlanetColumnBalance(beforeWarmState);
        const auto beforeBulkZero = planetColumns::computeColumnCrustBulkProperties(beforeWarmState, 0U);
        const double expectedSurfaceSpecificEnthalpy =
            planetColumns::crustSpecificEnthalpyJoulesPerKilogram(290.0, beforeBulkZero.felsicSilicateFraction, 0.0);
        const double deepInteriorSpecificEnthalpy =
            planetColumns::crustSpecificEnthalpyJoulesPerKilogram(900.0, beforeBulkZero.felsicSilicateFraction, 0.0);

        auto warmSingle = beforeWarmState;
        auto warmMulti = beforeWarmState;
        const auto warmSingleResult = columnAeolian::evolveColumnAeolian(warmSingle, fiveHundredMillionYearInterval);
        const auto warmMultiResult =
            columnAeolian::evolveColumnAeolian(warmMulti, fiveHundredMillionYearInterval, {}, &workQueue);
        const auto warmVerified = planetColumns::verifyPlanetColumnStep(beforeWarmState, warmSingle);
        const auto afterWarmBalance = planetColumns::computePlanetColumnBalance(warmSingle);

        const double movedMassZero =
            (beforeWarmState.basaltMassKilograms[0U] + beforeWarmState.felsicMassKilograms[0U]) -
            (warmSingle.basaltMassKilograms[0U] + warmSingle.felsicMassKilograms[0U]);
        const double movedEnergyZero =
            beforeWarmState.crustInternalEnergyJoules[0U] - warmSingle.crustInternalEnergyJoules[0U];
        const double transferredSpecificEnthalpy = movedMassZero > 0.0 ? (movedEnergyZero / movedMassZero) : 0.0;

        const auto afterBulkZero = planetColumns::computeColumnCrustBulkProperties(warmSingle, 0U);
        const auto expectedThermalZero = planetColumns::invertCrustSpecificEnthalpy(
            warmSingle.crustInternalEnergyJoules[0U] / std::max(afterBulkZero.totalMassKilograms, 1.0),
            afterBulkZero.felsicMassFraction, afterBulkZero.ironMassFraction);

        const double basaltRelativeError =
            std::abs(afterWarmBalance.basaltMassKilograms - beforeWarmBalance.basaltMassKilograms) /
            std::max(beforeWarmBalance.basaltMassKilograms, 1.0);
        const double felsicRelativeError =
            std::abs(afterWarmBalance.felsicMassKilograms - beforeWarmBalance.felsicMassKilograms) /
            std::max(beforeWarmBalance.felsicMassKilograms, 1.0);
        const double energyRelativeError =
            std::abs(afterWarmBalance.crustInternalEnergyJoules - beforeWarmBalance.crustInternalEnergyJoules) /
            std::max(beforeWarmBalance.crustInternalEnergyJoules, 1.0);

        requireSimulationNear(failures, "Aeolian wind transfers surface-skin enthalpy rather than deep 900 K crust",
                              transferredSpecificEnthalpy, expectedSurfaceSpecificEnthalpy,
                              1.0e-4 * expectedSurfaceSpecificEnthalpy, "J/kg");
        requireSimulationCondition(
            failures,
            warmSingleResult.has_value() && warmMultiResult.has_value() && warmVerified.has_value() &&
                movedMassZero > 0.0 && transferredSpecificEnthalpy < 0.5 * deepInteriorSpecificEnthalpy &&
                warmSingle.surfaceTemperatureKelvin[0U] == 290.0 &&
                std::abs(warmSingle.crustTemperatureKelvin[0U] - expectedThermalZero.temperatureKelvin) <= 1.0e-9 &&
                basaltRelativeError < 1.0e-13 && felsicRelativeError < 1.0e-13 &&
                warmSingle.surfaceIronMassKilograms == beforeWarmState.surfaceIronMassKilograms &&
                energyRelativeError < 1.0e-13 &&
                warmSingle.crustInternalEnergyJoules == warmMulti.crustInternalEnergyJoules &&
                warmSingle.crustTemperatureKelvin == warmMulti.crustTemperatureKelvin,
            "Aeolian surface-skin enthalpy transfer preserves < 1e-13 constituent/energy conservation and 1T == 4T");
    }

    // 2b. Ocean-submerged columns experience strictly zero dry aeolian erosion while subaerial continents erode
    // cleanly.
    auto oceanPlanet = buildSolidOneBarPlanet(2U, 101'325.0, true);
    if (oceanPlanet) {
        normalizeUniformCrustAndMantle(*oceanPlanet, 500.0, 290.0);
        const auto& grid = *oceanPlanet->grid;
        const std::uint32_t firstEdgeIndex = grid.cellIncidentEdgeIndices[0U][0U];
        const auto& firstEdge = grid.edges[firstEdgeIndex];
        const std::uint32_t subaerialNeighborCell =
            firstEdge.firstCellIndex == 0U ? firstEdge.secondCellIndex : firstEdge.firstCellIndex;

        std::uint32_t submarineSeamountCell = 0U;
        for (std::uint32_t candidate = 1U; candidate < oceanPlanet->columnCount(); ++candidate) {
            if (candidate == subaerialNeighborCell) {
                continue;
            }
            bool touchesContinent = false;
            const std::uint8_t neighborCount = grid.cellPolygonVertexCounts[candidate];
            for (std::uint8_t slot = 0U; slot < neighborCount; ++slot) {
                const auto& incidentEdge = grid.edges[grid.cellIncidentEdgeIndices[candidate][slot]];
                const std::uint32_t neighbor = incidentEdge.firstCellIndex == candidate ? incidentEdge.secondCellIndex
                                                                                        : incidentEdge.firstCellIndex;
                if (neighbor == 0U || neighbor == subaerialNeighborCell) {
                    touchesContinent = true;
                    break;
                }
            }
            if (!touchesContinent) {
                submarineSeamountCell = candidate;
                break;
            }
        }

        const auto addColumnFelsic = [&](std::uint32_t cellIndex, double thicknessMeters) {
            const double mass = thicknessMeters * planetColumns::referenceFelsicDensityKilogramsPerCubicMeter *
                                grid.cellAreasSquareMeters[cellIndex];
            oceanPlanet->felsicMassKilograms[cellIndex] += mass;
            oceanPlanet->crustInternalEnergyJoules[cellIndex] +=
                mass * planetColumns::crustSpecificEnthalpyJoulesPerKilogram(500.0, 1.0, 0.0);
        };
        const auto addColumnBasalt = [&](std::uint32_t cellIndex, double thicknessMeters) {
            const double mass = thicknessMeters * planetColumns::referenceBasaltDensityKilogramsPerCubicMeter *
                                grid.cellAreasSquareMeters[cellIndex];
            oceanPlanet->basaltMassKilograms[cellIndex] += mass;
            oceanPlanet->crustInternalEnergyJoules[cellIndex] +=
                mass * planetColumns::crustSpecificEnthalpyJoulesPerKilogram(500.0, 0.0, 0.0);
        };
        addColumnFelsic(0U, 16'000.0);
        addColumnFelsic(subaerialNeighborCell, 10'000.0);
        addColumnBasalt(submarineSeamountCell, 3'000.0);
        planetColumns::seedColumnStratigraphyFromBulkScalars(*oceanPlanet, 0U);
        planetColumns::seedColumnStratigraphyFromBulkScalars(*oceanPlanet, subaerialNeighborCell);
        planetColumns::seedColumnStratigraphyFromBulkScalars(*oceanPlanet, submarineSeamountCell);
        planetColumns::computeColumnIsostasy(*oceanPlanet);

        double totalSurfaceArea = 0.0;
        for (const double area : grid.cellAreasSquareMeters) {
            totalSurfaceArea += area;
        }
        const double oceanWaterMassKilograms =
            900.0 * totalSurfaceArea * planetColumns::referenceWaterDensityKilogramsPerCubicMeter;
        oceanPlanet->atmosphere.condensedSurfaceWaterMassKilograms = oceanWaterMassKilograms;
        oceanPlanet->atmosphere.volatileAndAtmosphereInternalEnergyJoules =
            columnAtmosphere::computeVolatileReservoirTargetEnergyJoules(oceanPlanet->atmosphere, 290.0, 1150.0);

        const double seaLevelSingle = columnAeolian::computeHydrostaticSeaLevelElevationMeters(*oceanPlanet);
        const double seaLevelMulti = columnAeolian::computeHydrostaticSeaLevelElevationMeters(*oceanPlanet, &workQueue);
        double pooledWaterVolume = 0.0;
        for (std::uint32_t cellIndex = 0U; cellIndex < oceanPlanet->columnCount(); ++cellIndex) {
            if (oceanPlanet->elevationMeters[cellIndex] < seaLevelSingle) {
                pooledWaterVolume +=
                    grid.cellAreasSquareMeters[cellIndex] * (seaLevelSingle - oceanPlanet->elevationMeters[cellIndex]);
            }
        }
        const double targetWaterVolume =
            oceanWaterMassKilograms / planetColumns::referenceWaterDensityKilogramsPerCubicMeter;
        requireSimulationNear(failures, "Hypsometric sea-level solver pools exact target ocean volume",
                              pooledWaterVolume, targetWaterVolume, 1.0e-6 * targetWaterVolume, "m^3");

        auto oceanSingleState = *oceanPlanet;
        auto oceanMultiState = *oceanPlanet;
        const auto oceanBefore = *oceanPlanet;
        const auto oceanSingleResult = columnAeolian::evolveColumnAeolian(oceanSingleState, tenMillionYearInterval);
        const auto oceanMultiResult =
            columnAeolian::evolveColumnAeolian(oceanMultiState, tenMillionYearInterval, {}, &workQueue);
        const auto oceanVerified = planetColumns::verifyPlanetColumnStep(oceanBefore, oceanSingleState);

        bool allSubmergedUnchanged = true;
        std::uint32_t submergedColumnCount = 0U;
        for (std::uint32_t cellIndex = 0U; cellIndex < oceanBefore.columnCount(); ++cellIndex) {
            if (oceanBefore.elevationMeters[cellIndex] <= seaLevelSingle) {
                ++submergedColumnCount;
                if (oceanSingleState.basaltMassKilograms[cellIndex] != oceanBefore.basaltMassKilograms[cellIndex] ||
                    oceanSingleState.felsicMassKilograms[cellIndex] != oceanBefore.felsicMassKilograms[cellIndex] ||
                    oceanSingleState.crustInternalEnergyJoules[cellIndex] !=
                        oceanBefore.crustInternalEnergyJoules[cellIndex]) {
                    allSubmergedUnchanged = false;
                }
            }
        }
        requireSimulationCondition(
            failures,
            seaLevelSingle == seaLevelMulti && oceanSingleResult.has_value() && oceanMultiResult.has_value() &&
                oceanVerified.has_value() && oceanBefore.elevationMeters[0U] > seaLevelSingle + 50.0 &&
                oceanBefore.elevationMeters[subaerialNeighborCell] > seaLevelSingle + 50.0 &&
                oceanBefore.elevationMeters[submarineSeamountCell] < seaLevelSingle && submergedColumnCount > 100U &&
                allSubmergedUnchanged && oceanSingleResult->transportedCrustMassKilograms > 0.0 &&
                oceanSingleState.felsicMassKilograms[0U] < oceanBefore.felsicMassKilograms[0U] &&
                oceanSingleState.felsicMassKilograms[subaerialNeighborCell] >
                    oceanBefore.felsicMassKilograms[subaerialNeighborCell] &&
                oceanSingleState.felsicMassKilograms == oceanMultiState.felsicMassKilograms &&
                oceanSingleState.basaltMassKilograms == oceanMultiState.basaltMassKilograms &&
                oceanSingleState.crustInternalEnergyJoules == oceanMultiState.crustInternalEnergyJoules,
            "Ocean-submerged columns (including submarine seamounts) experience zero dry aeolian erosion while "
            "subaerial continents erode cleanly with 1T == 4T parity");

        // Fully submerged global ocean world: zero dry transport and zero exported dry crater abrasion diffusivity.
        auto waterworld = *oceanPlanet;
        waterworld.atmosphere.condensedSurfaceWaterMassKilograms =
            6'000.0 * totalSurfaceArea * planetColumns::referenceWaterDensityKilogramsPerCubicMeter;
        waterworld.atmosphere.volatileAndAtmosphereInternalEnergyJoules =
            columnAtmosphere::computeVolatileReservoirTargetEnergyJoules(waterworld.atmosphere, 290.0, 1150.0);
        const auto waterworldBefore = waterworld;
        const auto waterworldResult = columnAeolian::evolveColumnAeolian(waterworld, tenMillionYearInterval);
        requireSimulationCondition(
            failures,
            waterworldResult.has_value() && waterworldResult->transportedCrustMassKilograms == 0.0 &&
                waterworldResult->transportSubsteps == 0U &&
                waterworldResult->craterAbrasionDiffusivitySquareMetersPerSecond == 0.0 &&
                waterworldResult->macroTopographicDiffusivitySquareMetersPerSecond == 0.0 &&
                waterworld.felsicMassKilograms == waterworldBefore.felsicMassKilograms &&
                waterworld.basaltMassKilograms == waterworldBefore.basaltMassKilograms,
            "Fully submerged global ocean world suppresses dry aeolian transport and crater abrasion to exact zero");

        // Partial subaerial solid-angle scaling of exported crater abrasion & macro diffusivities on oceanPlanet.
        world::CompensatedSum expectedSubaerialSolidAngleSum{};
        world::CompensatedSum expectedTotalSolidAngleSum{};
        for (std::uint32_t cellIndex = 0U; cellIndex < oceanBefore.columnCount(); ++cellIndex) {
            const double solidAngle = grid.cellSolidAnglesSteradians[cellIndex];
            const double exposure = columnAeolian::computeSubaerialShorelineExposureFactor(
                oceanBefore.elevationMeters[cellIndex], seaLevelSingle);
            world::accumulate(expectedSubaerialSolidAngleSum, solidAngle * exposure);
            world::accumulate(expectedTotalSolidAngleSum, solidAngle);
        }
        const double expectedSubaerialSolidAngleFraction =
            world::combined(expectedSubaerialSolidAngleSum) / world::combined(expectedTotalSolidAngleSum);
        const double oceanMidpointSeconds = 0.5 * tenMillionYearInterval.durationSeconds.toDouble();
        const auto dryOceanRegime =
            columnAeolian::evaluatePlanetaryAeolianRegime(oceanBefore, oceanMidpointSeconds, 290.0);
        const double dryCraterDiffusivity = dryOceanRegime.craterAbrasionDiffusivitySquareMetersPerSecond;
        const double dryMacroDiffusivity = dryOceanRegime.macroTopographicDiffusivitySquareMetersPerSecond;
        requireSimulationCondition(
            failures,
            oceanSingleResult.has_value() && expectedSubaerialSolidAngleFraction > 0.0 &&
                expectedSubaerialSolidAngleFraction < 0.05 && dryCraterDiffusivity > 0.0 &&
                oceanSingleResult->craterAbrasionDiffusivitySquareMetersPerSecond == dryCraterDiffusivity &&
                oceanSingleResult->macroTopographicDiffusivitySquareMetersPerSecond > 0.0 &&
                oceanSingleResult->macroTopographicDiffusivitySquareMetersPerSecond < dryMacroDiffusivity,
            "Partial ocean planet exports local subaerial crater abrasion diffusivity while scaling macro diffusivity");
        if (oceanSingleResult.has_value()) {
            requireSimulationNear(failures,
                                  "Ocean crater abrasion diffusivity preserves un-diluted local subaerial rate",
                                  oceanSingleResult->craterAbrasionDiffusivitySquareMetersPerSecond,
                                  dryCraterDiffusivity, 1.0e-12 * dryCraterDiffusivity, "m^2/s");
            requireSimulationNear(failures, "Ocean macro diffusivity scales by subaerial solid-angle fraction",
                                  oceanSingleResult->macroTopographicDiffusivitySquareMetersPerSecond,
                                  dryMacroDiffusivity * expectedSubaerialSolidAngleFraction,
                                  1.0e-12 * dryMacroDiffusivity, "m^2/s");
        }

        // Shallow 1 mm and 1 um incipient global oceans converge accurately (< 1e-6 relative volume error, 1T == 4T).
        auto shallowOneMillimeterOcean = *oceanPlanet;
        const double shallowOneMillimeterWaterMassKilograms =
            1.0e-3 * totalSurfaceArea * planetColumns::referenceWaterDensityKilogramsPerCubicMeter;
        shallowOneMillimeterOcean.atmosphere.condensedSurfaceWaterMassKilograms =
            shallowOneMillimeterWaterMassKilograms;
        const double seaLevelOneMillimeterSingle =
            columnAeolian::computeHydrostaticSeaLevelElevationMeters(shallowOneMillimeterOcean);
        const double seaLevelOneMillimeterMulti =
            columnAeolian::computeHydrostaticSeaLevelElevationMeters(shallowOneMillimeterOcean, &workQueue);
        world::CompensatedSum pooledOneMillimeterVolumeSum{};
        for (std::uint32_t cellIndex = 0U; cellIndex < shallowOneMillimeterOcean.columnCount(); ++cellIndex) {
            if (shallowOneMillimeterOcean.elevationMeters[cellIndex] < seaLevelOneMillimeterSingle) {
                world::accumulate(
                    pooledOneMillimeterVolumeSum,
                    grid.cellAreasSquareMeters[cellIndex] *
                        (seaLevelOneMillimeterSingle - shallowOneMillimeterOcean.elevationMeters[cellIndex]));
            }
        }
        const double targetOneMillimeterVolumeCubicMeters =
            shallowOneMillimeterWaterMassKilograms / planetColumns::referenceWaterDensityKilogramsPerCubicMeter;
        requireSimulationCondition(failures, seaLevelOneMillimeterSingle == seaLevelOneMillimeterMulti,
                                   "Shallow 1 mm hydrostatic sea level preserves exact 1T == 4T parity");
        requireSimulationNear(failures, "Shallow 1 mm global ocean closes target volume to < 1e-6",
                              world::combined(pooledOneMillimeterVolumeSum), targetOneMillimeterVolumeCubicMeters,
                              1.0e-6 * targetOneMillimeterVolumeCubicMeters, "m^3");

        auto shallowOneMicrometerOcean = *oceanPlanet;
        const double shallowOneMicrometerWaterMassKilograms =
            1.0e-6 * totalSurfaceArea * planetColumns::referenceWaterDensityKilogramsPerCubicMeter;
        shallowOneMicrometerOcean.atmosphere.condensedSurfaceWaterMassKilograms =
            shallowOneMicrometerWaterMassKilograms;
        const double seaLevelOneMicrometerSingle =
            columnAeolian::computeHydrostaticSeaLevelElevationMeters(shallowOneMicrometerOcean);
        const double seaLevelOneMicrometerMulti =
            columnAeolian::computeHydrostaticSeaLevelElevationMeters(shallowOneMicrometerOcean, &workQueue);
        world::CompensatedSum pooledOneMicrometerVolumeSum{};
        for (std::uint32_t cellIndex = 0U; cellIndex < shallowOneMicrometerOcean.columnCount(); ++cellIndex) {
            if (shallowOneMicrometerOcean.elevationMeters[cellIndex] < seaLevelOneMicrometerSingle) {
                world::accumulate(
                    pooledOneMicrometerVolumeSum,
                    grid.cellAreasSquareMeters[cellIndex] *
                        (seaLevelOneMicrometerSingle - shallowOneMicrometerOcean.elevationMeters[cellIndex]));
            }
        }
        const double targetOneMicrometerVolumeCubicMeters =
            shallowOneMicrometerWaterMassKilograms / planetColumns::referenceWaterDensityKilogramsPerCubicMeter;
        requireSimulationCondition(failures, seaLevelOneMicrometerSingle == seaLevelOneMicrometerMulti,
                                   "Shallow 1 um hydrostatic sea level preserves exact 1T == 4T parity");
        requireSimulationNear(failures, "Shallow 1 um incipient ocean closes target volume to < 1e-6",
                              world::combined(pooledOneMicrometerVolumeSum), targetOneMicrometerVolumeCubicMeters,
                              1.0e-6 * targetOneMicrometerVolumeCubicMeters, "m^3");

        // Frozen 230 K sea-ice ocean planet suppresses submarine erosion to exact 0.0 while dry continents still erode.
        auto frozenSeaIcePlanet = *oceanPlanet;
        for (std::uint32_t cellIndex = 0U; cellIndex < frozenSeaIcePlanet.columnCount(); ++cellIndex) {
            frozenSeaIcePlanet.surfaceTemperatureKelvin[cellIndex] = 230.0;
        }
        const double frozenGravity = frozenSeaIcePlanet.parameters.surfaceGravityMetersPerSecondSquared;
        frozenSeaIcePlanet.atmosphere.volatileAndAtmosphereInternalEnergyJoules =
            columnAtmosphere::computeVolatileReservoirTargetEnergyJoules(frozenSeaIcePlanet.atmosphere, 230.0, 1150.0);
        columnAtmosphere::refreshDerivedAtmosphereState(frozenSeaIcePlanet.atmosphere, frozenGravity, totalSurfaceArea,
                                                        230.0);
        planetColumns::computeColumnIsostasy(frozenSeaIcePlanet);
        const auto frozenBefore = frozenSeaIcePlanet;
        const double frozenSeaLevel = columnAeolian::computeHydrostaticSeaLevelElevationMeters(frozenBefore);
        const auto frozenResult = columnAeolian::evolveColumnAeolian(frozenSeaIcePlanet, tenMillionYearInterval);
        const auto frozenVerified = planetColumns::verifyPlanetColumnStep(frozenBefore, frozenSeaIcePlanet);
        bool allFrozenSubmergedUnchanged = true;
        for (std::uint32_t cellIndex = 0U; cellIndex < frozenBefore.columnCount(); ++cellIndex) {
            if (frozenBefore.elevationMeters[cellIndex] <= frozenSeaLevel) {
                if (frozenSeaIcePlanet.basaltMassKilograms[cellIndex] != frozenBefore.basaltMassKilograms[cellIndex] ||
                    frozenSeaIcePlanet.felsicMassKilograms[cellIndex] != frozenBefore.felsicMassKilograms[cellIndex] ||
                    frozenSeaIcePlanet.crustInternalEnergyJoules[cellIndex] !=
                        frozenBefore.crustInternalEnergyJoules[cellIndex]) {
                    allFrozenSubmergedUnchanged = false;
                }
            }
        }
        requireSimulationCondition(
            failures,
            frozenResult.has_value() && frozenVerified.has_value() && allFrozenSubmergedUnchanged &&
                frozenBefore.elevationMeters[submarineSeamountCell] < frozenSeaLevel &&
                frozenResult->transportedCrustMassKilograms > 0.0 &&
                frozenSeaIcePlanet.felsicMassKilograms[0U] < frozenBefore.felsicMassKilograms[0U],
            "Frozen 230 K sea-ice planet suppresses submarine erosion to exact zero while subaerial continents erode");
    }

    // 2c. Deep-mantle Pratt thermal swell over uniform thin basalt crust must NOT strip basalt down to bare mantle.
    auto plumeSwellPlanet = buildSolidOneBarPlanet(2U, 101'325.0, true);
    if (plumeSwellPlanet) {
        normalizeUniformCrustAndMantle(*plumeSwellPlanet, 500.0, 290.0);
        plumeSwellPlanet->mantleTemperatureKelvin[0U] += 350.0;
        plumeSwellPlanet->mantleInternalEnergyJoules[0U] =
            plumeSwellPlanet->mantleMassKilograms[0U] *
            planetColumns::mantleSpecificEnthalpyJoulesPerKilogram(plumeSwellPlanet->mantleTemperatureKelvin[0U]);
        planetColumns::computeColumnIsostasy(*plumeSwellPlanet);
        const auto plumeBefore = *plumeSwellPlanet;
        const double plumeReliefMeters = plumeBefore.elevationMeters[0U] - plumeBefore.elevationMeters[1U];
        const auto plumeResult = columnAeolian::evolveColumnAeolian(*plumeSwellPlanet, tenMillionYearInterval);
        requireSimulationCondition(
            failures,
            plumeResult.has_value() && plumeReliefMeters > 1'000.0 &&
                plumeResult->transportedCrustMassKilograms == 0.0 && plumeResult->transportSubsteps == 0U &&
                plumeSwellPlanet->basaltMassKilograms == plumeBefore.basaltMassKilograms,
            "Pratt mantle-plume swell on uniform thin basalt crust triggers zero aeolian crust stripping");
    }

    // 2c-ii. Pratt mixed-crust uphill guard: hot-plume thin-basalt column standing higher in total elevation than
    //        adjacent colder thicker felsic columns (h_total_hot > h_total_felsic, h_Airy_hot < h_Airy_felsic)
    //        produces exact 0.0 uphill transport and zero thin-basalt stripping.
    auto mixedPrattPlanet = buildSolidOneBarPlanet(2U, 101'325.0, true);
    if (mixedPrattPlanet) {
        normalizeUniformCrustAndMantle(*mixedPrattPlanet, 500.0, 290.0);
        const auto& grid = *mixedPrattPlanet->grid;
        for (std::uint32_t cellIndex = 1U; cellIndex < mixedPrattPlanet->columnCount(); ++cellIndex) {
            const double addedFelsicMass = 4'000.0 * planetColumns::referenceFelsicDensityKilogramsPerCubicMeter *
                                           grid.cellAreasSquareMeters[cellIndex];
            mixedPrattPlanet->felsicMassKilograms[cellIndex] += addedFelsicMass;
            mixedPrattPlanet->crustInternalEnergyJoules[cellIndex] +=
                addedFelsicMass * planetColumns::crustSpecificEnthalpyJoulesPerKilogram(500.0, 1.0, 0.0);
        }
        mixedPrattPlanet->mantleTemperatureKelvin[0U] += 500.0;
        mixedPrattPlanet->mantleInternalEnergyJoules[0U] =
            mixedPrattPlanet->mantleMassKilograms[0U] *
            planetColumns::mantleSpecificEnthalpyJoulesPerKilogram(mixedPrattPlanet->mantleTemperatureKelvin[0U]);
        planetColumns::seedPlanetStratigraphyFromBulkScalars(*mixedPrattPlanet);
        planetColumns::computeColumnIsostasy(*mixedPrattPlanet);

        const auto& incidentEdge = grid.edges[grid.cellIncidentEdgeIndices[0U][0U]];
        const std::uint32_t felsicNeighborCell =
            incidentEdge.firstCellIndex == 0U ? incidentEdge.secondCellIndex : incidentEdge.firstCellIndex;
        constexpr double mantleDensity = planetColumns::referenceMantleDensityKilogramsPerCubicMeter;
        constexpr double basaltBuoyancy =
            (mantleDensity - planetColumns::referenceBasaltDensityKilogramsPerCubicMeter) / mantleDensity;
        constexpr double felsicBuoyancy =
            (mantleDensity - planetColumns::referenceFelsicDensityKilogramsPerCubicMeter) / mantleDensity;
        const double hotPlumeAiryElevationMeters = basaltBuoyancy * mixedPrattPlanet->basaltThicknessMeters[0U] +
                                                   felsicBuoyancy * mixedPrattPlanet->felsicThicknessMeters[0U];
        const double felsicNeighborAiryElevationMeters =
            basaltBuoyancy * mixedPrattPlanet->basaltThicknessMeters[felsicNeighborCell] +
            felsicBuoyancy * mixedPrattPlanet->felsicThicknessMeters[felsicNeighborCell];

        const auto mixedPrattBefore = *mixedPrattPlanet;
        const double hotPlumeTotalElevationMeters = mixedPrattBefore.elevationMeters[0U];
        const double felsicNeighborTotalElevationMeters = mixedPrattBefore.elevationMeters[felsicNeighborCell];
        const auto mixedPrattResult = columnAeolian::evolveColumnAeolian(*mixedPrattPlanet, tenMillionYearInterval);
        const auto mixedPrattVerified = planetColumns::verifyPlanetColumnStep(mixedPrattBefore, *mixedPrattPlanet);
        requireSimulationCondition(
            failures,
            mixedPrattResult.has_value() && mixedPrattVerified.has_value() &&
                hotPlumeTotalElevationMeters > felsicNeighborTotalElevationMeters + 1'000.0 &&
                hotPlumeAiryElevationMeters < felsicNeighborAiryElevationMeters - 500.0 &&
                mixedPrattResult->transportedCrustMassKilograms == 0.0 && mixedPrattResult->transportSubsteps == 0U &&
                mixedPrattPlanet->basaltMassKilograms == mixedPrattBefore.basaltMassKilograms &&
                mixedPrattPlanet->felsicMassKilograms == mixedPrattBefore.felsicMassKilograms,
            "Pratt mixed-crust uphill guard blocks both uphill felsic transport and hot-plume thin-basalt stripping");
    }

    // 2c-iii. Consolidated 500 m silicate bedrock floor: <= 500 m donor next to bare mantle yields exact 0.0
    //         transport, 600 m donor erodes smoothly while staying >= 500 m, and a donor just above 500 m saturates
    //         the floor limiter without ever eroding below minimumErodibleSilicateCrustThicknessMeters.
    auto bedrockFloorPlanet = buildSolidOneBarPlanet(2U, 101'325.0, true);
    if (bedrockFloorPlanet) {
        normalizeUniformCrustAndMantle(*bedrockFloorPlanet, 500.0, 290.0);
        const auto& grid = *bedrockFloorPlanet->grid;
        for (std::uint32_t cellIndex = 0U; cellIndex < bedrockFloorPlanet->columnCount(); ++cellIndex) {
            bedrockFloorPlanet->basaltMassKilograms[cellIndex] = 0.0;
            bedrockFloorPlanet->felsicMassKilograms[cellIndex] = 0.0;
            bedrockFloorPlanet->surfaceIronMassKilograms[cellIndex] = 0.0;
            bedrockFloorPlanet->crustInternalEnergyJoules[cellIndex] = 0.0;
            bedrockFloorPlanet->crustTemperatureKelvin[cellIndex] = 500.0;
            bedrockFloorPlanet->surfaceLiquidFraction[cellIndex] = 0.0;
        }
        planetColumns::seedPlanetStratigraphyFromBulkScalars(*bedrockFloorPlanet);
        const double cellZeroArea = grid.cellAreasSquareMeters[0U];
        const auto setCellZeroFelsicThickness = [&](planetColumns::PlanetColumns& planet, double thicknessMeters) {
            const double mass =
                thicknessMeters * planetColumns::referenceFelsicDensityKilogramsPerCubicMeter * cellZeroArea;
            planet.felsicMassKilograms[0U] = mass;
            planet.crustInternalEnergyJoules[0U] =
                mass * planetColumns::crustSpecificEnthalpyJoulesPerKilogram(500.0, 1.0, 0.0);
            planet.crustTemperatureKelvin[0U] = 500.0;
            planet.surfaceLiquidFraction[0U] = 0.0;
            planet.brittleDamage[0U] = 0.8;
            planetColumns::seedColumnStratigraphyFromBulkScalars(planet, 0U);
            planetColumns::computeColumnIsostasy(planet);
        };

        auto atFloorPlanet = *bedrockFloorPlanet;
        setCellZeroFelsicThickness(atFloorPlanet, columnAeolian::minimumErodibleSilicateCrustThicknessMeters - 1.0e-3);
        const auto atFloorBefore = atFloorPlanet;
        const auto atFloorResult = columnAeolian::evolveColumnAeolian(atFloorPlanet, tenMillionYearInterval);

        const time::PhysicalInterval fiveHundredMillionYearInterval{
            .beginSeconds = time::ExactSeconds{0},
            .durationSeconds =
                time::ExactSeconds{static_cast<std::int64_t>(500'000'000.0 * chronology::secondsPerJulianYear)},
        };
        auto aboveFloorPlanet = *bedrockFloorPlanet;
        setCellZeroFelsicThickness(aboveFloorPlanet, 600.0);
        const auto aboveFloorBefore = aboveFloorPlanet;
        const auto aboveFloorResult =
            columnAeolian::evolveColumnAeolian(aboveFloorPlanet, fiveHundredMillionYearInterval);
        const auto aboveFloorVerified = planetColumns::verifyPlanetColumnStep(aboveFloorBefore, aboveFloorPlanet);
        const double aboveFloorThicknessAfterMeters =
            aboveFloorPlanet.felsicMassKilograms[0U] /
            (planetColumns::referenceFelsicDensityKilogramsPerCubicMeter * cellZeroArea);

        auto clampedFloorPlanet = *bedrockFloorPlanet;
        setCellZeroFelsicThickness(clampedFloorPlanet,
                                   columnAeolian::minimumErodibleSilicateCrustThicknessMeters + 1.0e-5);
        const auto clampedFloorBefore = clampedFloorPlanet;
        const auto clampedFloorResult =
            columnAeolian::evolveColumnAeolian(clampedFloorPlanet, fiveHundredMillionYearInterval);
        const auto clampedFloorVerified = planetColumns::verifyPlanetColumnStep(clampedFloorBefore, clampedFloorPlanet);
        const double clampedFloorThicknessAfterMeters =
            clampedFloorPlanet.felsicMassKilograms[0U] /
            (planetColumns::referenceFelsicDensityKilogramsPerCubicMeter * cellZeroArea);

        requireSimulationCondition(
            failures,
            atFloorResult.has_value() && atFloorResult->transportedCrustMassKilograms == 0.0 &&
                atFloorResult->transportSubsteps == 0U &&
                atFloorPlanet.felsicMassKilograms == atFloorBefore.felsicMassKilograms &&
                aboveFloorResult.has_value() && aboveFloorVerified.has_value() &&
                aboveFloorResult->transportedCrustMassKilograms > 0.0 && aboveFloorThicknessAfterMeters < 600.0 &&
                aboveFloorThicknessAfterMeters >= columnAeolian::minimumErodibleSilicateCrustThicknessMeters &&
                clampedFloorResult.has_value() && clampedFloorVerified.has_value() &&
                clampedFloorResult->transportedCrustMassKilograms > 0.0 &&
                clampedFloorThicknessAfterMeters <
                    (columnAeolian::minimumErodibleSilicateCrustThicknessMeters + 1.0e-5) &&
                clampedFloorThicknessAfterMeters >= columnAeolian::minimumErodibleSilicateCrustThicknessMeters &&
                clampedFloorResult->transportedCrustMassKilograms <
                    0.5 * aboveFloorResult->transportedCrustMassKilograms,
            "500 m consolidated bedrock floor blocks <= 500 m transport, erodes 600 m smoothly, and clamps >= 500 m");
    }

    // 2c-iv. CMB internal energy floor clamp: cold 20 K crust with warm 600 K surface skin triggers the CMB energy
    //        withdrawal clamp across multi-substep erosion while conserving energy to < 1e-13 and keeping every
    //        column strictly >= cosmicMicrowaveBackgroundTemperatureKelvin with exact 1T == 4T parity.
    {
        planetColumns::PlanetParameters coldCrustParameters{};
        coldCrustParameters.seed = 42U;
        coldCrustParameters.subdivisionLevel = 3U;
        coldCrustParameters.totalMassKilograms = planetColumns::minimumPlanetMassKilograms;
        coldCrustParameters.initialPotentialTemperatureKelvin = 1150.0;
        coldCrustParameters.presentSolarConstantWattsPerSquareMeter = 4000.0;
        coldCrustParameters.enableAtmosphere = true;
        coldCrustParameters.enableBolideBombardment = false;
        auto coldCrustPlanet = planetEvolution::initializePlanetColumns(coldCrustParameters);
        requireSimulationCondition(failures, coldCrustPlanet.has_value(),
                                   "Cold-crust CMB clamp test planet initializes");
        if (coldCrustPlanet) {
            const auto& grid = *coldCrustPlanet->grid;
            for (std::uint32_t cellIndex = 0U; cellIndex < coldCrustPlanet->columnCount(); ++cellIndex) {
                const double cellArea = grid.cellAreasSquareMeters[cellIndex];
                const double floorBasaltMass = columnAeolian::minimumErodibleSilicateCrustThicknessMeters *
                                               planetColumns::referenceBasaltDensityKilogramsPerCubicMeter * cellArea;
                coldCrustPlanet->basaltMassKilograms[cellIndex] = floorBasaltMass;
                coldCrustPlanet->felsicMassKilograms[cellIndex] = 0.0;
                coldCrustPlanet->surfaceIronMassKilograms[cellIndex] = 0.0;
                coldCrustPlanet->mantleTemperatureKelvin[cellIndex] = 1150.0;
                coldCrustPlanet->mantleInternalEnergyJoules[cellIndex] =
                    coldCrustPlanet->mantleMassKilograms[cellIndex] *
                    planetColumns::mantleSpecificEnthalpyJoulesPerKilogram(1150.0);
                coldCrustPlanet->surfaceTemperatureKelvin[cellIndex] = 600.0;
                coldCrustPlanet->crustTemperatureKelvin[cellIndex] = 20.0;
                coldCrustPlanet->surfaceLiquidFraction[cellIndex] = 0.0;
                coldCrustPlanet->lithosphereThicknessMeters[cellIndex] = 60'000.0;
                coldCrustPlanet->brittleDamage[cellIndex] = 0.0;
                coldCrustPlanet->crustInternalEnergyJoules[cellIndex] =
                    floorBasaltMass * planetColumns::crustSpecificEnthalpyJoulesPerKilogram(20.0, 0.0, 0.0);
                coldCrustPlanet->impactCraters.cellSurfaceGenerationId[cellIndex] = 0U;
            }
            const double cellZeroArea = grid.cellAreasSquareMeters[0U];
            const double coldHighlandMass =
                12'000.0 * planetColumns::referenceFelsicDensityKilogramsPerCubicMeter * cellZeroArea;
            coldCrustPlanet->felsicMassKilograms[0U] = coldHighlandMass;
            planetColumns::seedPlanetStratigraphyFromBulkScalars(*coldCrustPlanet);
            const auto coldBulkZero = planetColumns::computeColumnCrustBulkProperties(*coldCrustPlanet, 0U);
            coldCrustPlanet->crustInternalEnergyJoules[0U] =
                coldBulkZero.totalMassKilograms *
                planetColumns::crustSpecificEnthalpyJoulesPerKilogram(20.0, coldBulkZero.felsicMassFraction,
                                                                      coldBulkZero.ironMassFraction);
            coldCrustPlanet->brittleDamage[0U] = 0.95;
            coldCrustPlanet->impactCraters.cellImpactFluencePerSquareKilometer[0U] = 0.01F;
            coldCrustPlanet->impactCraters.cellImpactBurialDepthMeters[0U] = 0.0F;

            const double radius = coldCrustPlanet->parameters.referenceRadiusMeters;
            const double surfaceArea = 4.0 * std::numbers::pi * radius * radius;
            const double gravity = coldCrustPlanet->parameters.surfaceGravityMetersPerSecondSquared;
            coldCrustPlanet->atmosphere.atmosphericCarbonDioxideMassKilograms = 0.0;
            coldCrustPlanet->atmosphere.atmosphericWaterVaporMassKilograms = 0.0;
            coldCrustPlanet->atmosphere.atmosphericSilicateVaporMassKilograms = 0.0;
            coldCrustPlanet->atmosphere.atmosphericNitrogenMassKilograms = (101'325.0 * surfaceArea) / gravity;
            coldCrustPlanet->atmosphere.condensedSurfaceWaterMassKilograms = 0.0;
            coldCrustPlanet->atmosphere.crustCarbonateCarbonDioxideMassKilograms = 0.0;
            coldCrustPlanet->atmosphere.volatileAndAtmosphereInternalEnergyJoules =
                columnAtmosphere::computeVolatileReservoirTargetEnergyJoules(coldCrustPlanet->atmosphere, 600.0,
                                                                             1150.0);
            columnAtmosphere::refreshDerivedAtmosphereState(coldCrustPlanet->atmosphere, gravity, surfaceArea, 600.0);
            planetColumns::computeColumnIsostasy(*coldCrustPlanet);

            const time::PhysicalInterval twoHundredBillionYearInterval{
                .beginSeconds = time::ExactSeconds{0},
                .durationSeconds =
                    time::ExactSeconds{static_cast<std::int64_t>(200'000'000'000.0 * chronology::secondsPerJulianYear)},
            };
            const auto beforeColdState = *coldCrustPlanet;
            const auto beforeColdBalance = planetColumns::computePlanetColumnBalance(beforeColdState);
            auto coldSingle = beforeColdState;
            auto coldMulti = beforeColdState;
            const auto coldSingleResult = columnAeolian::evolveColumnAeolian(coldSingle, twoHundredBillionYearInterval);
            const auto coldMultiResult =
                columnAeolian::evolveColumnAeolian(coldMulti, twoHundredBillionYearInterval, {}, &workQueue);
            const auto coldVerified = planetColumns::verifyPlanetColumnStep(beforeColdState, coldSingle);
            const auto afterColdBalance = planetColumns::computePlanetColumnBalance(coldSingle);

            const double coldMovedMassZero =
                (beforeColdState.basaltMassKilograms[0U] + beforeColdState.felsicMassKilograms[0U]) -
                (coldSingle.basaltMassKilograms[0U] + coldSingle.felsicMassKilograms[0U]);
            const double coldMovedEnergyZero =
                beforeColdState.crustInternalEnergyJoules[0U] - coldSingle.crustInternalEnergyJoules[0U];
            const double coldTransferredSpecificEnthalpy =
                coldMovedMassZero > 0.0 ? (coldMovedEnergyZero / coldMovedMassZero) : 0.0;
            const double coldRawSurfaceSpecificEnthalpy =
                planetColumns::crustSpecificEnthalpyJoulesPerKilogram(600.0, coldBulkZero.felsicSilicateFraction, 0.0);
            const double coldEnergyRelativeError =
                std::abs(afterColdBalance.crustInternalEnergyJoules - beforeColdBalance.crustInternalEnergyJoules) /
                std::max(beforeColdBalance.crustInternalEnergyJoules, 1.0);
            bool allColumnsAboveCosmicMicrowaveBackground = true;
            for (std::uint32_t cellIndex = 0U; cellIndex < coldSingle.columnCount(); ++cellIndex) {
                if (!(coldSingle.crustTemperatureKelvin[cellIndex] >=
                      columnThermal::cosmicMicrowaveBackgroundTemperatureKelvin)) {
                    allColumnsAboveCosmicMicrowaveBackground = false;
                }
            }
            requireSimulationCondition(
                failures,
                coldSingleResult.has_value() && coldMultiResult.has_value() && coldVerified.has_value() &&
                    coldSingleResult->transportSubsteps > 1U && coldMovedMassZero > 0.0 &&
                    coldTransferredSpecificEnthalpy > 0.0 &&
                    coldTransferredSpecificEnthalpy < 0.75 * coldRawSurfaceSpecificEnthalpy &&
                    coldSingle.crustTemperatureKelvin[0U] < 10.0 && allColumnsAboveCosmicMicrowaveBackground &&
                    coldEnergyRelativeError < 1.0e-13 &&
                    coldSingle.crustInternalEnergyJoules == coldMulti.crustInternalEnergyJoules &&
                    coldSingle.crustTemperatureKelvin == coldMulti.crustTemperatureKelvin &&
                    coldSingle.basaltMassKilograms == coldMulti.basaltMassKilograms &&
                    coldSingle.felsicMassKilograms == coldMulti.felsicMassKilograms,
                "Cold 20 K crust with 600 K skin triggers CMB energy clamp with < 1e-13 energy conservation, T >= "
                "T_CMB, and 1T == 4T parity");
        }
    }

    // 2d. High-iron (> 30% Fe) crust remains strictly stable (zero anti-diffusive blowup, exact surfaceIron
    // invariance).
    auto highIronPlanet = buildSolidOneBarPlanet(2U, 101'325.0, true);
    if (highIronPlanet) {
        normalizeUniformCrustAndMantle(*highIronPlanet, 500.0, 290.0);
        for (std::uint32_t cellIndex = 0U; cellIndex < highIronPlanet->columnCount(); ++cellIndex) {
            const double cellArea = highIronPlanet->grid->cellAreasSquareMeters[cellIndex];
            const double plainIronMass = 2'500.0 * planetColumns::referenceIronDensityKilogramsPerCubicMeter * cellArea;
            highIronPlanet->surfaceIronMassKilograms[cellIndex] += plainIronMass;
            if (cellIndex == 0U) {
                highIronPlanet->felsicMassKilograms[0U] +=
                    12'000.0 * planetColumns::referenceFelsicDensityKilogramsPerCubicMeter * cellArea;
                highIronPlanet->surfaceIronMassKilograms[0U] +=
                    500.0 * planetColumns::referenceIronDensityKilogramsPerCubicMeter * cellArea;
            }
            const auto bulk = planetColumns::computeColumnCrustBulkProperties(*highIronPlanet, cellIndex);
            highIronPlanet->crustInternalEnergyJoules[cellIndex] =
                bulk.totalMassKilograms * planetColumns::crustSpecificEnthalpyJoulesPerKilogram(
                                              500.0, bulk.felsicMassFraction, bulk.ironMassFraction);
        }
        planetColumns::seedPlanetStratigraphyFromBulkScalars(*highIronPlanet);
        planetColumns::computeColumnIsostasy(*highIronPlanet);

        const auto highIronBulkZero = planetColumns::computeColumnCrustBulkProperties(*highIronPlanet, 0U);
        const auto highIronBefore = *highIronPlanet;
        const double peakIronElevationBefore = highIronBefore.elevationMeters[0U];
        auto highIronSingle = highIronBefore;
        auto highIronMulti = highIronBefore;
        const auto highIronSingleResult = columnAeolian::evolveColumnAeolian(highIronSingle, tenMillionYearInterval);
        const auto highIronMultiResult =
            columnAeolian::evolveColumnAeolian(highIronMulti, tenMillionYearInterval, {}, &workQueue);
        const auto highIronVerified = planetColumns::verifyPlanetColumnStep(highIronBefore, highIronSingle);

        requireSimulationCondition(
            failures,
            highIronBulkZero.ironMassFraction > 0.30 && highIronSingleResult.has_value() &&
                highIronMultiResult.has_value() && highIronVerified.has_value() &&
                highIronSingleResult->transportedCrustMassKilograms > 0.0 &&
                highIronSingle.elevationMeters[0U] < peakIronElevationBefore &&
                highIronSingle.surfaceIronMassKilograms == highIronBefore.surfaceIronMassKilograms &&
                highIronSingle.basaltMassKilograms == highIronMulti.basaltMassKilograms &&
                highIronSingle.felsicMassKilograms == highIronMulti.felsicMassKilograms &&
                highIronSingle.crustInternalEnergyJoules == highIronMulti.crustInternalEnergyJoules,
            "High-iron (>30% Fe) crust remains strictly diffusive with exact immobile surfaceIron lag and 1T == 4T");
    }

    // 2e. Unburied impact-gardened regolith fluence (0.0008 saturation) boosts aeolian transport while deep volcanic
    //     burial suppresses the boost back to bare bedrock.
    auto bareRegolithPlanet = buildSolidOneBarPlanet(2U, 101'325.0, true);
    if (bareRegolithPlanet) {
        normalizeUniformCrustAndMantle(*bareRegolithPlanet, 500.0, 290.0);
        const double cellZeroArea = bareRegolithPlanet->grid->cellAreasSquareMeters[0U];
        const double addedFelsic =
            12'000.0 * planetColumns::referenceFelsicDensityKilogramsPerCubicMeter * cellZeroArea;
        bareRegolithPlanet->felsicMassKilograms[0U] += addedFelsic;
        bareRegolithPlanet->crustInternalEnergyJoules[0U] +=
            addedFelsic * planetColumns::crustSpecificEnthalpyJoulesPerKilogram(500.0, 1.0, 0.0);
        planetColumns::seedColumnStratigraphyFromBulkScalars(*bareRegolithPlanet, 0U);
        planetColumns::computeColumnIsostasy(*bareRegolithPlanet);

        auto unburiedRegolithPlanet = *bareRegolithPlanet;
        unburiedRegolithPlanet.impactCraters.cellImpactFluencePerSquareKilometer[0U] = 0.002F;
        unburiedRegolithPlanet.impactCraters.cellImpactBurialDepthMeters[0U] = 0.0F;

        auto buriedRegolithPlanet = unburiedRegolithPlanet;
        buriedRegolithPlanet.impactCraters.cellImpactBurialDepthMeters[0U] = 200.0F;

        const auto bareResult = columnAeolian::evolveColumnAeolian(*bareRegolithPlanet, tenMillionYearInterval);
        const auto unburiedResult = columnAeolian::evolveColumnAeolian(unburiedRegolithPlanet, tenMillionYearInterval);
        const auto buriedResult = columnAeolian::evolveColumnAeolian(buriedRegolithPlanet, tenMillionYearInterval);
        requireSimulationCondition(
            failures,
            bareResult.has_value() && unburiedResult.has_value() && buriedResult.has_value() &&
                bareResult->transportedCrustMassKilograms > 0.0 &&
                unburiedResult->transportedCrustMassKilograms > 1.5 * bareResult->transportedCrustMassKilograms &&
                std::abs(buriedResult->transportedCrustMassKilograms - bareResult->transportedCrustMassKilograms) <=
                    0.01 * bareResult->transportedCrustMassKilograms,
            "Unburied impact-gardened regolith fluence boosts aeolian transport while volcanic burial suppresses it");
    }

    // 2f. Stratified surficial sediment provenance: windblown felsic sand resting over thick basaltic crust must
    //     transport felsic-provenance silicate mass instead of transmuting into deep-crustal basalt while conserving
    //     basalt, felsic, sediment cover, and crustal internal energy to < 1e-14 with exact 1T == 4T parity.
    auto provenancePlanet = buildSolidOneBarPlanet(2U, 101'325.0, true);
    if (provenancePlanet) {
        normalizeUniformCrustAndMantle(*provenancePlanet, 500.0, 290.0);
        const auto& grid = *provenancePlanet->grid;
        for (std::uint32_t cellIndex = 0U; cellIndex < provenancePlanet->columnCount(); ++cellIndex) {
            const double cellArea = grid.cellAreasSquareMeters[cellIndex];
            const double basaltMass = 10'000.0 * planetColumns::referenceBasaltDensityKilogramsPerCubicMeter * cellArea;
            provenancePlanet->basaltMassKilograms[cellIndex] = basaltMass;
            provenancePlanet->felsicMassKilograms[cellIndex] = 0.0;
            provenancePlanet->surfaceIronMassKilograms[cellIndex] = 0.0;
            provenancePlanet->coarseSiliciclasticMassKilograms[cellIndex] = 0.0;
            provenancePlanet->fineSiliciclasticMassKilograms[cellIndex] = 0.0;
            provenancePlanet->soilRegolithMassKilograms[cellIndex] = 0.0;
            provenancePlanet->crustInternalEnergyJoules[cellIndex] =
                basaltMass * planetColumns::crustSpecificEnthalpyJoulesPerKilogram(500.0, 0.0, 0.0);
            provenancePlanet->crustTemperatureKelvin[cellIndex] = 500.0;
            provenancePlanet->surfaceLiquidFraction[cellIndex] = 0.0;
        }
        const double cellZeroArea = grid.cellAreasSquareMeters[0U];
        const double surficialFelsicSandMass =
            2'500.0 * planetColumns::referenceFelsicDensityKilogramsPerCubicMeter * cellZeroArea;
        provenancePlanet->felsicMassKilograms[0U] = surficialFelsicSandMass;
        provenancePlanet->coarseSiliciclasticMassKilograms[0U] = surficialFelsicSandMass;
        provenancePlanet->brittleDamage[0U] = 0.8;
        planetColumns::seedPlanetStratigraphyFromBulkScalars(*provenancePlanet);
        const auto donorBulk = planetColumns::computeColumnCrustBulkProperties(*provenancePlanet, 0U);
        provenancePlanet->crustInternalEnergyJoules[0U] =
            donorBulk.totalMassKilograms * planetColumns::crustSpecificEnthalpyJoulesPerKilogram(
                                               500.0, donorBulk.felsicMassFraction, donorBulk.ironMassFraction);
        planetColumns::computeColumnIsostasy(*provenancePlanet);

        const auto provenanceBefore = *provenancePlanet;
        const auto beforeBalance = planetColumns::computePlanetColumnBalance(provenanceBefore);
        auto provenanceSingle = provenanceBefore;
        auto provenanceMulti = provenanceBefore;
        const auto provenanceSingleResult =
            columnAeolian::evolveColumnAeolian(provenanceSingle, tenMillionYearInterval);
        const auto provenanceMultiResult =
            columnAeolian::evolveColumnAeolian(provenanceMulti, tenMillionYearInterval, {}, &workQueue);
        const auto provenanceVerified = planetColumns::verifyPlanetColumnStep(provenanceBefore, provenanceSingle);
        const auto afterBalance = planetColumns::computePlanetColumnBalance(provenanceSingle);

        const double donorFelsicLoss =
            provenanceBefore.felsicMassKilograms[0U] - provenanceSingle.felsicMassKilograms[0U];
        const double donorBasaltChange =
            std::abs(provenanceSingle.basaltMassKilograms[0U] - provenanceBefore.basaltMassKilograms[0U]);
        const double basaltRelativeError =
            std::abs(afterBalance.basaltMassKilograms - beforeBalance.basaltMassKilograms) /
            std::max(beforeBalance.basaltMassKilograms, 1.0);
        const double felsicRelativeError =
            std::abs(afterBalance.felsicMassKilograms - beforeBalance.felsicMassKilograms) /
            std::max(beforeBalance.felsicMassKilograms, 1.0);
        const double energyRelativeError =
            std::abs(afterBalance.crustInternalEnergyJoules - beforeBalance.crustInternalEnergyJoules) /
            std::max(beforeBalance.crustInternalEnergyJoules, 1.0);

        world::CompensatedSum beforeCoverSum{};
        world::CompensatedSum afterCoverSum{};
        for (std::uint32_t cellIndex = 0U; cellIndex < provenanceBefore.columnCount(); ++cellIndex) {
            world::accumulate(beforeCoverSum, provenanceBefore.coarseSiliciclasticMassKilograms[cellIndex] +
                                                  provenanceBefore.fineSiliciclasticMassKilograms[cellIndex]);
            world::accumulate(afterCoverSum, provenanceSingle.coarseSiliciclasticMassKilograms[cellIndex] +
                                                 provenanceSingle.fineSiliciclasticMassKilograms[cellIndex]);
        }
        const double coverRelativeError = std::abs(world::combined(afterCoverSum) - world::combined(beforeCoverSum)) /
                                          std::max(world::combined(beforeCoverSum), 1.0);

        bool allNeighborsReceivedPureFelsicSand = true;
        world::CompensatedSum neighborFelsicGainSum{};
        const std::uint8_t neighborCount = grid.cellPolygonVertexCounts[0U];
        for (std::uint8_t slot = 0U; slot < neighborCount; ++slot) {
            const std::uint32_t neighborIndex = grid.cellNeighborIndices[0U][slot];
            world::accumulate(neighborFelsicGainSum, provenanceSingle.felsicMassKilograms[neighborIndex]);
            if (!(provenanceSingle.felsicMassKilograms[neighborIndex] > 0.0) ||
                provenanceSingle.basaltMassKilograms[neighborIndex] !=
                    provenanceBefore.basaltMassKilograms[neighborIndex] ||
                !(provenanceSingle.coarseSiliciclasticMassKilograms[neighborIndex] > 0.0)) {
                allNeighborsReceivedPureFelsicSand = false;
            }
        }
        const double totalNeighborFelsicGain = world::combined(neighborFelsicGainSum);
        requireSimulationCondition(
            failures,
            provenanceSingleResult.has_value() && provenanceMultiResult.has_value() && provenanceVerified.has_value() &&
                provenanceSingleResult->transportedCrustMassKilograms > 0.0 && donorFelsicLoss > 0.0 &&
                donorBasaltChange == 0.0 &&
                std::abs(totalNeighborFelsicGain - provenanceSingleResult->transportedCrustMassKilograms) <=
                    1.0e-14 * provenanceSingleResult->transportedCrustMassKilograms &&
                std::abs(donorFelsicLoss - totalNeighborFelsicGain) <=
                    1.0e-14 * provenanceBefore.felsicMassKilograms[0U] &&
                allNeighborsReceivedPureFelsicSand && basaltRelativeError < 1.0e-14 && felsicRelativeError < 1.0e-14 &&
                coverRelativeError < 1.0e-14 && energyRelativeError < 1.0e-14 &&
                provenanceSingle.basaltMassKilograms == provenanceMulti.basaltMassKilograms &&
                provenanceSingle.felsicMassKilograms == provenanceMulti.felsicMassKilograms &&
                provenanceSingle.coarseSiliciclasticMassKilograms == provenanceMulti.coarseSiliciclasticMassKilograms &&
                provenanceSingle.fineSiliciclasticMassKilograms == provenanceMulti.fineSiliciclasticMassKilograms &&
                provenanceSingle.crustInternalEnergyJoules == provenanceMulti.crustInternalEnergyJoules,
            "Aeolian transport moves surficial felsic sediment provenance over basaltic crust without transmuting "
            "deep basalt while conserving basalt, felsic, cover, and energy to < 1e-14 with 1T == 4T parity");
    }

    // Molten magma ocean control: zero solid competence -> strictly zero aeolian transport.
    planetColumns::PlanetParameters magmaParameters{};
    magmaParameters.seed = 42U;
    magmaParameters.subdivisionLevel = 2U;
    magmaParameters.enableAtmosphere = true;
    magmaParameters.enableBolideBombardment = false;
    auto magmaPlanet = planetEvolution::initializePlanetColumns(magmaParameters);
    if (magmaPlanet) {
        const auto magmaAeolian = columnAeolian::evolveColumnAeolian(*magmaPlanet, tenMillionYearInterval);
        requireSimulationCondition(failures,
                                   magmaAeolian.has_value() && magmaAeolian->transportedCrustMassKilograms == 0.0 &&
                                       magmaAeolian->transportSubsteps == 0U,
                                   "evolveColumnAeolian performs zero transport on fully molten magma ocean");
    }

    // 3. Semigroup dt-invariance & differential R^-2 size scaling of aeolian crater abrasion.
    auto singleCraterPlanet = buildSolidOneBarPlanet(2U, 101'325.0, true);
    if (singleCraterPlanet) {
        const auto makeCrater = [&](float rimRadiusMeters, float depthMeters, float rimHeightMeters) {
            crustalImpacts::ImpactCraterRecord record{};
            record.centerDirectionX = static_cast<float>(singleCraterPlanet->grid->cellDirections[0U].coordinateX);
            record.centerDirectionY = static_cast<float>(singleCraterPlanet->grid->cellDirections[0U].coordinateY);
            record.centerDirectionZ = static_cast<float>(singleCraterPlanet->grid->cellDirections[0U].coordinateZ);
            record.rimRadiusMeters = rimRadiusMeters;
            record.excavationDepthMeters = depthMeters;
            record.rimHeightMeters = rimHeightMeters;
            record.impactAngleRadians = static_cast<float>(0.25 * std::numbers::pi);
            record.hostCellIndex = 0U;
            return record;
        };
        requireSimulationCondition(
            failures,
            singleCraterPlanet->impactCraters.macroCraters.append(makeCrater(1'000.0F, 400.0F, 120.0F)).has_value() &&
                singleCraterPlanet->impactCraters.macroCraters.append(makeCrater(10'000.0F, 1'800.0F, 500.0F))
                    .has_value(),
            "Aeolian abrasion test appends 1 km and 10 km macro crater records");
        auto splitCraterPlanet = *singleCraterPlanet;

        const columnImpacts::ColumnImpactSurfaceResurfacing aeolianOnly{
            .aeolianCraterDiffusivitySquareMetersPerSecond = 1.0e-10,
        };
        const time::PhysicalInterval tenMillionYears{
            .beginSeconds = time::ExactSeconds{0},
            .durationSeconds =
                time::ExactSeconds{static_cast<std::int64_t>(10'000'000.0 * chronology::secondsPerJulianYear)},
        };
        const time::PhysicalInterval firstFiveMillionYears{
            .beginSeconds = time::ExactSeconds{0},
            .durationSeconds =
                time::ExactSeconds{static_cast<std::int64_t>(5'000'000.0 * chronology::secondsPerJulianYear)},
        };
        const time::PhysicalInterval secondFiveMillionYears{
            .beginSeconds =
                time::ExactSeconds{static_cast<std::int64_t>(5'000'000.0 * chronology::secondsPerJulianYear)},
            .durationSeconds =
                time::ExactSeconds{static_cast<std::int64_t>(5'000'000.0 * chronology::secondsPerJulianYear)},
        };
        const auto singleStep =
            columnImpacts::advectAndRelaxColumnImpactCatalog(*singleCraterPlanet, tenMillionYears, aeolianOnly);
        const auto splitFirst =
            columnImpacts::advectAndRelaxColumnImpactCatalog(splitCraterPlanet, firstFiveMillionYears, aeolianOnly);
        const auto splitSecond =
            columnImpacts::advectAndRelaxColumnImpactCatalog(splitCraterPlanet, secondFiveMillionYears, aeolianOnly);
        requireSimulationCondition(failures,
                                   singleStep.has_value() && splitFirst.has_value() && splitSecond.has_value() &&
                                       singleCraterPlanet->impactCraters.macroCraters.size() == 2U &&
                                       splitCraterPlanet.impactCraters.macroCraters.size() == 2U,
                                   "Aeolian crater abrasion relaxation succeeds across coarse and split steps");
        if (singleCraterPlanet->impactCraters.macroCraters.size() == 2U &&
            splitCraterPlanet.impactCraters.macroCraters.size() == 2U) {
            const double smallSingleDegradation =
                singleCraterPlanet->impactCraters.macroCraters[0U].degradationFraction;
            const double smallSplitDegradation = splitCraterPlanet.impactCraters.macroCraters[0U].degradationFraction;
            const double largeSingleDegradation =
                singleCraterPlanet->impactCraters.macroCraters[1U].degradationFraction;
            requireSimulationNear(failures, "Aeolian crater abrasion obeys exact semigroup dt-invariance",
                                  smallSingleDegradation, smallSplitDegradation, 1.0e-5, "");
            requireSimulationCondition(
                failures, smallSingleDegradation > 50.0 * largeSingleDegradation && smallSingleDegradation > 0.1,
                "Aeolian crater abrasion degrades smaller 1 km craters much faster than 10 km craters (~R^-2)");
            requireSimulationNear(failures, "Mesoscale cell aeolian degradation obeys semigroup dt-invariance",
                                  static_cast<double>(singleCraterPlanet->impactCraters.cellImpactDegradation[0U]),
                                  static_cast<double>(splitCraterPlanet.impactCraters.cellImpactDegradation[0U]),
                                  1.0e-5, "");
        }

        // 3b. Underwater (5 km ocean), sea-ice ocean, valid dry glaciated/snow-covered land (via cycle-free
        //     column-aeolian exposure export), and densely vegetated crater abrasion masking: wind MUST NEVER abrade
        //     submerged ocean-floor, sea-ice, or continental glacier/snowpack craters, while bare dry craters abrade.
        auto maskedCraterPlanet = buildSolidOneBarPlanet(2U, 101'325.0, true);
        if (maskedCraterPlanet) {
            maskedCraterPlanet->parameters.enableBiosphere = true;
            const auto& maskedGrid = *maskedCraterPlanet->grid;
            const std::uint32_t cellCount = maskedCraterPlanet->columnCount();
            const std::uint32_t underwaterCell = 0U;
            const std::uint32_t seaIceOceanCell = 1U;
            const std::uint32_t dryGlaciatedCell = 2U;
            const std::uint32_t drySnowCoveredCell = 3U;
            const std::uint32_t denselyVegetatedCell = 4U;
            const std::uint32_t bareSubaerialCell = 5U;
            for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
                maskedCraterPlanet->waterMassKilograms[cellIndex] = 0.0;
                maskedCraterPlanet->surfaceIceMassKilograms[cellIndex] = 0.0;
                maskedCraterPlanet->surfaceIceFraction[cellIndex] = 0.0;
                maskedCraterPlanet->vegetationCarbonMassKilograms[cellIndex] = 0.0;
                maskedCraterPlanet->elevationMeters[cellIndex] = 500.0;
            }
            const double underwaterArea = maskedGrid.cellAreasSquareMeters[underwaterCell];
            maskedCraterPlanet->elevationMeters[underwaterCell] = -5'000.0;
            maskedCraterPlanet->waterMassKilograms[underwaterCell] =
                5'000.0 * underwaterArea * planetColumns::referenceWaterDensityKilogramsPerCubicMeter;

            const double seaIceArea = maskedGrid.cellAreasSquareMeters[seaIceOceanCell];
            maskedCraterPlanet->elevationMeters[seaIceOceanCell] = -5'000.0;
            maskedCraterPlanet->waterMassKilograms[seaIceOceanCell] =
                5'000.0 * seaIceArea * planetColumns::referenceWaterDensityKilogramsPerCubicMeter;
            maskedCraterPlanet->surfaceIceFraction[seaIceOceanCell] = 1.0;
            maskedCraterPlanet->surfaceIceMassKilograms[seaIceOceanCell] =
                10.0 * seaIceArea * planetColumns::referenceWaterDensityKilogramsPerCubicMeter;

            maskedCraterPlanet->vegetationCarbonMassKilograms[denselyVegetatedCell] =
                18.0 * maskedGrid.cellAreasSquareMeters[denselyVegetatedCell];

            const auto appendMaskedCrater = [&](std::uint32_t hostCell) {
                crustalImpacts::ImpactCraterRecord record{};
                record.centerDirectionX = static_cast<float>(maskedGrid.cellDirections[hostCell].coordinateX);
                record.centerDirectionY = static_cast<float>(maskedGrid.cellDirections[hostCell].coordinateY);
                record.centerDirectionZ = static_cast<float>(maskedGrid.cellDirections[hostCell].coordinateZ);
                record.rimRadiusMeters = 1'000.0F;
                record.excavationDepthMeters = 400.0F;
                record.rimHeightMeters = 120.0F;
                record.impactAngleRadians = static_cast<float>(0.25 * std::numbers::pi);
                record.hostCellIndex = hostCell;
                const auto appended = maskedCraterPlanet->impactCraters.macroCraters.append(record);
                requireSimulationCondition(failures, appended.has_value(),
                                           "Masked crater test fixture appends macro crater record");
            };
            appendMaskedCrater(underwaterCell);
            appendMaskedCrater(seaIceOceanCell);
            appendMaskedCrater(dryGlaciatedCell);
            appendMaskedCrater(drySnowCoveredCell);
            appendMaskedCrater(denselyVegetatedCell);
            appendMaskedCrater(bareSubaerialCell);

            const auto validatedFixture = planetColumns::validatePlanetColumnsState(*maskedCraterPlanet);
            requireSimulationCondition(failures, validatedFixture.has_value(),
                                       "Masked crater exposure test fixture satisfies validatePlanetColumnsState");

            columnHydrosphere::HydrosphereErosionClimateContext cryosphereClimate{};
            cryosphereClimate.subBoilingMask.assign(cellCount, 1U);
            cryosphereClimate.grossPrecipitationMetersPerSecond.assign(cellCount, 0.0);
            cryosphereClimate.potentialEvaporationMetersPerSecond.assign(cellCount, 0.0);
            cryosphereClimate.equilibriumSnowIceFraction.assign(cellCount, 0.0F);
            cryosphereClimate.equilibriumGlacierFraction.assign(cellCount, 0.0F);
            cryosphereClimate.snowfallMassBalanceMetersPerSecond.assign(cellCount, 0.0);
            cryosphereClimate.equilibriumGlacierFraction[dryGlaciatedCell] = 1.0F;
            cryosphereClimate.equilibriumSnowIceFraction[drySnowCoveredCell] = 1.0F;
            cryosphereClimate.valid = true;

            std::vector<float> exportedAeolianExposure{};
            auto aeolianExposurePlanet = *maskedCraterPlanet;
            const auto aeolianStep = columnAeolian::evolveColumnAeolian(
                aeolianExposurePlanet, tenMillionYears, {}, nullptr, &cryosphereClimate, &exportedAeolianExposure);
            requireSimulationCondition(
                failures,
                aeolianStep.has_value() && aeolianStep->craterAbrasionDiffusivitySquareMetersPerSecond > 0.0 &&
                    exportedAeolianExposure.size() == cellCount && exportedAeolianExposure[underwaterCell] == 0.0F &&
                    exportedAeolianExposure[seaIceOceanCell] == 0.0F &&
                    exportedAeolianExposure[dryGlaciatedCell] == 0.0F &&
                    exportedAeolianExposure[drySnowCoveredCell] == 0.0F &&
                    exportedAeolianExposure[denselyVegetatedCell] > 0.0F &&
                    exportedAeolianExposure[denselyVegetatedCell] < 0.05F &&
                    exportedAeolianExposure[bareSubaerialCell] == 1.0F,
                "column-aeolian exports exact 0.0 crater exposure on ocean, sea-ice, and dry glacier/snow columns");

            columnImpacts::ColumnImpactSurfaceResurfacing maskedAeolianResurfacing{};
            maskedAeolianResurfacing.aeolianCraterDiffusivitySquareMetersPerSecond =
                aeolianOnly.aeolianCraterDiffusivitySquareMetersPerSecond;
            maskedAeolianResurfacing.cellStepAeolianCraterExposure = exportedAeolianExposure;

            auto zeroAeolianControlPlanet = *maskedCraterPlanet;
            const columnImpacts::ColumnImpactSurfaceResurfacing zeroAeolianControl{};
            const auto maskedStep = columnImpacts::advectAndRelaxColumnImpactCatalog(
                *maskedCraterPlanet, tenMillionYears, maskedAeolianResurfacing);
            const auto controlStep = columnImpacts::advectAndRelaxColumnImpactCatalog(
                zeroAeolianControlPlanet, tenMillionYears, zeroAeolianControl);
            const auto& catalog = maskedCraterPlanet->impactCraters;
            const auto& controlCatalog = zeroAeolianControlPlanet.impactCraters;
            requireSimulationCondition(failures,
                                       maskedStep.has_value() && controlStep.has_value() &&
                                           catalog.macroCraters.size() == 6U &&
                                           controlCatalog.macroCraters.size() == 6U,
                                       "Masked underwater/sea-ice/glacier/snow/vegetated/bare crater step succeeds");
            if (catalog.macroCraters.size() == 6U && controlCatalog.macroCraters.size() == 6U) {
                const double underwaterAeolianDelta =
                    catalog.macroCraters[0U].degradationFraction - controlCatalog.macroCraters[0U].degradationFraction;
                const double seaIceAeolianDelta =
                    catalog.macroCraters[1U].degradationFraction - controlCatalog.macroCraters[1U].degradationFraction;
                const double dryGlacierAeolianDelta =
                    catalog.macroCraters[2U].degradationFraction - controlCatalog.macroCraters[2U].degradationFraction;
                const double drySnowAeolianDelta =
                    catalog.macroCraters[3U].degradationFraction - controlCatalog.macroCraters[3U].degradationFraction;
                const double vegetatedAeolianDelta =
                    catalog.macroCraters[4U].degradationFraction - controlCatalog.macroCraters[4U].degradationFraction;
                const double bareSubaerialAeolianDelta =
                    catalog.macroCraters[5U].degradationFraction - controlCatalog.macroCraters[5U].degradationFraction;
                const double underwaterMesoscaleDegradation =
                    static_cast<double>(catalog.cellImpactDegradation[underwaterCell]);
                const double seaIceMesoscaleDegradation =
                    static_cast<double>(catalog.cellImpactDegradation[seaIceOceanCell]);
                const double dryGlacierMesoscaleDegradation =
                    static_cast<double>(catalog.cellImpactDegradation[dryGlaciatedCell]);
                const double drySnowMesoscaleDegradation =
                    static_cast<double>(catalog.cellImpactDegradation[drySnowCoveredCell]);
                const double bareSubaerialMesoscaleDegradation =
                    static_cast<double>(catalog.cellImpactDegradation[bareSubaerialCell]);
                requireSimulationCondition(
                    failures,
                    underwaterAeolianDelta == 0.0 && underwaterMesoscaleDegradation == 0.0 &&
                        seaIceAeolianDelta == 0.0 && seaIceMesoscaleDegradation == 0.0 &&
                        dryGlacierAeolianDelta == 0.0 && dryGlacierMesoscaleDegradation == 0.0 &&
                        drySnowAeolianDelta == 0.0 && drySnowMesoscaleDegradation == 0.0 &&
                        bareSubaerialAeolianDelta > 0.10 && bareSubaerialMesoscaleDegradation > 0.0 &&
                        vegetatedAeolianDelta < 0.05 * bareSubaerialAeolianDelta,
                    "Underwater 5 km ocean, sea-ice ocean, and dry glaciated/snow-covered craters receive exact 0.0 "
                    "aeolian abrasion while bare dry craters abrade cleanly and dense vegetation shelters abrasion");
            }
        }
    }
    // 4. Slice T1B local aeolian saltation & bedform snapshot: Fecan (1999) moisture inhibition, Andreotti (2002)
    //    drag-length planetary density scaling (Mars > Earth > Venus), water/snow masking, zero-wind/vacuum controls,
    //    and 1T == 4T bitwise parity without mutating PlanetColumns.
    {
        auto aeolianPlanet = buildSolidOneBarPlanet(2U, 101'325.0, true);
        if (aeolianPlanet) {
            auto& columns = *aeolianPlanet;
            columns.parameters.uniformInsolationControl = true;
            const auto& grid = *columns.grid;
            const std::uint32_t cellCount = columns.columnCount();
            for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
                columns.elevationMeters[cellIndex] = 200.0;
                columns.waterMassKilograms[cellIndex] = 0.0;
                columns.surfaceIceFraction[cellIndex] = 0.0;
                columns.brittleDamage[cellIndex] = 0.5;
            }

            const std::uint32_t humidCell = 0U;
            const std::uint32_t aridCell = 1U;
            const std::uint32_t underwaterCell = 2U;
            const std::uint32_t snowCoveredCell = 3U;
            const std::uint32_t ironLagCell = 4U;

            columns.elevationMeters[underwaterCell] = -600.0;
            columns.waterMassKilograms[underwaterCell] = 500.0 * grid.cellAreasSquareMeters[underwaterCell] *
                                                         planetColumns::referenceWaterDensityKilogramsPerCubicMeter;
            columns.surfaceIronMassKilograms[ironLagCell] = 8'000.0 * grid.cellAreasSquareMeters[ironLagCell] *
                                                            planetColumns::referenceIronDensityKilogramsPerCubicMeter;
            planetColumns::seedColumnStratigraphyFromBulkScalars(columns, ironLagCell);

            const auto windField = columnHydrosphere::evaluatePlanetarySurfaceWindField(columns);
            columnHydrosphere::ColumnHydrologicDrainageSnapshot drainage{};
            drainage.grossPrecipitationMetersPerSecond.assign(cellCount, 0.0f);
            drainage.budykoAridityIndex.assign(cellCount, 5.0f);
            drainage.downhillFlowEast.assign(cellCount, 0.0f);
            drainage.downhillFlowNorth.assign(cellCount, 0.0f);
            drainage.equilibriumSnowIceFraction.assign(cellCount, 0.0f);
            drainage.equilibriumGlacierFraction.assign(cellCount, 0.0f);

            // Identical wind on humidCell (Phi = 0.3 < 0.5) vs aridCell (Phi = 5.0 > 3.0).
            drainage.budykoAridityIndex[humidCell] = 0.3f;
            drainage.grossPrecipitationMetersPerSecond[humidCell] =
                static_cast<float>(1.5 / chronology::secondsPerJulianYear);
            drainage.budykoAridityIndex[aridCell] = 5.0f;
            drainage.grossPrecipitationMetersPerSecond[aridCell] =
                static_cast<float>(0.05 / chronology::secondsPerJulianYear);
            drainage.equilibriumSnowIceFraction[snowCoveredCell] = 1.0f;

            const auto beforeColumns = columns;
            core::WorkQueue parityQueue(4U);
            const auto snapshotSingle = columnAeolian::evaluateColumnAeolianTransport(columns, windField, drainage);
            const auto snapshotMulti = columnAeolian::evaluateColumnAeolianTransport(
                columns, windField, drainage, static_cast<double>(chronology::planetGenerationEnd.epochSeconds),
                &parityQueue);

            const bool bitwiseParity =
                snapshotSingle.localFrictionVelocityMetersPerSecond ==
                    snapshotMulti.localFrictionVelocityMetersPerSecond &&
                snapshotSingle.moistureInhibitedThresholdVelocityMetersPerSecond ==
                    snapshotMulti.moistureInhibitedThresholdVelocityMetersPerSecond &&
                snapshotSingle.localSaltationMassFluxKilogramsPerMeterSecond ==
                    snapshotMulti.localSaltationMassFluxKilogramsPerMeterSecond &&
                snapshotSingle.aerodynamicDragLengthMeters == snapshotMulti.aerodynamicDragLengthMeters &&
                snapshotSingle.sandAccumulationPotential == snapshotMulti.sandAccumulationPotential &&
                snapshotSingle.deflationLagPotential == snapshotMulti.deflationLagPotential;

            // Zero-wind control on atmospheric planet: saltation & bedform potentials must vanish identically.
            columnHydrosphere::PlanetarySurfaceWindField calmWind = windField;
            std::fill(calmWind.windEastMetersPerSecond.begin(), calmWind.windEastMetersPerSecond.end(), 0.0f);
            std::fill(calmWind.windNorthMetersPerSecond.begin(), calmWind.windNorthMetersPerSecond.end(), 0.0f);
            std::fill(calmWind.windSpeedTenMetersPerSecond.begin(), calmWind.windSpeedTenMetersPerSecond.end(), 0.0f);
            const auto calmSnapshot = columnAeolian::evaluateColumnAeolianTransport(columns, calmWind, drainage);

            // Vacuum control: all 6 snapshot vectors must equal exact 0.0f.
            auto vacuumColumns = columns;
            vacuumColumns.atmosphere.surfacePressurePascals = 0.0;
            const auto vacuumWind = columnHydrosphere::evaluatePlanetarySurfaceWindField(vacuumColumns);
            const auto vacuumDrainage = columnHydrosphere::evaluateColumnHydrologicDrainage(vacuumColumns);
            const auto vacuumSnapshot =
                columnAeolian::evaluateColumnAeolianTransport(vacuumColumns, vacuumWind, vacuumDrainage);

            bool calmAndVacuumStrictlyZero = true;
            for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
                if (calmSnapshot.localFrictionVelocityMetersPerSecond[cellIndex] != 0.0f ||
                    calmSnapshot.localSaltationMassFluxKilogramsPerMeterSecond[cellIndex] != 0.0f ||
                    calmSnapshot.sandAccumulationPotential[cellIndex] != 0.0f ||
                    calmSnapshot.deflationLagPotential[cellIndex] != 0.0f) {
                    calmAndVacuumStrictlyZero = false;
                }
                if (vacuumSnapshot.localFrictionVelocityMetersPerSecond[cellIndex] != 0.0f ||
                    vacuumSnapshot.moistureInhibitedThresholdVelocityMetersPerSecond[cellIndex] != 0.0f ||
                    vacuumSnapshot.localSaltationMassFluxKilogramsPerMeterSecond[cellIndex] != 0.0f ||
                    vacuumSnapshot.aerodynamicDragLengthMeters[cellIndex] != 0.0f ||
                    vacuumSnapshot.sandAccumulationPotential[cellIndex] != 0.0f ||
                    vacuumSnapshot.deflationLagPotential[cellIndex] != 0.0f) {
                    calmAndVacuumStrictlyZero = false;
                }
            }

            if (currentTest.verbose) {
                std::printf("  [t1b-aeolian] u*H=%.3f u*A=%.3f utH=%.3f utA=%.3f qH=%.3e qA=%.3e ergA=%.3f ergH=%.3f "
                            "lagFe=%.3f lagA=%.3f uwQ=%.2e uwE=%.2e snQ=%.2e snE=%.2e calmVac=%d\n",
                            snapshotSingle.localFrictionVelocityMetersPerSecond[humidCell],
                            snapshotSingle.localFrictionVelocityMetersPerSecond[aridCell],
                            snapshotSingle.moistureInhibitedThresholdVelocityMetersPerSecond[humidCell],
                            snapshotSingle.moistureInhibitedThresholdVelocityMetersPerSecond[aridCell],
                            snapshotSingle.localSaltationMassFluxKilogramsPerMeterSecond[humidCell],
                            snapshotSingle.localSaltationMassFluxKilogramsPerMeterSecond[aridCell],
                            snapshotSingle.sandAccumulationPotential[aridCell],
                            snapshotSingle.sandAccumulationPotential[humidCell],
                            snapshotSingle.deflationLagPotential[ironLagCell],
                            snapshotSingle.deflationLagPotential[aridCell],
                            snapshotSingle.localSaltationMassFluxKilogramsPerMeterSecond[underwaterCell],
                            snapshotSingle.sandAccumulationPotential[underwaterCell],
                            snapshotSingle.localSaltationMassFluxKilogramsPerMeterSecond[snowCoveredCell],
                            snapshotSingle.sandAccumulationPotential[snowCoveredCell],
                            static_cast<int>(calmAndVacuumStrictlyZero));
            }
            requireSimulationCondition(
                failures,
                bitwiseParity && columns.elevationMeters == beforeColumns.elevationMeters &&
                    columns.basaltMassKilograms == beforeColumns.basaltMassKilograms &&
                    snapshotSingle.localFrictionVelocityMetersPerSecond[humidCell] ==
                        snapshotSingle.localFrictionVelocityMetersPerSecond[aridCell] &&
                    snapshotSingle.moistureInhibitedThresholdVelocityMetersPerSecond[humidCell] >
                        2.0f * snapshotSingle.moistureInhibitedThresholdVelocityMetersPerSecond[aridCell] &&
                    snapshotSingle.localSaltationMassFluxKilogramsPerMeterSecond[aridCell] > 0.0f &&
                    snapshotSingle.localSaltationMassFluxKilogramsPerMeterSecond[humidCell] <
                        0.25f * snapshotSingle.localSaltationMassFluxKilogramsPerMeterSecond[aridCell] &&
                    snapshotSingle.sandAccumulationPotential[aridCell] > 0.2f &&
                    snapshotSingle.sandAccumulationPotential[humidCell] == 0.0f &&
                    snapshotSingle.deflationLagPotential[ironLagCell] >
                        snapshotSingle.deflationLagPotential[aridCell] &&
                    snapshotSingle.localSaltationMassFluxKilogramsPerMeterSecond[underwaterCell] == 0.0f &&
                    snapshotSingle.sandAccumulationPotential[underwaterCell] == 0.0f &&
                    snapshotSingle.localSaltationMassFluxKilogramsPerMeterSecond[snowCoveredCell] == 0.0f &&
                    snapshotSingle.sandAccumulationPotential[snowCoveredCell] == 0.0f && calmAndVacuumStrictlyZero,
                "Fecan (1999) moisture inhibition suppresses humid saltation, underwater/snow cells yield exact 0.0 "
                "saltation and dune potential, iron lag elevates deflation potential, and calm/vacuum controls are "
                "exact zero with 1T == 4T parity");

            // Andreotti et al. (2002) / Claudin & Andreotti (2006) drag-length scaling: Mars > Earth > Venus.
            auto marsColumns = columns;
            marsColumns.parameters.surfaceGravityMetersPerSecondSquared = 3.72;
            marsColumns.atmosphere.surfacePressurePascals = 600.0;
            marsColumns.atmosphere.meanMolarMassKilogramsPerMole = 0.04401;
            std::fill(marsColumns.surfaceTemperatureKelvin.begin(), marsColumns.surfaceTemperatureKelvin.end(), 215.0);

            auto venusColumns = columns;
            venusColumns.parameters.surfaceGravityMetersPerSecondSquared = 8.87;
            venusColumns.atmosphere.surfacePressurePascals = 9.2e6;
            venusColumns.atmosphere.meanMolarMassKilogramsPerMole = 0.04345;
            std::fill(venusColumns.surfaceTemperatureKelvin.begin(), venusColumns.surfaceTemperatureKelvin.end(),
                      735.0);

            const auto marsSnapshot = columnAeolian::evaluateColumnAeolianTransport(
                marsColumns, columnHydrosphere::evaluatePlanetarySurfaceWindField(marsColumns), drainage);
            const auto venusSnapshot = columnAeolian::evaluateColumnAeolianTransport(
                venusColumns, columnHydrosphere::evaluatePlanetarySurfaceWindField(venusColumns), drainage);

            const double marsDragLength = static_cast<double>(marsSnapshot.aerodynamicDragLengthMeters[aridCell]);
            const double earthDragLength = static_cast<double>(snapshotSingle.aerodynamicDragLengthMeters[aridCell]);
            const double venusDragLength = static_cast<double>(venusSnapshot.aerodynamicDragLengthMeters[aridCell]);
            const double expectedMarsDragLength = columnAeolian::computeAerodynamicDragLengthMeters(
                columnAeolian::referenceSilicateGrainDensityKilogramsPerCubicMeter,
                columnAeolian::computeAtmosphericSurfaceDensityKilogramsPerCubicMeter(600.0, 0.04401, 215.0),
                columnAeolian::computeShaoLuOptimalGrainDiameterMeters(
                    columnAeolian::referenceSilicateGrainDensityKilogramsPerCubicMeter,
                    columnAeolian::computeAtmosphericSurfaceDensityKilogramsPerCubicMeter(600.0, 0.04401, 215.0),
                    3.72));

            requireSimulationCondition(
                failures,
                marsDragLength > 50.0 * earthDragLength && earthDragLength > 20.0 * venusDragLength &&
                    venusDragLength > 0.0 &&
                    std::abs(marsDragLength - expectedMarsDragLength) <= 1.0e-5 * expectedMarsDragLength,
                "Aerodynamic drag length L_drag = (rho_p / rho_a) * d_opt scales strictly monotonically with lower "
                "atmospheric density (Mars >> Earth >> Venus)");

            // 5. Subtropical desert convective-gust saltation at ~27 deg calm belt (warm daytime boundary layer > 292
            //    K) + cool-arid/frozen/humid/wet/vacuum controls.
            auto subtropicalColumns = columns;
            subtropicalColumns.parameters.uniformInsolationControl = false;
            std::uint32_t subtropicalCell = 0U;
            double bestSubtropicalLatitudeError = 1.0e9;
            for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
                subtropicalColumns.elevationMeters[cellIndex] = 200.0;
                subtropicalColumns.waterMassKilograms[cellIndex] = 0.0;
                subtropicalColumns.surfaceIceFraction[cellIndex] = 0.0;
                subtropicalColumns.surfaceTemperatureKelvin[cellIndex] = 312.0;
                subtropicalColumns.brittleDamage[cellIndex] = 0.5;
                const double absoluteLatitudeDegrees =
                    std::asin(std::clamp(std::abs(grid.cellDirections[cellIndex].coordinateY), 0.0, 1.0)) *
                    (180.0 / std::numbers::pi);
                const double error = std::abs(absoluteLatitudeDegrees - 27.0);
                if (error < bestSubtropicalLatitudeError) {
                    bestSubtropicalLatitudeError = error;
                    subtropicalCell = cellIndex;
                }
            }
            const auto subtropicalWind = columnHydrosphere::evaluatePlanetarySurfaceWindField(subtropicalColumns);
            columnHydrosphere::ColumnHydrologicDrainageSnapshot subtropicalDrainage{};
            subtropicalDrainage.grossPrecipitationMetersPerSecond.assign(
                cellCount, static_cast<float>(0.05 / chronology::secondsPerJulianYear));
            subtropicalDrainage.budykoAridityIndex.assign(cellCount, 5.0f);
            subtropicalDrainage.downhillFlowEast.assign(cellCount, 0.0f);
            subtropicalDrainage.downhillFlowNorth.assign(cellCount, 0.0f);
            subtropicalDrainage.equilibriumSnowIceFraction.assign(cellCount, 0.0f);
            subtropicalDrainage.equilibriumGlacierFraction.assign(cellCount, 0.0f);

            const auto warmAridSnapshot =
                columnAeolian::evaluateColumnAeolianTransport(subtropicalColumns, subtropicalWind, subtropicalDrainage);
            const auto warmAridMultiSnapshot = columnAeolian::evaluateColumnAeolianTransport(
                subtropicalColumns, subtropicalWind, subtropicalDrainage,
                static_cast<double>(chronology::planetGenerationEnd.epochSeconds), &parityQueue);

            auto coolAridColumns = subtropicalColumns;
            coolAridColumns.surfaceTemperatureKelvin[subtropicalCell] = 285.0;
            const auto coolAridSnapshot =
                columnAeolian::evaluateColumnAeolianTransport(coolAridColumns, subtropicalWind, subtropicalDrainage);

            auto frozenColumns = subtropicalColumns;
            frozenColumns.surfaceTemperatureKelvin[subtropicalCell] = 260.0;
            const auto frozenSnapshot =
                columnAeolian::evaluateColumnAeolianTransport(frozenColumns, subtropicalWind, subtropicalDrainage);

            auto humidSubtropicalDrainage = subtropicalDrainage;
            humidSubtropicalDrainage.budykoAridityIndex[subtropicalCell] = 0.5f;
            humidSubtropicalDrainage.grossPrecipitationMetersPerSecond[subtropicalCell] =
                static_cast<float>(1.5 / chronology::secondsPerJulianYear);
            const auto humidSubtropicalSnapshot = columnAeolian::evaluateColumnAeolianTransport(
                subtropicalColumns, subtropicalWind, humidSubtropicalDrainage);

            auto wetSubtropicalColumns = subtropicalColumns;
            wetSubtropicalColumns.elevationMeters[subtropicalCell] = -100.0;
            wetSubtropicalColumns.waterMassKilograms[subtropicalCell] =
                100.0 * grid.cellAreasSquareMeters[subtropicalCell] *
                planetColumns::referenceWaterDensityKilogramsPerCubicMeter;
            const auto wetSubtropicalSnapshot = columnAeolian::evaluateColumnAeolianTransport(
                wetSubtropicalColumns, subtropicalWind, subtropicalDrainage);

            auto vacuumSubtropicalColumns = subtropicalColumns;
            vacuumSubtropicalColumns.atmosphere.surfacePressurePascals = 0.0;
            const auto vacuumSubtropicalSnapshot = columnAeolian::evaluateColumnAeolianTransport(
                vacuumSubtropicalColumns, subtropicalWind, subtropicalDrainage);

            const float warmSubtropicalSand = warmAridSnapshot.sandAccumulationPotential[subtropicalCell];
            const float warmSubtropicalFlux =
                warmAridSnapshot.localSaltationMassFluxKilogramsPerMeterSecond[subtropicalCell];
            const float coolAridSubtropicalFlux =
                coolAridSnapshot.localSaltationMassFluxKilogramsPerMeterSecond[subtropicalCell];
            const float frozenSubtropicalFlux =
                frozenSnapshot.localSaltationMassFluxKilogramsPerMeterSecond[subtropicalCell];
            requireSimulationCondition(
                failures,
                warmSubtropicalFlux > 0.0f && warmSubtropicalSand > 0.15f &&
                    warmSubtropicalFlux > 2.0f * coolAridSubtropicalFlux &&
                    warmSubtropicalFlux > 2.0f * frozenSubtropicalFlux &&
                    humidSubtropicalSnapshot.sandAccumulationPotential[subtropicalCell] == 0.0f &&
                    wetSubtropicalSnapshot.localSaltationMassFluxKilogramsPerMeterSecond[subtropicalCell] == 0.0f &&
                    wetSubtropicalSnapshot.sandAccumulationPotential[subtropicalCell] == 0.0f &&
                    vacuumSubtropicalSnapshot.localSaltationMassFluxKilogramsPerMeterSecond[subtropicalCell] == 0.0f &&
                    vacuumSubtropicalSnapshot.sandAccumulationPotential[subtropicalCell] == 0.0f &&
                    warmAridSnapshot.sandAccumulationPotential == warmAridMultiSnapshot.sandAccumulationPotential,
                "Subtropical desert convective gust sustains sand accumulation through the 27 deg calm belt at warm "
                "312 K while vanishing on cool 285 K, frozen, humid, wet, and vacuum controls with 1T == 4T parity");
        }
    }
}

} // namespace

int runColumnAeolianAndEntryCoreTests() {
    int failures = 0;
    checkBolideAtmosphericEntryLaws(failures);
    checkSingleBolideEntryConservation(failures);
    checkAeolianTransportLawsAndConservation(failures);
    return failures;
}

int runColumnAeolianAndEntryIntegrationTests() {
    int failures = 0;

    // Coupled advancePlanetColumns Slice A2 integration: solid atmospheric planet vs airless vacuum control,
    // verifying atmospheric screening of mesoscale crater fluence, active aeolian crust transport, full balance
    // closure, and exact 1T == 4T bitwise parity.
    auto atmospherePlanet = buildSolidOneBarPlanet(2U, 2.5e6, true);
    auto vacuumPlanet = buildSolidOneBarPlanet(2U, 0.0, false);
    if (!atmospherePlanet || !vacuumPlanet) {
        requireSimulationCondition(failures, false, "Coupled Slice A2 integration planets initialize");
        return failures;
    }
    atmospherePlanet->parameters.enableBolideBombardment = true;
    vacuumPlanet->parameters.enableBolideBombardment = true;

    // Give both planets identical highland relief so aeolian crust transport is strongly observable, keeping stored
    // (crustInternalEnergyJoules <-> crustTemperatureKelvin, surfaceLiquidFraction) strictly enthalpy-consistent.
    const double cellArea = atmospherePlanet->grid->cellAreasSquareMeters[0U];
    const double highlandMass = 10'000.0 * 2700.0 * cellArea;
    const double highlandEnergy = highlandMass * planetColumns::crustSpecificEnthalpyJoulesPerKilogram(290.0, 1.0, 0.0);
    const auto addThermodynamicallyConsistentHighland = [&](planetColumns::PlanetColumns& planet) noexcept {
        planet.felsicMassKilograms[0U] += highlandMass;
        planet.crustInternalEnergyJoules[0U] += highlandEnergy;
        planetColumns::seedColumnStratigraphyFromBulkScalars(planet, 0U);
        const auto bulk = planetColumns::computeColumnCrustBulkProperties(planet, 0U);
        const double specificEnthalpy =
            bulk.totalMassKilograms > 0.0 ? (planet.crustInternalEnergyJoules[0U] / bulk.totalMassKilograms) : 0.0;
        const auto inverted = planetColumns::invertCrustSpecificEnthalpy(specificEnthalpy, bulk.felsicMassFraction,
                                                                         bulk.ironMassFraction);
        planet.crustTemperatureKelvin[0U] = inverted.temperatureKelvin;
        planet.surfaceLiquidFraction[0U] = inverted.liquidFraction;
        planetColumns::computeColumnIsostasy(planet);
    };
    addThermodynamicallyConsistentHighland(*atmospherePlanet);
    addThermodynamicallyConsistentHighland(*vacuumPlanet);

    const time::PhysicalInterval stepInterval{
        .beginSeconds = time::ExactSeconds{static_cast<std::int64_t>(100'000'000.0 * chronology::secondsPerJulianYear)},
        .durationSeconds =
            time::ExactSeconds{static_cast<std::int64_t>(5'000'000.0 * chronology::secondsPerJulianYear)},
    };
    core::WorkQueue workQueue(4U);
    const auto atmosphereSingle = planetEvolution::advancePlanetColumns(*atmospherePlanet, stepInterval, {});
    const auto atmosphereMulti =
        planetEvolution::advancePlanetColumns(*atmospherePlanet, stepInterval, {.workQueue = &workQueue});
    const auto vacuumSingle = planetEvolution::advancePlanetColumns(*vacuumPlanet, stepInterval, {});

    requireSimulationCondition(failures,
                               atmosphereSingle.has_value() && atmosphereMulti.has_value() && vacuumSingle.has_value(),
                               "Coupled 5 Myr Slice A2 atmospheric & vacuum planet steps succeed with exact balance");
    if (atmosphereSingle && atmosphereMulti && vacuumSingle) {
        const double atmosphereMeanFluence =
            atmosphereSingle->columns.impactCraters.cellImpactFluencePerSquareKilometer[0U];
        const double vacuumMeanFluence = vacuumSingle->columns.impactCraters.cellImpactFluencePerSquareKilometer[0U];
        requireSimulationCondition(
            failures,
            atmosphereSingle->aeolian.transportedCrustMassKilograms > 0.0 &&
                atmosphereSingle->aeolian.craterAbrasionDiffusivitySquareMetersPerSecond > 0.0 &&
                vacuumSingle->aeolian.transportedCrustMassKilograms == 0.0 &&
                atmosphereMeanFluence < 0.25 * vacuumMeanFluence,
            "25 bar atmosphere drives conservative aeolian transport and screens >75% of mesoscale crater fluence");
        requireSimulationCondition(
            failures,
            atmosphereSingle->columns.felsicMassKilograms == atmosphereMulti->columns.felsicMassKilograms &&
                atmosphereSingle->columns.basaltMassKilograms == atmosphereMulti->columns.basaltMassKilograms &&
                atmosphereSingle->columns.crustInternalEnergyJoules ==
                    atmosphereMulti->columns.crustInternalEnergyJoules &&
                atmosphereSingle->columns.bolideLedger.atmosphericHeatingEnergyJoules ==
                    atmosphereMulti->columns.bolideLedger.atmosphericHeatingEnergyJoules &&
                atmosphereSingle->columns.impactCraters.cellImpactDegradation ==
                    atmosphereMulti->columns.impactCraters.cellImpactDegradation,
            "Coupled Slice A2 advancePlanetColumns preserves exact 1T == 4T bitwise parity");
    }

    // Causal history ledger guard: on an ultra-dense 250 bar atmosphere where explicit macro bolides in a 25 kyr
    // bucket airburst or brake below 500 m/s without forming any crater, BolideEntry is recorded WITHOUT a spurious
    // 0-meter CraterFormation event.
    auto ultraDensePlanet = buildSolidOneBarPlanet(2U, 2.5e7, true);
    if (ultraDensePlanet) {
        ultraDensePlanet->parameters.enableBolideBombardment = true;
        const std::int64_t bucketSeconds = static_cast<std::int64_t>(crustalImpacts::bolideFluxTimeBucketSeconds);
        const std::int64_t scanStartSeconds =
            static_cast<std::int64_t>(1'000'000'000.0 * chronology::secondsPerJulianYear);
        time::PhysicalInterval brakedBucketWindow{
            .beginSeconds = time::ExactSeconds{scanStartSeconds},
            .durationSeconds = time::ExactSeconds{bucketSeconds},
        };
        bool foundBrakedOnlyBucket = false;
        const double escapeVelocity =
            std::sqrt(2.0 * ultraDensePlanet->parameters.surfaceGravityMetersPerSecondSquared *
                      ultraDensePlanet->parameters.referenceRadiusMeters);
        const auto targetAtZero =
            columnImpacts::sampleColumnImpactTargetProperties(*ultraDensePlanet, 0U, escapeVelocity);
        for (std::int64_t offset = 0; offset < 512; ++offset) {
            const time::PhysicalInterval probeWindow{
                .beginSeconds = time::ExactSeconds{scanStartSeconds + offset * bucketSeconds},
                .durationSeconds = time::ExactSeconds{bucketSeconds},
            };
            const auto probeEvents =
                columnImpacts::generateColumnBolideEventsInInterval(*ultraDensePlanet, probeWindow);
            if (probeEvents.empty()) {
                continue;
            }
            bool allNonCratering = true;
            for (const auto& event : probeEvents) {
                const auto probeResponse = crustalImpacts::computeBolideImpactResponse(event, targetAtZero);
                if (!probeResponse.airburstOccurred && probeResponse.finalRimDiameterMeters > 0.0) {
                    allNonCratering = false;
                    break;
                }
            }
            if (allNonCratering) {
                brakedBucketWindow = probeWindow;
                foundBrakedOnlyBucket = true;
                break;
            }
        }
        history::CausalHistoryLedger ledger{};
        ledger.beginCandidate();
        const auto denseStep = planetEvolution::advancePlanetColumns(
            *ultraDensePlanet, brakedBucketWindow,
            {.historyLedger = &ledger, .historyRunIdentifier = 1U, .historyPublishSequence = 1U});
        if (foundBrakedOnlyBucket && denseStep) {
            ledger.commitCandidate();
            std::size_t bolideEntryCount = 0U;
            std::size_t craterFormationCount = 0U;
            const auto& committedChannel = ledger.channel();
            for (std::size_t eventIndex = 0U; eventIndex < ledger.publishedEventCount(); ++eventIndex) {
                const auto& record = committedChannel[eventIndex];
                if (record.eventKind == history::HistoryEventKind::BolideEntry) {
                    ++bolideEntryCount;
                } else if (record.eventKind == history::HistoryEventKind::CraterFormation) {
                    ++craterFormationCount;
                }
            }
            const std::uint64_t actualCraters =
                denseStep->impacts.resolvedBasinCount + denseStep->impacts.subResolutionCraterCount;
            requireSimulationCondition(failures,
                                       denseStep->impacts.incomingBolideCount > 0U && actualCraters == 0U &&
                                           bolideEntryCount == 1U && craterFormationCount == 0U,
                                       "Dense-atmosphere airburst/braked bolide step records BolideEntry without "
                                       "spurious 0 m CraterFormation");
        } else {
            ledger.rollbackCandidate();
            requireSimulationCondition(failures, false, "Ultra-dense causal history step commits cleanly");
        }
    }
    return failures;
}

} // namespace derivean::simulation::test
