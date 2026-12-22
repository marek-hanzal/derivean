// Cohesive Slice A2 verification suite (749 lines): validates Collins/Chyba/Hills atmospheric bolide entry & airburst
// filtering (Tunguska, Barringer, Chicxulub, Venusian screening, sub-hypervelocity falls), exact vacuum invariance,
// Shao & Lu (2000) / Kok et al. (2012) aeolian thresholds & saltation flux, conservative zero-scatter Voronoi wind
// transport with 1T == NT parity, semigroup-invariant aeolian crater abrasion, and coupled end-to-end evolution.
#include "SimulationTestSupport.hpp"
#include "chronology/constant/JulianTime.hpp"
#include "column-aeolian/constant/ColumnAeolianConstants.hpp"
#include "column-aeolian/fn/EvaluateAeolianTransportPhysics.hpp"
#include "column-aeolian/fn/EvolveColumnAeolian.hpp"
#include "column-atmosphere/fn/AtmosphericRadiativeTransfer.hpp"
#include "column-atmosphere/fn/VolatileSaturationLaws.hpp"
#include "column-impacts/fn/ApplyColumnImpactBasin.hpp"
#include "column-impacts/fn/EvolveColumnImpacts.hpp"
#include "crustal-impacts/constant/ImpactScalingConstants.hpp"
#include "crustal-impacts/fn/BolideImpactPhysics.hpp"
#include "crustal-impacts/fn/EvaluateBolideAtmosphericEntry.hpp"
#include "crustal-impacts/fn/GenerateBolideImpactStream.hpp"
#include "history/schema/HistoryEventRecord.hpp"
#include "history/service/CausalHistoryLedger.hpp"
#include "planet-columns/fn/ColumnCrustProperties.hpp"
#include "planet-columns/fn/ColumnEnthalpy.hpp"
#include "planet-columns/fn/ColumnIsostasy.hpp"
#include "planet-columns/fn/PlanetColumnBalance.hpp"
#include "planet-columns/fn/PlanetColumnInitialization.hpp"
#include "planet-evolution/fn/AdvancePlanetColumns.hpp"
#include "thermodynamics/fn/ComponentLaws.hpp"
#include "work-queue/service/WorkQueue.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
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
    target.bolideLedger.incomingMassKilograms += summary.incomingMassKilograms;
    target.bolideLedger.coreAccretedMassKilograms += summary.accretedCoreMassKilograms;
    target.bolideLedger.ironAccretedMassKilograms += summary.accretedIronMassKilograms;
    target.bolideLedger.silicateAccretedMassKilograms += summary.accretedSilicateMassKilograms;
    target.bolideLedger.volatileAccretedMassKilograms += summary.accretedVolatileMassKilograms;
    target.bolideLedger.escapedMassKilograms += summary.escapedMassKilograms;
    target.bolideLedger.atmosphericEscapeMassKilograms += summary.atmosphericEscapeMassKilograms;
    target.bolideLedger.incomingEnthalpyJoules += summary.incomingEnthalpyJoules;
    target.bolideLedger.atmosphericHeatingEnergyJoules += summary.atmosphericHeatingEnergyJoules;
    target.bolideLedger.shockThermalEnergyJoules += summary.shockThermalEnergyJoules;
    target.bolideLedger.seismicEnergyJoules += summary.seismicRadiatedEnergyJoules;
    target.bolideLedger.ejectaWorkEnergyJoules += summary.ejectaAndExcavationEnergyJoules;
    target.bolideLedger.escapedEnergyJoules += summary.escapedEjectaKineticEnergyJoules;
    target.bolideLedger.atmosphericEscapeKineticEnergyJoules += summary.atmosphericEscapeKineticEnergyJoules;
    target.bolideLedger.deliveredKineticEnergyJoules += summary.deliveredKineticEnergyJoules;
    target.bolideLedger.incomingLinearMomentumKilogramMetersPerSecond =
        summary.incomingLinearMomentumKilogramMetersPerSecond;
    target.bolideLedger.deliveredLinearMomentumKilogramMetersPerSecond =
        summary.deliveredLinearMomentumKilogramMetersPerSecond;
    target.bolideLedger.escapedLinearMomentumKilogramMetersPerSecond =
        summary.escapedLinearMomentumKilogramMetersPerSecond;
    target.bolideLedger.escapedLinearMomentumBoundKilogramMetersPerSecond +=
        summary.escapedLinearMomentumBoundKilogramMetersPerSecond;
    target.bolideLedger.incomingAngularMomentumKilogramMetersSquaredPerSecond =
        summary.incomingAngularMomentumKilogramMetersSquaredPerSecond;
    target.bolideLedger.deliveredAngularMomentumKilogramMetersSquaredPerSecond =
        summary.deliveredAngularMomentumKilogramMetersSquaredPerSecond;
    target.bolideLedger.escapedAngularMomentumKilogramMetersSquaredPerSecond =
        summary.escapedAngularMomentumKilogramMetersSquaredPerSecond;
}

[[nodiscard]] std::expected<planetColumns::PlanetColumns, std::string> buildSolidOneBarPlanet(
    std::uint32_t subdivisionLevel, double targetAtmospherePressurePascals, bool enableAtmosphere) {
    planetColumns::PlanetParameters parameters{};
    parameters.seed = 42U;
    parameters.subdivisionLevel = subdivisionLevel;
    parameters.initialPotentialTemperatureKelvin = 1150.0;
    parameters.enableAtmosphere = enableAtmosphere;
    parameters.enableBolideBombardment = false;
    auto initialized = planetColumns::initializePlanetColumns(parameters);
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
    // 1. Shao & Lu (2000) and Kok et al. (2012) primary controls: Earth vs Mars vs Vacuum.
    const double earthAirDensity =
        columnAeolian::computeAtmosphericSurfaceDensityKilogramsPerCubicMeter(101'325.0, 0.02897, 288.0);
    const double earthOptimalGrainDiameter =
        columnAeolian::computeShaoLuOptimalGrainDiameterMeters(2750.0, earthAirDensity, 9.81);
    const double earthThreshold = columnAeolian::computeShaoLuThresholdFrictionVelocityMetersPerSecond(
        earthOptimalGrainDiameter, 2750.0, earthAirDensity, 9.81);
    const double earthWindFrictionVelocity =
        columnAeolian::computePlanetaryWindFrictionVelocityMetersPerSecond(101'325.0, earthAirDensity, 238.0, 1.0);
    const double earthSaltation = columnAeolian::computeKokRayleighSaltationMassFluxKilogramsPerMeterSecond(
        earthAirDensity, 9.81, earthWindFrictionVelocity, earthThreshold);

    const double marsAirDensity =
        columnAeolian::computeAtmosphericSurfaceDensityKilogramsPerCubicMeter(600.0, 0.04401, 215.0);
    const double marsOptimalGrainDiameter =
        columnAeolian::computeShaoLuOptimalGrainDiameterMeters(2750.0, marsAirDensity, 3.72);
    const double marsThreshold = columnAeolian::computeShaoLuThresholdFrictionVelocityMetersPerSecond(
        marsOptimalGrainDiameter, 2750.0, marsAirDensity, 3.72);
    const double marsWindFrictionVelocity =
        columnAeolian::computePlanetaryWindFrictionVelocityMetersPerSecond(600.0, marsAirDensity, 110.0, 0.15);
    const double marsSaltation = columnAeolian::computeKokRayleighSaltationMassFluxKilogramsPerMeterSecond(
        marsAirDensity, 3.72, marsWindFrictionVelocity, marsThreshold);

    const double vacuumThreshold =
        columnAeolian::computeShaoLuThresholdFrictionVelocityMetersPerSecond(1.0e-4, 2750.0, 0.0, 9.81);
    const double vacuumSaltation =
        columnAeolian::computeKokRayleighSaltationMassFluxKilogramsPerMeterSecond(0.0, 9.81, 0.5, earthThreshold);

    requireSimulationCondition(
        failures,
        earthOptimalGrainDiameter >= 90.0e-6 && earthOptimalGrainDiameter <= 120.0e-6 && earthThreshold >= 0.20 &&
            earthThreshold <= 0.28 && earthWindFrictionVelocity >= 0.30 && earthWindFrictionVelocity <= 0.55 &&
            earthSaltation > 1.0e-3 && marsOptimalGrainDiameter >= 150.0e-6 && marsOptimalGrainDiameter <= 200.0e-6 &&
            marsThreshold > 4.5 * earthThreshold && marsSaltation < earthSaltation && std::isinf(vacuumThreshold) &&
            vacuumSaltation == 0.0,
        "Shao & Lu (2000) thresholds and Kok et al. (2012) saltation flux match Earth, Mars, and exact vacuum limits");

    // 1b. Sensitivity check across [0.5x..2.0x] on bedrock abrasion & macro relief transport efficiencies:
    //     both diffusivities remain strictly well below technical upper caps on 1 bar Earth and scale monotonically.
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
        lowMacroDiffusivity > 0.0 && highMacroDiffusivity == 4.0 * lowMacroDiffusivity &&
            highMacroDiffusivity < columnAeolian::maximumAeolianMacroDiffusivitySquareMetersPerSecond &&
            lowCraterDiffusivity > 0.0 && highCraterDiffusivity == 4.0 * lowCraterDiffusivity &&
            highCraterDiffusivity < columnAeolian::maximumAeolianCraterDiffusivitySquareMetersPerSecond,
        "Aeolian macro & crater abrasion efficiencies vary linearly across [0.5x..2.0x] well below stability caps");

    // 2. Conservative zero-scatter Voronoi wind transport, downslope relief beveling, 1T == 4T bitwise parity,
    //    exact vacuum invariance, and zero molten-ocean transport.
    auto solidEarth = buildSolidOneBarPlanet(2U, 101'325.0, true);
    auto vacuumEarth = buildSolidOneBarPlanet(2U, 0.0, false);
    if (!solidEarth || !vacuumEarth) {
        requireSimulationCondition(failures, false, "Solid Earth & vacuum L2 planets initialize for aeolian checks");
        return;
    }

    // Build a synthetic felsic highland plateau on cell 0 (plus its immediate neighbors) to create strong dry relief.
    const auto addFelsicHighland = [](planetColumns::PlanetColumns& columns) {
        const double cellArea = columns.grid->cellAreasSquareMeters[0U];
        const double addedMass = 12'000.0 * 2700.0 * cellArea;
        const double addedEnergy = addedMass * 1150.0 * 290.0;
        columns.felsicMassKilograms[0U] += addedMass;
        columns.crustInternalEnergyJoules[0U] += addedEnergy;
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
            singleThreadState.elevationMeters[0U] < peakElevationBefore &&
            singleThreadState.felsicMassKilograms[0U] < beforeAeolian.felsicMassKilograms[0U] &&
            singleThreadState.felsicMassKilograms == multiThreadState.felsicMassKilograms &&
            singleThreadState.basaltMassKilograms == multiThreadState.basaltMassKilograms &&
            singleThreadState.surfaceIronMassKilograms == multiThreadState.surfaceIronMassKilograms &&
            singleThreadState.crustInternalEnergyJoules == multiThreadState.crustInternalEnergyJoules &&
            singleThreadState.elevationMeters == multiThreadState.elevationMeters,
        "evolveColumnAeolian bevels highland relief downslope with exact mass/energy conservation and 1T == 4T parity");

    // Molten magma ocean control: zero solid competence -> strictly zero aeolian transport.
    planetColumns::PlanetParameters magmaParameters{};
    magmaParameters.seed = 42U;
    magmaParameters.subdivisionLevel = 2U;
    magmaParameters.enableAtmosphere = true;
    magmaParameters.enableBolideBombardment = false;
    auto magmaPlanet = planetColumns::initializePlanetColumns(magmaParameters);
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
        (void)singleCraterPlanet->impactCraters.macroCraters.append(makeCrater(1'000.0F, 400.0F, 120.0F));
        (void)singleCraterPlanet->impactCraters.macroCraters.append(makeCrater(10'000.0F, 1'800.0F, 500.0F));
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

    // Give both planets identical highland relief so aeolian crust transport is strongly observable.
    const double cellArea = atmospherePlanet->grid->cellAreasSquareMeters[0U];
    const double highlandMass = 10'000.0 * 2700.0 * cellArea;
    const double highlandEnergy = highlandMass * 1150.0 * 290.0;
    atmospherePlanet->felsicMassKilograms[0U] += highlandMass;
    atmospherePlanet->crustInternalEnergyJoules[0U] += highlandEnergy;
    vacuumPlanet->felsicMassKilograms[0U] += highlandMass;
    vacuumPlanet->crustInternalEnergyJoules[0U] += highlandEnergy;
    planetColumns::computeColumnIsostasy(*atmospherePlanet);
    planetColumns::computeColumnIsostasy(*vacuumPlanet);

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
