// Cohesive deep-time column-impacts regression suite (~1438 lines): verifies gravity-consistent crater volume
// conservation, molten-vs-solid metallic iron constituent conservation, kinetic-energy/momentum/escaped-mass closure,
// magma-ocean Step 0 phase transition coupling, Nyquist center/edge/vertex basin excavation, O'Neill plate cracking
// timestamps and fracture history emission, smooth shock-skin continuity, >120 deg 1T==4T RK2 rigid-rotation advection,
// dt-independent physical resurfacing, strict malformed catalog & zero-capacity rejection, and Stage 1/2 eviction.
#include "SimulationTestSupport.hpp"

#include "chronology/constant/JulianTime.hpp"
#include "column-flexure/fn/EvolveColumnFlexure.hpp"
#include "column-impacts/fn/ApplyColumnImpactBasin.hpp"
#include "column-impacts/fn/EvolveColumnImpacts.hpp"
#include "column-impacts/fn/EvolveMacroCraterCatalog.hpp"
#include "column-thermal/fn/EvolveColumnThermal.hpp"
#include "crustal-impacts/fn/GenerateBolideImpactStream.hpp"
#include "crustal-impacts/fn/MaterialCoordinateMapping.hpp"
#include "history/schema/HistoryEventRecord.hpp"
#include "history/service/CausalHistoryLedger.hpp"
#include "planet-columns/constant/PlanetColumnConstants.hpp"
#include "planet-columns/fn/ColumnEnthalpy.hpp"
#include "planet-columns/fn/ColumnIsostasy.hpp"
#include "planet-columns/fn/PlanetColumnBalance.hpp"
#include "planet-columns/fn/PlanetColumnInitialization.hpp"
#include "planet-evolution/fn/AdvancePlanetColumns.hpp"
#include "thermodynamics/constant/CrustalMaterialEquationsOfState.hpp"
#include "thermodynamics/fn/ComponentLaws.hpp"
#include "vector/fn/Vector3DoubleOperations.hpp"
#include "work-queue/service/WorkQueue.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <cstring>
#include <numbers>
#include <vector>

namespace derivean::simulation::test {
namespace {

void configureColdSolidPlanetColumns(planetColumns::PlanetColumns& columns, double felsicThicknessMeters,
                                     double basaltThicknessMeters, double surfaceTemperatureKelvin,
                                     double lithosphereThicknessMeters, double crustAgeMillionsOfYears = 200.0) {
    const auto& grid = *columns.grid;
    const std::uint32_t count = columns.columnCount();
    const double mantleSpecificHeat = planetColumns::mantleSpecificHeatCapacityJoulesPerKilogramKelvin;
    for (std::uint32_t index = 0U; index < count; ++index) {
        const double area = grid.cellAreasSquareMeters[index];
        const double basaltMass =
            basaltThicknessMeters * area * planetColumns::referenceBasaltDensityKilogramsPerCubicMeter;
        const double felsicMass =
            felsicThicknessMeters * area * planetColumns::referenceFelsicDensityKilogramsPerCubicMeter;
        const double totalCrustMass = basaltMass + felsicMass;
        const double felsicFraction = totalCrustMass > 0.0 ? (felsicMass / totalCrustMass) : 0.0;
        const double crustBulkTemperatureKelvin = surfaceTemperatureKelvin + 250.0;

        columns.basaltMassKilograms[index] = basaltMass;
        columns.felsicMassKilograms[index] = felsicMass;
        columns.surfaceIronMassKilograms[index] = 0.0;
        columns.relaxedCrustalMassPerAreaKilogramsPerSquareMeter[index] = totalCrustMass / area;
        columns.crustTemperatureKelvin[index] = crustBulkTemperatureKelvin;
        columns.crustInternalEnergyJoules[index] =
            totalCrustMass *
            planetColumns::crustSpecificEnthalpyJoulesPerKilogram(crustBulkTemperatureKelvin, felsicFraction);
        columns.surfaceTemperatureKelvin[index] = surfaceTemperatureKelvin;
        columns.surfaceLiquidFraction[index] = 0.0;
        columns.solidificationTimeSeconds[index] = 0.0;
        columns.lithosphereThicknessMeters[index] = lithosphereThicknessMeters;
        columns.crustAgeSeconds[index] = crustAgeMillionsOfYears * 1.0e6 * chronology::secondsPerJulianYear;
        columns.mantleTemperatureKelvin[index] = 1600.0;
        columns.mantleInternalEnergyJoules[index] = columns.mantleMassKilograms[index] * mantleSpecificHeat * 1600.0;
        columns.brittleDamage[index] = 0.0;
    }
    std::fill(columns.edgeDamage.begin(), columns.edgeDamage.end(), 0.0);
    std::fill(columns.edgeFractureTimeSeconds.begin(), columns.edgeFractureTimeSeconds.end(), -1.0);
    columnImpacts::initializeColumnImpactCatalog(columns);
    planetColumns::computeColumnIsostasy(columns);
}

void commitSummaryLedgers(planetColumns::PlanetColumns& columns,
                          const columnImpacts::ColumnImpactStepSummary& summary) noexcept {
    columns.bolideLedger.incomingMassKilograms += summary.incomingMassKilograms;
    columns.bolideLedger.coreAccretedMassKilograms += summary.accretedCoreMassKilograms;
    columns.bolideLedger.ironAccretedMassKilograms += summary.accretedIronMassKilograms;
    columns.bolideLedger.silicateAccretedMassKilograms += summary.accretedSilicateMassKilograms;
    columns.bolideLedger.escapedMassKilograms += summary.escapedMassKilograms;
    columns.bolideLedger.incomingEnthalpyJoules += summary.incomingEnthalpyJoules;
    columns.bolideLedger.shockThermalEnergyJoules += summary.shockThermalEnergyJoules;
    columns.bolideLedger.seismicEnergyJoules += summary.seismicRadiatedEnergyJoules;
    columns.bolideLedger.ejectaWorkEnergyJoules += summary.ejectaAndExcavationEnergyJoules;
    columns.bolideLedger.escapedEnergyJoules += summary.escapedEjectaKineticEnergyJoules;
    columns.bolideLedger.deliveredKineticEnergyJoules += summary.deliveredKineticEnergyJoules;
    columns.bolideLedger.incomingLinearMomentumKilogramMetersPerSecond =
        core::addVectors(columns.bolideLedger.incomingLinearMomentumKilogramMetersPerSecond,
                         summary.incomingLinearMomentumKilogramMetersPerSecond);
    columns.bolideLedger.deliveredLinearMomentumKilogramMetersPerSecond =
        core::addVectors(columns.bolideLedger.deliveredLinearMomentumKilogramMetersPerSecond,
                         summary.deliveredLinearMomentumKilogramMetersPerSecond);
    columns.bolideLedger.escapedLinearMomentumKilogramMetersPerSecond =
        core::addVectors(columns.bolideLedger.escapedLinearMomentumKilogramMetersPerSecond,
                         summary.escapedLinearMomentumKilogramMetersPerSecond);
    columns.bolideLedger.escapedLinearMomentumBoundKilogramMetersPerSecond +=
        summary.escapedLinearMomentumBoundKilogramMetersPerSecond;
    columns.bolideLedger.incomingAngularMomentumKilogramMetersSquaredPerSecond =
        core::addVectors(columns.bolideLedger.incomingAngularMomentumKilogramMetersSquaredPerSecond,
                         summary.incomingAngularMomentumKilogramMetersSquaredPerSecond);
    columns.bolideLedger.deliveredAngularMomentumKilogramMetersSquaredPerSecond =
        core::addVectors(columns.bolideLedger.deliveredAngularMomentumKilogramMetersSquaredPerSecond,
                         summary.deliveredAngularMomentumKilogramMetersSquaredPerSecond);
    columns.bolideLedger.escapedAngularMomentumKilogramMetersSquaredPerSecond =
        core::addVectors(columns.bolideLedger.escapedAngularMomentumKilogramMetersSquaredPerSecond,
                         summary.escapedAngularMomentumKilogramMetersSquaredPerSecond);
}

[[nodiscard]] core::Vector3Double rotateVectorRodrigues(const core::Vector3Double& vector,
                                                        const core::Vector3Double& unitAxis,
                                                        double angleRadians) noexcept {
    const double cosineAngle = std::cos(angleRadians);
    const double sineAngle = std::sin(angleRadians);
    const double axisDot = core::computeDotProduct(unitAxis, vector);
    const core::Vector3Double cross = core::computeCrossProduct(unitAxis, vector);
    return core::normalizeVector(
        core::addVectors(core::addVectors(core::scaleVector(vector, cosineAngle), core::scaleVector(cross, sineAngle)),
                         core::scaleVector(unitAxis, axisDot * (1.0 - cosineAngle))));
}

void checkExactVolumeConservingCraterScalingAcrossRegimes(int& failures) {
    constexpr std::array<double, 3U> testGravities{9.81, 9.7356, 3.71};
    constexpr std::array<double, 8U> testDiametersMeters{500.0,    3'200.0,  5'000.0,   30'000.0,
                                                         80'000.0, 90'300.0, 120'000.0, 250'000.0};
    for (const double gravity : testGravities) {
        for (const double diameterMeters : testDiametersMeters) {
            const auto dimensions = crustalImpacts::computeVolumeConservingCraterDimensions(diameterMeters, gravity);
            const crustalImpacts::ImpactCraterRecord record{
                .rimRadiusMeters = static_cast<float>(dimensions.rimRadiusMeters),
                .excavationDepthMeters = static_cast<float>(dimensions.excavationDepthMeters),
                .rimHeightMeters = static_cast<float>(dimensions.rimHeightMeters),
                .centralUpliftHeightMeters = static_cast<float>(dimensions.centralUpliftHeightMeters),
                .complexityBlend = static_cast<float>(dimensions.complexityBlend),
                .impactAngleRadians = static_cast<float>(0.25 * std::numbers::pi),
            };
            const double signedVolume = crustalImpacts::computeCraterSignedVolumeCubicMeters(record, gravity);
            const double positiveVolume = crustalImpacts::computeCraterPositiveRimVolumeCubicMeters(record, gravity);
            requireSimulationCondition(failures, positiveVolume > 0.0,
                                       "Crater positive rim volume is strictly positive across planetary gravities");
            requireSimulationNear(failures, "Gravity-consistent volume-conserving crater net signed volume",
                                  signedVolume, 0.0, 1.0e-5 * positiveVolume, "m^3");
        }
    }
}

void checkMagmaOceanAndSolidIronConstituentConservation(int& failures) {
    planetColumns::PlanetParameters parameters{};
    parameters.seed = 42U;
    parameters.subdivisionLevel = 3U;
    parameters.mixingAmplitude = 0.0;
    parameters.uniformInsolationControl = true;
    auto state = planetColumns::initializePlanetColumns(parameters);
    requireSimulationCondition(failures, state.has_value(), "L3 magma ocean initializes for bolide accretion test");
    if (!state) {
        return;
    }

    const auto species = crustalImpacts::resolveBolideSpeciesCatalog(thermodynamics::defaultComponentLaws());
    const double radiusMeters = state->parameters.referenceRadiusMeters;
    const double gravity = state->parameters.surfaceGravityMetersPerSecondSquared;
    const double escapeSpeed = std::sqrt(2.0 * gravity * radiusMeters);
    const double cellSpacing =
        radiusMeters * std::sqrt((4.0 * std::numbers::pi) / static_cast<double>(state->columnCount()));

    const auto before = *state;
    const double coreMassBefore = state->core.massKilograms;
    const double basaltMassBefore = planetColumns::computePlanetColumnBalance(*state).basaltMassKilograms;

    columnImpacts::ColumnImpactApplicationWorkspace workspace{};
    columnImpacts::ColumnImpactStepSummary summary{};

    // 1. Metallic iron bolide hitting molten magma ocean sinks into core reservoir.
    constexpr double ironDiameterMeters = 12'000.0;
    const double ironMass =
        species.metallicIronDensityKilogramsPerCubicMeter * (std::numbers::pi / 6.0) * std::pow(ironDiameterMeters, 3);
    const crustalImpacts::PhysicalBolideImpactEvent ironBolide{
        .impactTimeSeconds = 1000.0,
        .impactDirectionUnit = state->grid->cellDirections[0U],
        .projectileMassKilograms = ironMass,
        .projectileDensityKilogramsPerCubicMeter = species.metallicIronDensityKilogramsPerCubicMeter,
        .projectileSpeciesKey = species.metallicIronSpeciesKey,
        .impactSpeedMetersPerSecond = 17'000.0,
        .impactAngleRadians = 0.25 * std::numbers::pi,
        .impactAzimuthRadians = 0.0,
        .kineticEnergyJoules = 0.5 * ironMass * 17'000.0 * 17'000.0,
    };
    requireSimulationCondition(failures,
                               columnImpacts::applyBolideImpactToColumns(*state, ironBolide, species, escapeSpeed,
                                                                         cellSpacing, workspace, summary)
                                   .has_value(),
                               "Molten iron bolide application succeeds");

    // 2. Silicate chondritic bolide hitting molten magma ocean accretes into molten basalt crust.
    constexpr double silicateDiameterMeters = 10'000.0;
    const double silicateMass = species.silicateChondriticDensityKilogramsPerCubicMeter * (std::numbers::pi / 6.0) *
                                std::pow(silicateDiameterMeters, 3);
    const crustalImpacts::PhysicalBolideImpactEvent silicateBolide{
        .impactTimeSeconds = 2000.0,
        .impactDirectionUnit = state->grid->cellDirections[1U],
        .projectileMassKilograms = silicateMass,
        .projectileDensityKilogramsPerCubicMeter = species.silicateChondriticDensityKilogramsPerCubicMeter,
        .projectileSpeciesKey = species.silicateChondriticSpeciesKey,
        .impactSpeedMetersPerSecond = 18'000.0,
        .impactAngleRadians = 0.25 * std::numbers::pi,
        .impactAzimuthRadians = 1.0,
        .kineticEnergyJoules = 0.5 * silicateMass * 18'000.0 * 18'000.0,
    };
    requireSimulationCondition(failures,
                               columnImpacts::applyBolideImpactToColumns(*state, silicateBolide, species, escapeSpeed,
                                                                         cellSpacing, workspace, summary)
                                   .has_value(),
                               "Molten silicate bolide application succeeds");
    commitSummaryLedgers(*state, summary);

    requireSimulationCondition(failures, summary.moltenTargetImpactCount == 2U && summary.solidCrustImpactCount == 0U,
                               "Molten magma ocean classifies impacts as fluid splashes");
    requireSimulationCondition(failures, state->impactCraters.macroCraters.empty(),
                               "Molten magma ocean retains zero solid crater cavities");
    requireSimulationCondition(
        failures,
        state->core.massKilograms > coreMassBefore &&
            planetColumns::computePlanetColumnBalance(*state).basaltMassKilograms > basaltMassBefore &&
            core::computeVectorLength(summary.deliveredLinearMomentumKilogramMetersPerSecond) > 0.0 &&
            core::computeVectorLength(summary.deliveredAngularMomentumKilogramMetersSquaredPerSecond) > 0.0,
        "Metallic iron accretes into core, silicate into crust, and momentum ledgers populate");
    requireSimulationCondition(failures, planetColumns::verifyPlanetColumnStep(before, *state).has_value(),
                               "Magma-ocean bolide accretion satisfies exact constituent mass & energy closure");

    // 3. Solid-crust metallic iron bolide accretes into surfaceIronMassKilograms (zero iron->basalt transmutation).
    auto solidState = planetColumns::initializePlanetColumns(parameters);
    requireSimulationCondition(failures, solidState.has_value(), "L3 initializes for solid-crust iron bolide check");
    if (solidState) {
        configureColdSolidPlanetColumns(*solidState, 20'000.0, 7'000.0, 280.0, 80'000.0);
        const auto solidBefore = *solidState;
        const auto balanceBefore = planetColumns::computePlanetColumnBalance(solidBefore);
        columnImpacts::ColumnImpactStepSummary solidIronSummary{};
        requireSimulationCondition(failures,
                                   columnImpacts::applyBolideImpactToColumns(*solidState, ironBolide, species,
                                                                             escapeSpeed, cellSpacing, workspace,
                                                                             solidIronSummary)
                                       .has_value(),
                                   "Solid-crust iron bolide application succeeds");
        commitSummaryLedgers(*solidState, solidIronSummary);
        const auto balanceAfter = planetColumns::computePlanetColumnBalance(*solidState);

        requireSimulationCondition(
            failures,
            solidIronSummary.solidCrustImpactCount == 1U && solidIronSummary.accretedIronMassKilograms > 0.0 &&
                solidIronSummary.accretedSilicateMassKilograms == 0.0 &&
                balanceAfter.surfaceIronMassKilograms == solidIronSummary.accretedIronMassKilograms &&
                std::abs(balanceAfter.basaltMassKilograms - balanceBefore.basaltMassKilograms) == 0.0,
            "Solid-crust metallic iron bolide preserves iron constituent in surfaceIronMassKilograms without basalt "
            "transmutation");
        const double expectedIronEnthalpy = solidIronSummary.accretedIronMassKilograms *
                                            species.metallicIronSpecificHeatJoulesPerKilogramKelvin *
                                            columnImpacts::incomingBolideEquilibriumTemperatureKelvin;
        requireSimulationNear(failures, "Metallic iron projectile incoming enthalpy uses iron EOS c_p",
                              solidIronSummary.incomingEnthalpyJoules, expectedIronEnthalpy,
                              1.0e-12 * expectedIronEnthalpy, "J");
        requireSimulationCondition(failures,
                                   planetColumns::verifyPlanetColumnStep(solidBefore, *solidState).has_value(),
                                   "Solid-crust metallic iron impact passes full constituent & KE partition balance");
    }

    // 4. Verify exact rejection of mass, thermal, KE partition, and malformed catalog tampering.
    auto badSilicateLedger = *state;
    badSilicateLedger.bolideLedger.silicateAccretedMassKilograms += 1.0e18;
    requireSimulationCondition(failures, !planetColumns::verifyPlanetColumnStep(before, badSilicateLedger).has_value(),
                               "Verifier rejects unbudgeted bolide silicate mass ledger");
    auto badThermalLedger = *state;
    badThermalLedger.bolideLedger.incomingEnthalpyJoules += 1.0e24;
    requireSimulationCondition(failures, !planetColumns::verifyPlanetColumnStep(before, badThermalLedger).has_value(),
                               "Verifier rejects unbudgeted bolide incoming enthalpy ledger");
    auto badPartitionLedger = *state;
    badPartitionLedger.bolideLedger.seismicEnergyJoules += 1.0e24;
    requireSimulationCondition(failures, !planetColumns::verifyPlanetColumnStep(before, badPartitionLedger).has_value(),
                               "Verifier rejects unbalanced bolide kinetic-energy partition ledger");

    auto malformedCatalogState = *state;
    malformedCatalogState.impactCraters.cellImpactFluencePerSquareKilometer.clear();
    const time::PhysicalInterval oneMillionYears{
        .beginSeconds = time::ExactSeconds{0},
        .durationSeconds = time::ExactSeconds{static_cast<std::int64_t>(1.0e6 * chronology::secondsPerJulianYear)},
    };
    requireSimulationCondition(
        failures, !columnImpacts::evolveColumnImpacts(malformedCatalogState, oneMillionYears).has_value(),
        "evolveColumnImpacts atomically rejects malformed ImpactCraterCatalog without silent reinitialization");
    requireSimulationCondition(failures, !planetColumns::validatePlanetColumnsState(malformedCatalogState).has_value(),
                               "validatePlanetColumnsState rejects malformed ImpactCraterCatalog arrays");
}

void checkResolvedBasinCenterEdgeVertexAndNoVanishingCraters(int& failures) {
    planetColumns::PlanetParameters parameters{};
    parameters.seed = 42U;
    parameters.subdivisionLevel = 6U; // cell spacing ~112 km -> Nyquist 2*h ~224 km
    parameters.mixingAmplitude = 0.0;
    parameters.uniformInsolationControl = true;
    auto baseState = planetColumns::initializePlanetColumns(parameters);
    requireSimulationCondition(failures, baseState.has_value(),
                               "L6 initializes for Nyquist resolved impact basin test");
    if (!baseState) {
        return;
    }

    configureColdSolidPlanetColumns(*baseState, 30'000.0, 7'000.0, 280.0, 120'000.0);
    std::fill(baseState->cratonicKeelThicknessMeters.begin(), baseState->cratonicKeelThicknessMeters.end(), 120'000.0);
    planetColumns::computeColumnIsostasy(*baseState);

    const auto species = crustalImpacts::resolveBolideSpeciesCatalog(thermodynamics::defaultComponentLaws());
    const double radiusMeters = baseState->parameters.referenceRadiusMeters;
    const double gravity = baseState->parameters.surfaceGravityMetersPerSecondSquared;
    const double escapeSpeed = std::sqrt(2.0 * gravity * radiusMeters);
    const double cellSpacing =
        radiusMeters * std::sqrt((4.0 * std::numbers::pi) / static_cast<double>(baseState->columnCount()));

    const auto& grid = *baseState->grid;
    const std::uint32_t targetCell = 0U;
    const std::uint32_t neighborCell = grid.cellNeighborIndices[targetCell][0U];
    const core::Vector3Double cellCenterDirection = grid.cellDirections[targetCell];
    const core::Vector3Double edgeMidpointDirection =
        core::normalizeVector(core::addVectors(grid.cellDirections[targetCell], grid.cellDirections[neighborCell]));
    const core::Vector3Double vertexDirection = grid.cellPolygonCornerDirections[targetCell][0U];

    // L = 24 km silicate impactor at 20 km/s -> D_final ~260 km >= 2 * 112 km (Nyquist-resolved on L6).
    constexpr double basinImpactorDiameterMeters = 24'000.0;
    const double basinMass = species.silicateChondriticDensityKilogramsPerCubicMeter * (std::numbers::pi / 6.0) *
                             std::pow(basinImpactorDiameterMeters, 3);
    const std::array<core::Vector3Double, 3U> strikeLocations{cellCenterDirection, edgeMidpointDirection,
                                                              vertexDirection};

    for (std::size_t siteIndex = 0U; siteIndex < strikeLocations.size(); ++siteIndex) {
        auto state = *baseState;
        const auto before = state;
        const auto beforeBalance = planetColumns::computePlanetColumnBalance(before);
        const crustalImpacts::PhysicalBolideImpactEvent basinBolide{
            .impactTimeSeconds = 1.0e14,
            .impactDirectionUnit = strikeLocations[siteIndex],
            .projectileMassKilograms = basinMass,
            .projectileDensityKilogramsPerCubicMeter = species.silicateChondriticDensityKilogramsPerCubicMeter,
            .projectileSpeciesKey = species.silicateChondriticSpeciesKey,
            .impactSpeedMetersPerSecond = 20'000.0,
            .impactAngleRadians = 0.35 * std::numbers::pi,
            .impactAzimuthRadians = 0.5,
            .kineticEnergyJoules = 0.5 * basinMass * 20'000.0 * 20'000.0,
        };
        columnImpacts::ColumnImpactApplicationWorkspace workspace{};
        columnImpacts::ColumnImpactStepSummary summary{};
        requireSimulationCondition(failures,
                                   columnImpacts::applyBolideImpactToColumns(state, basinBolide, species, escapeSpeed,
                                                                             cellSpacing, workspace, summary)
                                       .has_value(),
                                   "Resolved basin bolide application succeeds");
        commitSummaryLedgers(state, summary);

        const auto afterBalance = planetColumns::computePlanetColumnBalance(state);
        requireSimulationCondition(failures,
                                   summary.resolvedBasinCount == 1U && summary.excavatedCrustMassKilograms > 0.0 &&
                                       state.impactCraters.macroCraters.empty(),
                                   "Nyquist-resolved 260 km basin excavates cleanly at center, edge, and vertex "
                                   "without double-counting");
        requireSimulationNear(failures, "Resolved basin excavation conserves exact total felsic mass",
                              afterBalance.felsicMassKilograms, beforeBalance.felsicMassKilograms,
                              1.0e-12 * beforeBalance.felsicMassKilograms, "kg");
        requireSimulationCondition(failures, planetColumns::verifyPlanetColumnStep(before, state).has_value(),
                                   "Resolved basin satisfies full conservation balance at center, edge, and vertex");

        if (siteIndex == 0U) {
            planetColumns::computeColumnIsostasy(state);
            const auto flexure = columnFlexure::evolveColumnFlexure(
                state,
                time::PhysicalInterval{.beginSeconds = time::ExactSeconds{0},
                                       .durationSeconds = time::ExactSeconds{static_cast<std::int64_t>(
                                           1.0e6 * chronology::secondsPerJulianYear)}},
                {});
            requireSimulationCondition(failures, flexure.has_value(), "Flexure succeeds over freshly excavated basin");
            double maximumRimAnnulusElevation = -1.0e9;
            const double rimRadiusMeters = 0.5 * summary.maximumCraterDiameterMeters;
            for (std::uint32_t cellIndex = 0U; cellIndex < state.columnCount(); ++cellIndex) {
                const double dot = std::clamp(
                    core::computeDotProduct(state.grid->cellDirections[cellIndex], cellCenterDirection), -1.0, 1.0);
                const double distanceMeters = radiusMeters * std::acos(dot);
                if (distanceMeters >= 0.90 * rimRadiusMeters && distanceMeters <= 2.2 * rimRadiusMeters) {
                    maximumRimAnnulusElevation = std::max(maximumRimAnnulusElevation, state.elevationMeters[cellIndex]);
                }
            }
            requireSimulationCondition(
                failures, state.elevationMeters[targetCell] < -500.0 && maximumRimAnnulusElevation > 50.0,
                "Uncompensated cratonic basin expresses deep depressed bowl and raised ejecta rim via flexure");
        }
    }

    // Sub-Nyquist ~170 km crater on L6 (1.5 * h < 2.0 * h) must remain tracked analytically in macroCraters.
    auto subNyquistState = *baseState;
    const double subNyquistMass =
        species.silicateChondriticDensityKilogramsPerCubicMeter * (std::numbers::pi / 6.0) * std::pow(14'000.0, 3);
    const crustalImpacts::PhysicalBolideImpactEvent subNyquistBolide{
        .impactTimeSeconds = 1.0e14,
        .impactDirectionUnit = edgeMidpointDirection,
        .projectileMassKilograms = subNyquistMass,
        .projectileDensityKilogramsPerCubicMeter = species.silicateChondriticDensityKilogramsPerCubicMeter,
        .projectileSpeciesKey = species.silicateChondriticSpeciesKey,
        .impactSpeedMetersPerSecond = 17'000.0,
        .impactAngleRadians = 0.25 * std::numbers::pi,
        .impactAzimuthRadians = 0.0,
        .kineticEnergyJoules = 0.5 * subNyquistMass * 17'000.0 * 17'000.0,
    };
    columnImpacts::ColumnImpactApplicationWorkspace subResolutionWorkspace{};
    columnImpacts::ColumnImpactStepSummary subResolutionSummary{};
    requireSimulationCondition(failures,
                               columnImpacts::applyBolideImpactToColumns(subNyquistState, subNyquistBolide, species,
                                                                         escapeSpeed, cellSpacing,
                                                                         subResolutionWorkspace, subResolutionSummary)
                                   .has_value(),
                               "Sub-Nyquist bolide application succeeds");
    requireSimulationCondition(failures,
                               subResolutionSummary.subResolutionCraterCount == 1U &&
                                   subResolutionSummary.resolvedBasinCount == 0U &&
                                   subNyquistState.impactCraters.macroCraters.size() == 1U,
                               "Sub-Nyquist 1.5*h crater tracks in macroCraters without vanishing or aliasing");
}

void checkSubResolutionCraterPlateCrackingAndSmoothSkinBlend(int& failures) {
    planetColumns::PlanetParameters parameters{};
    parameters.seed = 42U;
    parameters.subdivisionLevel = 4U; // cell spacing ~446 km
    parameters.mixingAmplitude = 0.0;
    parameters.uniformInsolationControl = true;
    auto state = planetColumns::initializePlanetColumns(parameters);
    requireSimulationCondition(failures, state.has_value(), "L4 initializes for crater & plate cracking gating test");
    if (!state) {
        return;
    }

    configureColdSolidPlanetColumns(*state, 20'000.0, 7'000.0, 280.0, 35'000.0);
    const auto species = crustalImpacts::resolveBolideSpeciesCatalog(thermodynamics::defaultComponentLaws());
    const double radiusMeters = state->parameters.referenceRadiusMeters;
    const double gravity = state->parameters.surfaceGravityMetersPerSecondSquared;
    const double escapeSpeed = std::sqrt(2.0 * gravity * radiusMeters);
    const double cellSpacing =
        radiusMeters * std::sqrt((4.0 * std::numbers::pi) / static_cast<double>(state->columnCount()));

    columnImpacts::ColumnImpactApplicationWorkspace workspace{};
    columnImpacts::ColumnImpactStepSummary smallSummary{};

    // 1. Sub-resolution 3 km impactor (~45 km crater) must track in macroCraters and NEVER inject plate damage.
    const double smallMass =
        species.silicateChondriticDensityKilogramsPerCubicMeter * (std::numbers::pi / 6.0) * std::pow(3'000.0, 3);
    const crustalImpacts::PhysicalBolideImpactEvent smallBolide{
        .impactTimeSeconds = 1.0e14,
        .impactDirectionUnit = state->grid->cellDirections[10U],
        .projectileMassKilograms = smallMass,
        .projectileDensityKilogramsPerCubicMeter = species.silicateChondriticDensityKilogramsPerCubicMeter,
        .projectileSpeciesKey = species.silicateChondriticSpeciesKey,
        .impactSpeedMetersPerSecond = 17'000.0,
        .impactAngleRadians = 0.25 * std::numbers::pi,
        .impactAzimuthRadians = 0.0,
        .kineticEnergyJoules = 0.5 * smallMass * 17'000.0 * 17'000.0,
    };
    requireSimulationCondition(failures,
                               columnImpacts::applyBolideImpactToColumns(*state, smallBolide, species, escapeSpeed,
                                                                         cellSpacing, workspace, smallSummary)
                                   .has_value(),
                               "Sub-resolution crater application succeeds");
    const double maximumDamageAfterSmall = *std::ranges::max_element(state->brittleDamage);
    requireSimulationCondition(failures,
                               smallSummary.subResolutionCraterCount == 1U &&
                                   state->impactCraters.macroCraters.size() == 1U && maximumDamageAfterSmall == 0.0,
                               "Sub-resolution 45 km crater tracks in macroCraters with zero tectonic plate damage");

    // 2. Giant fast metallic 28 km impactor (~500 km raw basin) on thin 35 km lithosphere cracks the plate and stamps
    //    exact bolide.impactTimeSeconds on geometric-mean fractured edges >= 0.50.
    constexpr double giantImpactTimeSeconds = 2.12345e14;
    columnImpacts::ColumnImpactStepSummary giantSummary{};
    const double giantMass =
        species.metallicIronDensityKilogramsPerCubicMeter * (std::numbers::pi / 6.0) * std::pow(28'000.0, 3);
    const crustalImpacts::PhysicalBolideImpactEvent giantBolide{
        .impactTimeSeconds = giantImpactTimeSeconds,
        .impactDirectionUnit = state->grid->cellDirections[25U],
        .projectileMassKilograms = giantMass,
        .projectileDensityKilogramsPerCubicMeter = species.metallicIronDensityKilogramsPerCubicMeter,
        .projectileSpeciesKey = species.metallicIronSpeciesKey,
        .impactSpeedMetersPerSecond = 28'000.0,
        .impactAngleRadians = 0.45 * std::numbers::pi,
        .impactAzimuthRadians = 0.0,
        .kineticEnergyJoules = 0.5 * giantMass * 28'000.0 * 28'000.0,
    };
    requireSimulationCondition(failures,
                               columnImpacts::applyBolideImpactToColumns(*state, giantBolide, species, escapeSpeed,
                                                                         cellSpacing, workspace, giantSummary)
                                   .has_value(),
                               "Giant plate-cracking bolide application succeeds");
    const double maximumDamageAfterGiant = *std::ranges::max_element(state->brittleDamage);
    bool foundExactImpactTimestamp = false;
    bool allEdgeDamagesMatchGeometricMean = true;
    std::uint32_t stampedFractureEdgeCount = 0U;
    for (std::size_t edgeIndex = 0U; edgeIndex < state->edgeCount(); ++edgeIndex) {
        const auto& edge = state->grid->edges[edgeIndex];
        const double expectedPair = std::sqrt(
            std::max(0.0, state->brittleDamage[edge.firstCellIndex] * state->brittleDamage[edge.secondCellIndex]));
        if (std::abs(state->edgeDamage[edgeIndex] - expectedPair) > 1.0e-12) {
            allEdgeDamagesMatchGeometricMean = false;
        }
        if (state->edgeFractureTimeSeconds[edgeIndex] == giantImpactTimeSeconds) {
            foundExactImpactTimestamp = true;
            ++stampedFractureEdgeCount;
        }
    }
    requireSimulationCondition(
        failures,
        giantSummary.plateCrackingImpactCount == 1U &&
            giantSummary.newlyFracturedEdgeCount == stampedFractureEdgeCount && stampedFractureEdgeCount > 0U &&
            maximumDamageAfterGiant > 0.2 && maximumDamageAfterGiant <= planetColumns::maximumBrittleDamageValue &&
            allEdgeDamagesMatchGeometricMean && foundExactImpactTimestamp,
        "O'Neill-gated giant impact stamps exact impactTimeSeconds and counts first-time fractured edges");

    // 3. Smooth skin temperature blend across Costa et al. (2009) lock-up phi = 0.399 vs 0.401 (zero discontinuity).
    auto stateLow = *state;
    auto stateHigh = *state;
    const std::uint32_t probeCell = 5U;
    const double crustMass = stateLow.basaltMassKilograms[probeCell] + stateLow.felsicMassKilograms[probeCell];
    const double felsicFraction = stateLow.felsicMassKilograms[probeCell] / crustMass;
    const auto phase = planetColumns::computeCrustPhaseProperties(felsicFraction);
    const double lowerTemperatureKelvin =
        phase.solidusTemperatureKelvin + 0.399 * (phase.liquidusTemperatureKelvin - phase.solidusTemperatureKelvin);
    const double upperTemperatureKelvin =
        phase.solidusTemperatureKelvin + 0.401 * (phase.liquidusTemperatureKelvin - phase.solidusTemperatureKelvin);
    stateLow.surfaceTemperatureKelvin[probeCell] = 300.0;
    stateHigh.surfaceTemperatureKelvin[probeCell] = 300.0;
    stateLow.crustInternalEnergyJoules[probeCell] =
        crustMass * planetColumns::crustSpecificEnthalpyJoulesPerKilogram(lowerTemperatureKelvin, felsicFraction);
    stateHigh.crustInternalEnergyJoules[probeCell] =
        crustMass * planetColumns::crustSpecificEnthalpyJoulesPerKilogram(upperTemperatureKelvin, felsicFraction);
    columnImpacts::refreshColumnThermalStateAfterImpact(stateLow, probeCell, 1.0e18, 0.0);
    columnImpacts::refreshColumnThermalStateAfterImpact(stateHigh, probeCell, 1.0e18, 0.0);
    const double skinJumpKelvin =
        std::abs(stateHigh.surfaceTemperatureKelvin[probeCell] - stateLow.surfaceTemperatureKelvin[probeCell]);
    requireSimulationCondition(failures, skinJumpKelvin < 25.0,
                               "Post-impact skin temperature blend is C-infinity smooth across phi = 0.40 lock-up");
}

void checkSecondOrderRungeKuttaSemiLagrangianRigidRotationAdvection(int& failures) {
    planetColumns::PlanetParameters parameters{};
    parameters.seed = 42U;
    parameters.subdivisionLevel = 4U;
    parameters.mixingAmplitude = 0.0;
    parameters.uniformInsolationControl = true;
    parameters.enableBolideBombardment = false;
    auto state = planetColumns::initializePlanetColumns(parameters);
    requireSimulationCondition(failures, state.has_value(), "L4 initializes for >120 deg RK2 rotation test");
    if (!state) {
        return;
    }

    configureColdSolidPlanetColumns(*state, 20'000.0, 7'000.0, 275.0, 100'000.0);
    const auto& grid = *state->grid;
    const double planetRadiusMeters = state->parameters.referenceRadiusMeters;

    // Oblique Euler pole (non-axis-aligned) rotating rigidly by 135 degrees across 27 steps of 5 degrees each.
    const core::Vector3Double eulerPole = core::normalizeVector({0.37, 0.81, -0.45});
    constexpr std::uint32_t stepCount = 27U;
    constexpr double stepAngleRadians = (5.0 * std::numbers::pi) / 180.0;
    constexpr double totalAngleRadians = static_cast<double>(stepCount) * stepAngleRadians;
    const std::int64_t stepDurationWholeSeconds = static_cast<std::int64_t>(1.0e6 * chronology::secondsPerJulianYear);
    const double stepDurationSeconds = static_cast<double>(stepDurationWholeSeconds);
    const double angularSpeedRadiansPerSecond = stepAngleRadians / stepDurationSeconds;

    for (std::uint32_t cellIndex = 0U; cellIndex < grid.totalCellCount; ++cellIndex) {
        const core::Vector3Double tangentVelocityVector =
            core::scaleVector(core::computeCrossProduct(eulerPole, grid.cellDirections[cellIndex]),
                              angularSpeedRadiansPerSecond * planetRadiusMeters);
        state->plateVelocityEastMetersPerSecond[cellIndex] =
            core::computeDotProduct(tangentVelocityVector, grid.cellEastTangents[cellIndex]);
        state->plateVelocityNorthMetersPerSecond[cellIndex] =
            core::computeDotProduct(tangentVelocityVector, grid.cellNorthTangents[cellIndex]);
    }

    // Paint a localized spherical-cap fluence patch (radius 18 deg) orthogonal to the Euler pole and place 1 macro
    // crater.
    const core::Vector3Double patchCenterStart =
        core::normalizeVector(core::computeCrossProduct(eulerPole, core::Vector3Double{1.0, 0.0, 0.0}));
    const double capCosineThreshold = std::cos((18.0 * std::numbers::pi) / 180.0);
    for (std::uint32_t cellIndex = 0U; cellIndex < grid.totalCellCount; ++cellIndex) {
        if (core::computeDotProduct(grid.cellDirections[cellIndex], patchCenterStart) >= capCosineThreshold) {
            state->impactCraters.cellImpactFluencePerSquareKilometer[cellIndex] = 10.0F;
            crustalImpacts::appendCellImpactHistoryKnot(state->impactCraters.cellImpactHistoryTracks[cellIndex], 10.0,
                                                        0.0, 0.0);
        }
    }
    const std::uint32_t startHostCell = world::voronoiSphere::locateVoronoiCell(grid, patchCenterStart);
    static_cast<void>(state->impactCraters.macroCraters.append(crustalImpacts::ImpactCraterRecord{
        .centerDirectionX = static_cast<float>(patchCenterStart.coordinateX),
        .centerDirectionY = static_cast<float>(patchCenterStart.coordinateY),
        .centerDirectionZ = static_cast<float>(patchCenterStart.coordinateZ),
        .rimRadiusMeters = 25'000.0F,
        .excavationDepthMeters = 2'000.0F,
        .rimHeightMeters = 600.0F,
        .centralUpliftHeightMeters = 400.0F,
        .complexityBlend = 1.0F,
        .impactAngleRadians = static_cast<float>(0.25 * std::numbers::pi),
        .impactAzimuthRadians = 0.0F,
        .hostCellIndex = startHostCell,
    }));

    auto parallelState = *state;
    core::WorkQueue parallelQueue(4U);
    for (std::uint32_t step = 0U; step < stepCount; ++step) {
        const time::PhysicalInterval stepInterval{.beginSeconds = time::ExactSeconds{step * stepDurationWholeSeconds},
                                                  .durationSeconds = time::ExactSeconds{stepDurationWholeSeconds}};
        const auto evolved = columnImpacts::advectAndRelaxColumnImpactCatalog(*state, stepInterval);
        const auto evolvedParallel = columnImpacts::advectAndRelaxColumnImpactCatalog(parallelState, stepInterval, {},
                                                                                      nullptr, {}, &parallelQueue);
        requireSimulationCondition(failures, evolved.has_value() && evolvedParallel.has_value(),
                                   "RK2 semi-Lagrangian rotation step succeeds on 1T and 4T");
    }
    requireSimulationCondition(failures, state->impactCraters == parallelState.impactCraters,
                               "Moving-plate RK2 semi-Lagrangian catalog advection matches 1T == 4T bitwise");

    // 1. Check global material origin tracking against exact R(-135 deg) * x_i (< 1.0 deg max error, zero 90 deg
    // stall).
    double maximumOriginErrorDegrees = 0.0;
    core::Vector3Double fluenceCentroid{};
    for (std::uint32_t cellIndex = 0U; cellIndex < grid.totalCellCount; ++cellIndex) {
        const core::Vector3Double expectedOrigin =
            rotateVectorRodrigues(grid.cellDirections[cellIndex], eulerPole, -totalAngleRadians);
        const core::Vector3Double actualOrigin = core::normalizeVector({
            static_cast<double>(state->impactCraters.cellMaterialOriginX[cellIndex]),
            static_cast<double>(state->impactCraters.cellMaterialOriginY[cellIndex]),
            static_cast<double>(state->impactCraters.cellMaterialOriginZ[cellIndex]),
        });
        const double errorRadians =
            std::acos(std::clamp(core::computeDotProduct(expectedOrigin, actualOrigin), -1.0, 1.0));
        maximumOriginErrorDegrees = std::max(maximumOriginErrorDegrees, errorRadians * (180.0 / std::numbers::pi));
        const double weight = grid.cellAreasSquareMeters[cellIndex] *
                              static_cast<double>(state->impactCraters.cellImpactFluencePerSquareKilometer[cellIndex]);
        fluenceCentroid = core::addVectors(fluenceCentroid, core::scaleVector(grid.cellDirections[cellIndex], weight));
    }

    const core::Vector3Double expectedPatchCenterEnd =
        rotateVectorRodrigues(patchCenterStart, eulerPole, totalAngleRadians);
    const core::Vector3Double actualFluenceCentroid = core::normalizeVector(fluenceCentroid);
    const double fluenceCentroidErrorDegrees =
        std::acos(std::clamp(core::computeDotProduct(expectedPatchCenterEnd, actualFluenceCentroid), -1.0, 1.0)) *
        (180.0 / std::numbers::pi);

    requireSimulationCondition(failures, maximumOriginErrorDegrees < 1.0,
                               "RK2 semi-Lagrangian material origins track 135 deg rigid rotation within < 1 deg");
    requireSimulationCondition(failures, fluenceCentroidErrorDegrees < 2.0,
                               "RK2 semi-Lagrangian fluence patch tracks 135 deg rigid rotation within < 2 deg");
    requireSimulationCondition(failures, state->impactCraters.macroCraters.size() == 1U,
                               "Rigidly rotating macro crater survives 135 deg drift on cold solid crust");
    if (!state->impactCraters.macroCraters.empty()) {
        const auto& crater = state->impactCraters.macroCraters[0U];
        const core::Vector3Double actualCraterCenter = core::normalizeVector(
            {static_cast<double>(crater.centerDirectionX), static_cast<double>(crater.centerDirectionY),
             static_cast<double>(crater.centerDirectionZ)});
        const double craterErrorDegrees =
            std::acos(std::clamp(core::computeDotProduct(expectedPatchCenterEnd, actualCraterCenter), -1.0, 1.0)) *
            (180.0 / std::numbers::pi);
        requireSimulationCondition(failures, craterErrorDegrees < 0.5,
                                   "RK2 advected macro crater tracks 135 deg rigid rotation within < 0.5 deg");
    }
}

void checkStationaryOceanicSurvivalAndResurfacingSemigroup(int& failures) {
    planetColumns::PlanetParameters parameters{};
    parameters.seed = 42U;
    parameters.subdivisionLevel = 3U;
    parameters.mixingAmplitude = 0.0;
    parameters.uniformInsolationControl = true;
    parameters.enableBolideBombardment = false;
    auto initial = planetColumns::initializePlanetColumns(parameters);
    requireSimulationCondition(failures, initial.has_value(), "L3 initializes for stationary oceanic survival check");
    if (!initial) {
        return;
    }

    // Cold 2 Myr-old pure basaltic oceanic crust (felsic = 0): zero resurfacing must preserve 100% of craters across
    // both 5 x 1 Myr AND 1 x 5 Myr (eliminating the former crustAge <= 1.05*dt binary erasure cliff).
    configureColdSolidPlanetColumns(*initial, 0.0, 7'000.0, 275.0, 30'000.0, 2.0);
    const auto& direction0 = initial->grid->cellDirections[0U];
    static_cast<void>(initial->impactCraters.macroCraters.append(crustalImpacts::ImpactCraterRecord{
        .centerDirectionX = static_cast<float>(direction0.coordinateX),
        .centerDirectionY = static_cast<float>(direction0.coordinateY),
        .centerDirectionZ = static_cast<float>(direction0.coordinateZ),
        .rimRadiusMeters = 15'000.0F,
        .excavationDepthMeters = 1'500.0F,
        .rimHeightMeters = 450.0F,
        .centralUpliftHeightMeters = 250.0F,
        .complexityBlend = 1.0F,
        .impactAngleRadians = static_cast<float>(0.25 * std::numbers::pi),
        .impactAzimuthRadians = 0.0F,
        .hostCellIndex = 0U,
    }));
    initial->impactCraters.cellImpactFluencePerSquareKilometer[0U] = 5.0F;

    const std::int64_t oneMillionYears = static_cast<std::int64_t>(1.0e6 * chronology::secondsPerJulianYear);
    auto fineState = *initial;
    for (int step = 0; step < 5; ++step) {
        const auto stepSucceeded = columnImpacts::evolveColumnImpacts(
            fineState, time::PhysicalInterval{.beginSeconds = time::ExactSeconds{step * oneMillionYears},
                                              .durationSeconds = time::ExactSeconds{oneMillionYears}});
        requireSimulationCondition(failures, stepSucceeded.has_value(), "Stationary 1 Myr oceanic step succeeds");
    }
    auto coarseState = *initial;
    const auto coarseStepSucceeded = columnImpacts::evolveColumnImpacts(
        coarseState, time::PhysicalInterval{.beginSeconds = time::ExactSeconds{0},
                                            .durationSeconds = time::ExactSeconds{5 * oneMillionYears}});
    requireSimulationCondition(failures, coarseStepSucceeded.has_value(), "Stationary 5 Myr oceanic step succeeds");
    requireSimulationCondition(
        failures,
        fineState.impactCraters.macroCraters.size() == 1U && coarseState.impactCraters.macroCraters.size() == 1U &&
            fineState.impactCraters.cellImpactFluencePerSquareKilometer[0U] == 5.0F &&
            coarseState.impactCraters.cellImpactFluencePerSquareKilometer[0U] == 5.0F,
        "Stationary cold 2 Myr oceanic crust preserves 100% of craters across 5x1 Myr and 1x5 Myr");
    if (!fineState.impactCraters.macroCraters.empty() && !coarseState.impactCraters.macroCraters.empty()) {
        requireSimulationNear(failures, "Stationary oceanic crater degradation parity 5x1 Myr vs 1x5 Myr",
                              static_cast<double>(fineState.impactCraters.macroCraters[0U].degradationFraction),
                              static_cast<double>(coarseState.impactCraters.macroCraters[0U].degradationFraction),
                              1.0e-5, "fraction");
    }

    // Multiplicative resurfacing semigroup: two steps of 0.30 resurfacing (survival 0.7^2 = 0.49) == one step of 0.51.
    auto twoStepResurfaced = *initial;
    auto oneStepResurfaced = *initial;
    const std::vector<float> thirtyPercent(initial->columnCount(), 0.30F);
    const std::vector<float> fiftyOnePercent(initial->columnCount(), 0.51F);
    const columnImpacts::ColumnImpactSurfaceResurfacing twoStepInput{.cellStepResurfacingFraction = thirtyPercent};
    const columnImpacts::ColumnImpactSurfaceResurfacing oneStepInput{.cellStepResurfacingFraction = fiftyOnePercent};
    static_cast<void>(columnImpacts::advectAndRelaxColumnImpactCatalog(
        twoStepResurfaced,
        time::PhysicalInterval{.beginSeconds = time::ExactSeconds{0},
                               .durationSeconds = time::ExactSeconds{oneMillionYears}},
        twoStepInput));
    static_cast<void>(columnImpacts::advectAndRelaxColumnImpactCatalog(
        twoStepResurfaced,
        time::PhysicalInterval{.beginSeconds = time::ExactSeconds{oneMillionYears},
                               .durationSeconds = time::ExactSeconds{oneMillionYears}},
        twoStepInput));
    static_cast<void>(columnImpacts::advectAndRelaxColumnImpactCatalog(
        oneStepResurfaced,
        time::PhysicalInterval{.beginSeconds = time::ExactSeconds{0},
                               .durationSeconds = time::ExactSeconds{2 * oneMillionYears}},
        oneStepInput));
    requireSimulationCondition(failures,
                               twoStepResurfaced.impactCraters.macroCraters.size() == 1U &&
                                   oneStepResurfaced.impactCraters.macroCraters.size() == 1U,
                               "Partial physical resurfacing degrades without binary cliff erasure");
    if (!twoStepResurfaced.impactCraters.macroCraters.empty() &&
        !oneStepResurfaced.impactCraters.macroCraters.empty()) {
        requireSimulationNear(failures,
                              "Multiplicative resurfacing semigroup (0.7^2 == 0.49) crater degradation parity",
                              static_cast<double>(twoStepResurfaced.impactCraters.macroCraters[0U].degradationFraction),
                              static_cast<double>(oneStepResurfaced.impactCraters.macroCraters[0U].degradationFraction),
                              1.0e-5, "fraction");
    }
}

void checkBombardmentParallelParitySubdivisionAndHistorySemantics(int& failures) {
    planetColumns::PlanetParameters parameters{};
    parameters.seed = 42U;
    parameters.subdivisionLevel = 3U;
    parameters.mixingAmplitude = 0.05;
    auto initial = planetColumns::initializePlanetColumns(parameters);
    requireSimulationCondition(failures, initial.has_value(), "L3 initializes for bombardment parity test");
    if (!initial) {
        return;
    }

    // 1. Molten Hadean step straddling the exact arrival time of the first deterministic macro bolide (12 s window on
    //    2400 K magma ocean) must emit BolideEntry WITHOUT CraterFormation.
    const std::int64_t oneMillionYearsSeconds = static_cast<std::int64_t>(1.0e6 * chronology::secondsPerJulianYear);
    {
        const auto species = crustalImpacts::resolveBolideSpeciesCatalog(thermodynamics::defaultComponentLaws());
        const double radiusMeters = initial->parameters.referenceRadiusMeters;
        const double escapeSpeed =
            std::sqrt(2.0 * initial->parameters.surfaceGravityMetersPerSecondSquared * radiusMeters);
        const auto earlyEvents = crustalImpacts::generateBolideImpactStream(initial->parameters.seed, 0.0,
                                                                            20'000.0 * chronology::secondsPerJulianYear,
                                                                            radiusMeters, escapeSpeed, species);
        requireSimulationCondition(failures, !earlyEvents.empty(), "Early Hadean bolide stream produces impacts");
        if (!earlyEvents.empty()) {
            const std::int64_t impactSecond =
                static_cast<std::int64_t>(std::floor(earlyEvents.front().impactTimeSeconds));
            const std::int64_t windowStart = std::max<std::int64_t>(0, impactSecond - 5);
            history::CausalHistoryLedger moltenLedger;
            moltenLedger.beginCandidate();
            planetEvolution::PlanetStepInputs moltenInputs{};
            moltenInputs.historyLedger = &moltenLedger;
            moltenInputs.historyRunIdentifier = 1U;
            moltenInputs.historyPublishSequence = 1U;
            const auto moltenStep = planetEvolution::advancePlanetColumns(
                *initial,
                time::PhysicalInterval{.beginSeconds = time::ExactSeconds{windowStart},
                                       .durationSeconds = time::ExactSeconds{12}},
                moltenInputs);
            moltenLedger.commitCandidate();
            bool sawBolideEntry = false;
            bool sawCraterFormation = false;
            for (std::size_t index = 0U; index < moltenLedger.publishedEventCount(); ++index) {
                const auto& record = moltenLedger.channel()[index];
                if (record.eventKind == history::HistoryEventKind::BolideEntry) {
                    sawBolideEntry = true;
                }
                if (record.eventKind == history::HistoryEventKind::CraterFormation) {
                    sawCraterFormation = true;
                }
            }
            requireSimulationCondition(
                failures,
                moltenStep.has_value() && moltenStep->impacts.incomingBolideCount > 0U &&
                    moltenStep->impacts.solidCrustImpactCount == 0U && sawBolideEntry && !sawCraterFormation,
                "Molten Hadean bombardment records BolideEntry without spurious CraterFormation");
        }
    }

    configureColdSolidPlanetColumns(*initial, 12'000.0, 7'000.0, 275.0, 60'000.0);
    const std::int64_t startTimeSeconds = 100 * oneMillionYearsSeconds;
    const time::PhysicalInterval fiveMillionYearInterval{
        .beginSeconds = time::ExactSeconds{startTimeSeconds},
        .durationSeconds = time::ExactSeconds{5 * oneMillionYearsSeconds},
    };

    // 2. Solid Archean step emits BOTH BolideEntry AND meter-valued CraterFormation.
    {
        history::CausalHistoryLedger solidLedger;
        solidLedger.beginCandidate();
        planetEvolution::PlanetStepInputs solidInputs{};
        solidInputs.historyLedger = &solidLedger;
        solidInputs.historyRunIdentifier = 2U;
        solidInputs.historyPublishSequence = 1U;
        const auto solidStep = planetEvolution::advancePlanetColumns(
            *initial,
            time::PhysicalInterval{.beginSeconds = time::ExactSeconds{startTimeSeconds},
                                   .durationSeconds = time::ExactSeconds{oneMillionYearsSeconds}},
            solidInputs);
        solidLedger.commitCandidate();
        bool sawBolideEntry = false;
        bool sawMeterValuedCrater = false;
        for (std::size_t index = 0U; index < solidLedger.publishedEventCount(); ++index) {
            const auto& record = solidLedger.channel()[index];
            if (record.eventKind == history::HistoryEventKind::BolideEntry) {
                sawBolideEntry = true;
            }
            if (record.eventKind == history::HistoryEventKind::CraterFormation && record.primaryQuantity >= 1'000.0 &&
                record.secondaryQuantity > 0.0 && record.secondaryQuantity < record.primaryQuantity) {
                sawMeterValuedCrater = true;
            }
        }
        requireSimulationCondition(failures, solidStep.has_value() && sawBolideEntry && sawMeterValuedCrater,
                                   "Solid-crust bombardment records BolideEntry and meter-valued CraterFormation");
    }

    // 3. Exact 1T == 4T bitwise parity with active solid-crust bolide bombardment.
    auto singleState = *initial;
    auto multiState = *initial;
    core::WorkQueue workQueue(4U);
    const auto singleResult = columnImpacts::evolveColumnImpacts(singleState, fiveMillionYearInterval);
    const auto multiResult = columnImpacts::evolveColumnImpacts(multiState, fiveMillionYearInterval, {}, &workQueue);
    requireSimulationCondition(
        failures, singleResult.has_value() && multiResult.has_value() && singleResult->incomingBolideCount > 100U,
        "Archean 100..105 Myr bombardment delivers active bolide population on 1T and 4T");
    if (singleResult && multiResult) {
        const bool bitwiseEqual =
            std::memcmp(singleState.basaltMassKilograms.data(), multiState.basaltMassKilograms.data(),
                        singleState.basaltMassKilograms.size() * sizeof(double)) == 0 &&
            std::memcmp(singleState.felsicMassKilograms.data(), multiState.felsicMassKilograms.data(),
                        singleState.felsicMassKilograms.size() * sizeof(double)) == 0 &&
            std::memcmp(singleState.surfaceIronMassKilograms.data(), multiState.surfaceIronMassKilograms.data(),
                        singleState.surfaceIronMassKilograms.size() * sizeof(double)) == 0 &&
            std::memcmp(singleState.crustInternalEnergyJoules.data(), multiState.crustInternalEnergyJoules.data(),
                        singleState.crustInternalEnergyJoules.size() * sizeof(double)) == 0 &&
            std::memcmp(singleState.brittleDamage.data(), multiState.brittleDamage.data(),
                        singleState.brittleDamage.size() * sizeof(double)) == 0 &&
            std::memcmp(singleState.edgeDamage.data(), multiState.edgeDamage.data(),
                        singleState.edgeDamage.size() * sizeof(double)) == 0 &&
            std::memcmp(&singleState.bolideLedger, &multiState.bolideLedger,
                        sizeof(planetColumns::BolideConservationLedger)) == 0 &&
            singleState.impactCraters == multiState.impactCraters;
        requireSimulationCondition(
            failures, bitwiseEqual,
            "1T == 4T exact bitwise parity across bolide masses, iron, damage, momentum, and ImpactCraterCatalog");
        requireSimulationCondition(failures, planetColumns::verifyPlanetColumnStep(*initial, singleState).has_value(),
                                   "5 Myr Archean bombardment passes exact constituent mass, KE partition & energy "
                                   "balance");
    }

    // 4. Exact dt-invariance of incoming bolide stream across 5 x 1 Myr vs 1 x 5 Myr.
    auto subdividedState = *initial;
    std::uint64_t subdividedCount = 0U;
    for (std::int64_t step = 0; step < 5; ++step) {
        const auto stepResult = columnImpacts::evolveColumnImpacts(
            subdividedState,
            time::PhysicalInterval{.beginSeconds = time::ExactSeconds{startTimeSeconds + step * oneMillionYearsSeconds},
                                   .durationSeconds = time::ExactSeconds{oneMillionYearsSeconds}});
        requireSimulationCondition(failures, stepResult.has_value(), "Subdivided 1 Myr bombardment step succeeds");
        if (stepResult) {
            subdividedCount += stepResult->incomingBolideCount;
        }
    }
    requireSimulationCondition(failures, singleResult && subdividedCount == singleResult->incomingBolideCount,
                               "5 x 1 Myr delivers exact same bolide count as 1 x 5 Myr");
    requireSimulationNear(failures, "5 x 1 Myr vs 1 x 5 Myr delivered kinetic energy",
                          subdividedState.bolideLedger.deliveredKineticEnergyJoules,
                          singleState.bolideLedger.deliveredKineticEnergyJoules,
                          1.0e-12 * std::max(singleState.bolideLedger.deliveredKineticEnergyJoules, 1.0), "J");
    requireSimulationNear(failures, "5 x 1 Myr vs 1 x 5 Myr accreted iron mass",
                          subdividedState.bolideLedger.ironAccretedMassKilograms,
                          singleState.bolideLedger.ironAccretedMassKilograms,
                          1.0e-12 * std::max(singleState.bolideLedger.ironAccretedMassKilograms, 1.0), "kg");
    requireSimulationNear(failures, "5 x 1 Myr vs 1 x 5 Myr accreted silicate mass",
                          subdividedState.bolideLedger.silicateAccretedMassKilograms,
                          singleState.bolideLedger.silicateAccretedMassKilograms,
                          1.0e-12 * std::max(singleState.bolideLedger.silicateAccretedMassKilograms, 1.0), "kg");
    const double momentumDrift = core::computeVectorLength(
        core::subtractVectors(subdividedState.bolideLedger.deliveredLinearMomentumKilogramMetersPerSecond,
                              singleState.bolideLedger.deliveredLinearMomentumKilogramMetersPerSecond));
    const double momentumScale = std::max(
        core::computeVectorLength(singleState.bolideLedger.deliveredLinearMomentumKilogramMetersPerSecond), 1.0);
    requireSimulationNear(failures, "5 x 1 Myr vs 1 x 5 Myr linear momentum transfer", momentumDrift, 0.0,
                          1.0e-12 * momentumScale, "kg*m/s");
}

void checkEvictedCraterPositiveRimVolumeBasisAccuracy(int& failures) {
    struct VolumeProbeCase {
        const char* label;
        double diameterMeters;
        double gravityMetersPerSecondSquared;
        double impactAngleDegrees;
        double degradationFraction;
        double burialFractionOfTotalDepth;
        double maximumRelativeTolerance;
    };

    const std::array<VolumeProbeCase, 8U> cases{{
        {"simple circular Earth 1 km", 1'000.0, 9.81, 90.0, 0.0, 0.0, 1.0e-6},
        {"simple circular Mars 1.5 km", 1'500.0, 3.71, 90.0, 0.25, 0.0, 1.0e-6},
        {"transitional Earth 3.5 km", 3'500.0, 9.81, 60.0, 0.1, 0.0, 0.05},
        {"complex circular Earth 25 km", 25'000.0, 9.81, 90.0, 0.0, 0.0, 0.03},
        {"peak-ring circular Earth 150 km", 150'000.0, 9.81, 90.0, 0.15, 0.0, 0.03},
        {"oblique complex Earth 30 km @ 25 deg", 30'000.0, 9.81, 25.0, 0.0, 0.0, 0.08},
        {"interior-flooded bowl Earth 20 km", 20'000.0, 9.81, 90.0, 0.0, 0.40, 0.03},
        {"stage-2 half-submerged rim Earth 20 km", 20'000.0, 9.81, 90.0, 0.0, 0.90, 1.0e-12},
    }};
    for (const auto& probeCase : cases) {
        const auto dimensions = crustalImpacts::computeVolumeConservingCraterDimensions(
            probeCase.diameterMeters, probeCase.gravityMetersPerSecondSquared);
        crustalImpacts::ImpactCraterRecord crater{};
        crater.rimRadiusMeters = static_cast<float>(dimensions.rimRadiusMeters);
        crater.excavationDepthMeters = static_cast<float>(dimensions.excavationDepthMeters);
        crater.rimHeightMeters = static_cast<float>(dimensions.rimHeightMeters);
        crater.centralUpliftHeightMeters = static_cast<float>(dimensions.centralUpliftHeightMeters);
        crater.complexityBlend = static_cast<float>(dimensions.complexityBlend);
        crater.impactAngleRadians = static_cast<float>(probeCase.impactAngleDegrees * (std::numbers::pi / 180.0));
        crater.degradationFraction = static_cast<float>(probeCase.degradationFraction);
        const double totalDepth = dimensions.excavationDepthMeters + dimensions.rimHeightMeters;
        crater.burialFillMeters = static_cast<float>(probeCase.burialFractionOfTotalDepth * totalDepth);

        const double exactVolume =
            crustalImpacts::computeCraterPositiveRimVolumeCubicMeters(crater, probeCase.gravityMetersPerSecondSquared);
        const double fastVolume = columnImpacts::computeEvictedCraterPositiveRimVolumeCubicMeters(
            crater, probeCase.gravityMetersPerSecondSquared);
        requireSimulationCondition(failures, exactVolume > 0.0 && fastVolume > 0.0,
                                   "evicted rim volume basis positive");
        requireSimulationNear(failures, probeCase.label, fastVolume, exactVolume,
                              probeCase.maximumRelativeTolerance * exactVolume, "m^3");
    }
}

void checkMagmaOceanQuenchPhaseCouplingAndStrictFaultRejection(int& failures) {
    planetColumns::PlanetParameters parameters{};
    parameters.seed = 42U;
    parameters.subdivisionLevel = 3U;
    parameters.mixingAmplitude = 0.0;
    parameters.uniformInsolationControl = true;
    auto initial = planetColumns::initializePlanetColumns(parameters);
    requireSimulationCondition(failures, initial.has_value(), "L3 initializes for magma-ocean quench coupling test");
    if (!initial) {
        return;
    }

    const std::int64_t oneMillionYears = static_cast<std::int64_t>(1.0e6 * chronology::secondsPerJulianYear);
    const auto firstStep = planetEvolution::advancePlanetColumns(
        *initial, time::PhysicalInterval{.beginSeconds = time::ExactSeconds{0},
                                         .durationSeconds = time::ExactSeconds{oneMillionYears}});
    requireSimulationCondition(failures, firstStep.has_value(), "Step 0 magma-ocean 1 Myr advance succeeds");
    if (!firstStep) {
        return;
    }

    // 1. First deterministic bolide arrives at ~175 yr while magma ocean is still molten: must be molten, not solid.
    const auto& species = crustalImpacts::resolveBolideSpeciesCatalog(thermodynamics::defaultComponentLaws());
    const double escapeSpeed = std::sqrt(2.0 * initial->parameters.surfaceGravityMetersPerSecondSquared *
                                         initial->parameters.referenceRadiusMeters);
    const auto earlyEvents =
        crustalImpacts::generateBolideImpactStream(42U, 0.0, 200.0 * chronology::secondsPerJulianYear,
                                                   initial->parameters.referenceRadiusMeters, escapeSpeed, species);
    requireSimulationCondition(failures, !earlyEvents.empty(), "Seed 42 produces an early Hadean bolide before 200 yr");
    requireSimulationCondition(failures, firstStep->impacts.moltenTargetImpactCount >= earlyEvents.size(),
                               "Magma-ocean quench coupling resolves early bolide arrivals as molten splashes");

    // 2. Fault injection: clearing linear momentum, angular momentum, or escaped mass must fail verification.
    auto missingLinear = firstStep->columns;
    missingLinear.bolideLedger.deliveredLinearMomentumKilogramMetersPerSecond = {};
    requireSimulationCondition(failures, !planetColumns::verifyPlanetColumnStep(*initial, missingLinear).has_value(),
                               "Verifier rejects cleared bolide linear momentum ledger");

    auto missingAngular = firstStep->columns;
    missingAngular.bolideLedger.deliveredAngularMomentumKilogramMetersSquaredPerSecond = {};
    requireSimulationCondition(failures, !planetColumns::verifyPlanetColumnStep(*initial, missingAngular).has_value(),
                               "Verifier rejects cleared bolide angular momentum ledger");

    auto missingEscapedMass = firstStep->columns;
    missingEscapedMass.bolideLedger.escapedMassKilograms = 0.0;
    requireSimulationCondition(failures,
                               firstStep->columns.bolideLedger.escapedMassKilograms > 0.0 &&
                                   !planetColumns::verifyPlanetColumnStep(*initial, missingEscapedMass).has_value(),
                               "Verifier rejects cleared bolide escaped mass ledger");

    // 3. Strict catalog validation: NaN burial fluence floor, descending history knot, and zero crater direction fail.
    auto nanFloorState = *initial;
    nanFloorState.impactCraters.cellImpactBurialFluenceFloor[0U] = std::numeric_limits<float>::quiet_NaN();
    requireSimulationCondition(failures, !planetColumns::validatePlanetColumnsState(nanFloorState).has_value(),
                               "Validator rejects NaN burial fluence floor");

    auto descendingKnotState = *initial;
    auto& track = descendingKnotState.impactCraters.cellImpactHistoryTracks[0U];
    track.knotCount = 2U;
    track.knots[0U] = {10.0F, 5.0F, 0.5F};
    track.knots[1U] = {5.0F, 5.0F, 0.5F};
    requireSimulationCondition(failures, !planetColumns::validatePlanetColumnsState(descendingKnotState).has_value(),
                               "Validator rejects descending CellImpactHistoryTrack knots");

    auto zeroDirectionCraterState = *initial;
    static_cast<void>(zeroDirectionCraterState.impactCraters.macroCraters.append(crustalImpacts::ImpactCraterRecord{
        .centerDirectionX = 0.0F,
        .centerDirectionY = 0.0F,
        .centerDirectionZ = 0.0F,
        .rimRadiusMeters = 10'000.0F,
        .excavationDepthMeters = 1'000.0F,
        .rimHeightMeters = 300.0F,
        .impactAngleRadians = 1.0F,
        .hostCellIndex = 0U,
    }));
    requireSimulationCondition(failures,
                               !planetColumns::validatePlanetColumnsState(zeroDirectionCraterState).has_value(),
                               "Validator rejects zero-direction macro crater record");

    // 4. Atomic rejection on single-bolide and multi-bolide capacity exhaustion, plus energy-reclassification & catalog
    //    validation checks.
    auto zeroCapacityState = *initial;
    configureColdSolidPlanetColumns(zeroCapacityState, 20'000.0, 7'000.0, 280.0, 80'000.0);
    zeroCapacityState.impactCraters.macroCraters = history::PagedHistoryChannel<crustalImpacts::ImpactCraterRecord>(0U);
    if (!earlyEvents.empty()) {
        const std::int64_t arrivalWhole = earlyEvents.front().impactWholeSeconds;
        const auto overflowStep = planetEvolution::advancePlanetColumns(
            zeroCapacityState, time::PhysicalInterval{.beginSeconds = time::ExactSeconds{arrivalWhole - 5},
                                                      .durationSeconds = time::ExactSeconds{12}});
        requireSimulationCondition(failures, !overflowStep.has_value(),
                                   "Zero-capacity macro crater channel rejects candidate step atomically");

        // Direct call to applyBolideImpactToColumns must reject without mutating column mass, energy, or summary.
        auto directSingle = zeroCapacityState;
        const double basaltBefore = directSingle.basaltMassKilograms[0U];
        const double crustEnergyBefore = directSingle.crustInternalEnergyJoules[0U];
        const double cellSpacing =
            directSingle.parameters.referenceRadiusMeters *
            std::sqrt((4.0 * std::numbers::pi) / static_cast<double>(directSingle.columnCount()));
        columnImpacts::ColumnImpactApplicationWorkspace directWorkspace{};
        columnImpacts::ColumnImpactStepSummary directSummary{};
        auto directBolide = earlyEvents.front();
        directBolide.impactDirectionUnit = directSingle.grid->cellDirections[0U];
        const auto directResult = columnImpacts::applyBolideImpactToColumns(
            directSingle, directBolide, species, escapeSpeed, cellSpacing, directWorkspace, directSummary);
        requireSimulationCondition(
            failures,
            !directResult.has_value() && directSingle.basaltMassKilograms[0U] == basaltBefore &&
                directSingle.crustInternalEnergyJoules[0U] == crustEnergyBefore &&
                directSummary.incomingBolideCount == 0U && directSingle.impactCraters.macroCraters.empty(),
            "Direct applyBolideImpactToColumns rejects atomically with zero mutated state on capacity exhaustion");

        // Direct call to applyIncomingColumnBolides with capacity 1 over >= 2 bolides must leave all state and
        // newlyCreatedOut untouched.
        auto capacityOneState = zeroCapacityState;
        capacityOneState.impactCraters.macroCraters =
            history::PagedHistoryChannel<crustalImpacts::ImpactCraterRecord>(1U);
        const auto capacityOneBalanceBefore = planetColumns::computePlanetColumnBalance(capacityOneState);
        columnImpacts::NewlyCreatedMacroCraters sentinelNewlyCreated{};
        sentinelNewlyCreated.firstNewMacroCraterIndex = 77U;
        sentinelNewlyCreated.arrivalTimesSeconds = {12345.0};
        const auto multiResult = columnImpacts::applyIncomingColumnBolides(
            capacityOneState,
            time::PhysicalInterval{
                .beginSeconds = time::ExactSeconds{0},
                .durationSeconds =
                    time::ExactSeconds{static_cast<std::int64_t>(2000.0 * chronology::secondsPerJulianYear)},
            },
            &sentinelNewlyCreated);
        const auto capacityOneBalanceAfter = planetColumns::computePlanetColumnBalance(capacityOneState);
        requireSimulationCondition(
            failures,
            !multiResult.has_value() && capacityOneState.impactCraters.macroCraters.empty() &&
                capacityOneBalanceAfter.totalMassKilograms == capacityOneBalanceBefore.totalMassKilograms &&
                capacityOneBalanceAfter.totalInternalEnergyJoules ==
                    capacityOneBalanceBefore.totalInternalEnergyJoules &&
                capacityOneState.bolideLedger.incomingMassKilograms == 0.0 &&
                sentinelNewlyCreated.firstNewMacroCraterIndex == 77U &&
                sentinelNewlyCreated.arrivalTimesSeconds.size() == 1U &&
                sentinelNewlyCreated.arrivalTimesSeconds[0U] == 12345.0,
            "Direct applyIncomingColumnBolides rejects multi-bolide capacity exhaustion with zero mutated bytes");

        // Direct call with a cancellable stop token must also leave both columns and newlyCreatedOut untouched.
        auto cancelledDirectState = zeroCapacityState;
        cancelledDirectState.impactCraters.macroCraters =
            history::PagedHistoryChannel<crustalImpacts::ImpactCraterRecord>(1024U);
        const auto cancelledBalanceBefore = planetColumns::computePlanetColumnBalance(cancelledDirectState);
        std::stop_source stopSource{};
        stopSource.request_stop();
        columnImpacts::NewlyCreatedMacroCraters cancelSentinel{};
        cancelSentinel.firstNewMacroCraterIndex = 99U;
        cancelSentinel.arrivalTimesSeconds = {54321.0};
        const auto cancelledDirectResult = columnImpacts::applyIncomingColumnBolides(
            cancelledDirectState,
            time::PhysicalInterval{
                .beginSeconds = time::ExactSeconds{0},
                .durationSeconds =
                    time::ExactSeconds{static_cast<std::int64_t>(2000.0 * chronology::secondsPerJulianYear)},
            },
            &cancelSentinel, stopSource.get_token());
        const auto cancelledBalanceAfter = planetColumns::computePlanetColumnBalance(cancelledDirectState);
        requireSimulationCondition(
            failures,
            !cancelledDirectResult.has_value() && cancelledDirectState.impactCraters.macroCraters.empty() &&
                cancelledBalanceAfter.totalMassKilograms == cancelledBalanceBefore.totalMassKilograms &&
                cancelledDirectState.bolideLedger.incomingMassKilograms == 0.0 &&
                cancelSentinel.firstNewMacroCraterIndex == 99U && cancelSentinel.arrivalTimesSeconds.size() == 1U &&
                cancelSentinel.arrivalTimesSeconds[0U] == 54321.0,
            "Direct applyIncomingColumnBolides preserves columns and newlyCreatedOut atomically on cancellation");
    }

    // 5. Energy-reclassification Cauchy-Schwarz fault injection: zeroing escaped energy while keeping escaped mass,
    //    escaped momentum, and stored momentum bound intact (moving escaped KE into ejecta work) must be rejected.
    auto coldSingleImpact = *initial;
    configureColdSolidPlanetColumns(coldSingleImpact, 20'000.0, 7'000.0, 280.0, 80'000.0);
    if (!earlyEvents.empty()) {
        const auto beforeSingle = coldSingleImpact;
        const std::int64_t arrivalWhole = earlyEvents.front().impactWholeSeconds;
        const auto singleStep = planetEvolution::advancePlanetColumns(
            coldSingleImpact, time::PhysicalInterval{.beginSeconds = time::ExactSeconds{arrivalWhole - 5},
                                                     .durationSeconds = time::ExactSeconds{12}});
        requireSimulationCondition(failures, singleStep.has_value(), "Cold single-impact baseline succeeds");
        if (singleStep) {
            auto reclassified = singleStep->columns;
            const double escapedEnergy = reclassified.bolideLedger.escapedEnergyJoules;
            reclassified.bolideLedger.ejectaWorkEnergyJoules += escapedEnergy;
            reclassified.bolideLedger.escapedEnergyJoules = 0.0;
            requireSimulationCondition(
                failures,
                escapedEnergy > 0.0 && !planetColumns::verifyPlanetColumnStep(beforeSingle, reclassified).has_value(),
                "Verifier rejects escaped-energy reclassification violating independent sqrt(2*m*E) impulse bound");

            // Post-history empty-escape step: tampering escapedLinearMomentumBound or swapping delivered<->escaped
            // angular momentum after non-empty history must fail independent R*sqrt(2*m*E) verification.
            auto emptyStepAfterHistory = singleStep->columns;
            emptyStepAfterHistory.bolideLedger.escapedLinearMomentumBoundKilogramMetersPerSecond += 67'108'864.0;
            requireSimulationCondition(
                failures,
                !planetColumns::verifyPlanetColumnStep(singleStep->columns, emptyStepAfterHistory).has_value(),
                "Verifier rejects escaped momentum bound tampering on zero-escape step after non-empty history");

            auto swappedAngularAfterHistory = singleStep->columns;
            std::swap(swappedAngularAfterHistory.bolideLedger.deliveredAngularMomentumKilogramMetersSquaredPerSecond,
                      swappedAngularAfterHistory.bolideLedger.escapedAngularMomentumKilogramMetersSquaredPerSecond);
            requireSimulationCondition(
                failures,
                !planetColumns::verifyPlanetColumnStep(singleStep->columns, swappedAngularAfterHistory).has_value(),
                "Verifier rejects delivered<->escaped angular momentum swap violating R*sqrt(2*m*E) bound");
        }
    }

    // 6. Tightened catalog & flux validation: unnormalized directions, inverted burial floor/ceiling, angle > pi/2,
    //    and non-finite surface/basal heat fluxes must all be rejected.
    auto halfLengthCrater = *initial;
    static_cast<void>(halfLengthCrater.impactCraters.macroCraters.append(crustalImpacts::ImpactCraterRecord{
        .centerDirectionX = 0.5F,
        .centerDirectionY = 0.0F,
        .centerDirectionZ = 0.0F,
        .rimRadiusMeters = 10'000.0F,
        .excavationDepthMeters = 1'000.0F,
        .rimHeightMeters = 300.0F,
        .impactAngleRadians = 1.0F,
        .hostCellIndex = 0U,
    }));
    requireSimulationCondition(failures, !planetColumns::validatePlanetColumnsState(halfLengthCrater).has_value(),
                               "Validator rejects unnormalized (length=0.5) macro crater direction");

    auto halfLengthOrigin = *initial;
    halfLengthOrigin.impactCraters.cellMaterialOriginX[0U] = 0.5F;
    halfLengthOrigin.impactCraters.cellMaterialOriginY[0U] = 0.0F;
    halfLengthOrigin.impactCraters.cellMaterialOriginZ[0U] = 0.0F;
    requireSimulationCondition(failures, !planetColumns::validatePlanetColumnsState(halfLengthOrigin).has_value(),
                               "Validator rejects unnormalized cell material origin vector");

    auto invertedBurialBounds = *initial;
    invertedBurialBounds.impactCraters.cellImpactBurialFluenceFloor[0U] = 1.0F;
    invertedBurialBounds.impactCraters.cellImpactBurialFluenceCeiling[0U] = 0.0F;
    requireSimulationCondition(failures, !planetColumns::validatePlanetColumnsState(invertedBurialBounds).has_value(),
                               "Validator rejects burial fluence floor > ceiling");

    auto excessiveImpactAngle = *initial;
    static_cast<void>(excessiveImpactAngle.impactCraters.macroCraters.append(crustalImpacts::ImpactCraterRecord{
        .centerDirectionX = 1.0F,
        .centerDirectionY = 0.0F,
        .centerDirectionZ = 0.0F,
        .rimRadiusMeters = 10'000.0F,
        .excavationDepthMeters = 1'000.0F,
        .rimHeightMeters = 300.0F,
        .impactAngleRadians = static_cast<float>(0.5 * std::numbers::pi) + 0.001F,
        .hostCellIndex = 0U,
    }));
    requireSimulationCondition(failures, !planetColumns::validatePlanetColumnsState(excessiveImpactAngle).has_value(),
                               "Validator rejects impact angle exceeding pi/2");

    auto nonFiniteSurfaceFlux = *initial;
    nonFiniteSurfaceFlux.surfaceHeatFluxWattsPerSquareMeter[0U] = std::numeric_limits<double>::quiet_NaN();
    requireSimulationCondition(failures, !planetColumns::validatePlanetColumnsState(nonFiniteSurfaceFlux).has_value(),
                               "Validator rejects non-finite surface heat flux");

    auto nonFiniteBasalFlux = *initial;
    nonFiniteBasalFlux.basalHeatFluxWattsPerSquareMeter[0U] = std::numeric_limits<double>::infinity();
    requireSimulationCondition(failures, !planetColumns::validatePlanetColumnsState(nonFiniteBasalFlux).has_value(),
                               "Validator rejects non-finite basal heat flux");

    // 7. Data-driven single-species silicate-only catalog must route zero iron mass even when species keys alias.
    const std::array<thermodynamics::ComponentLaw, 1U> singleSilicateLaws{thermodynamics::ComponentLaw{
        .equationOfState = thermodynamics::basaltEquationOfState,
    }};
    const auto singleSpeciesCatalog = crustalImpacts::resolveBolideSpeciesCatalog(singleSilicateLaws);
    const auto resolvedMetallicAlias = columnImpacts::resolveProjectileMaterialComposition(
        singleSpeciesCatalog, singleSpeciesCatalog.metallicIronSpeciesKey);
    const auto resolvedSilicate = columnImpacts::resolveProjectileMaterialComposition(
        singleSpeciesCatalog, singleSpeciesCatalog.silicateChondriticSpeciesKey);
    requireSimulationCondition(
        failures,
        resolvedMetallicAlias.ironMassFraction == 0.0 && resolvedMetallicAlias.silicateMassFraction == 1.0 &&
            resolvedSilicate.ironMassFraction == 0.0 && resolvedSilicate.silicateMassFraction == 1.0,
        "Single-species silicate catalog resolves 0% iron mass even when metallic key aliases silicate key");
}

void checkLateEpochShortStepsAndPhaseCrossingProjectileRefinement(int& failures) {
    planetColumns::PlanetParameters parameters{};
    parameters.seed = 42U;
    parameters.subdivisionLevel = 3U;
    parameters.mixingAmplitude = 0.0;
    parameters.uniformInsolationControl = true;
    auto initial = planetColumns::initializePlanetColumns(parameters);
    requireSimulationCondition(failures, initial.has_value(), "L3 initializes for late-epoch & phase-crossing test");
    if (!initial) {
        return;
    }

    // 1. Late-epoch 4.568 Gyr 32-second Day-Time step + continuation with realistic 4.568 Gyr cumulative energy
    //    ledgers (~9.229e30 J), plus 100 Myr 1-second step: compensated thermal accumulators must preserve exact
    //    local sub-ULP increments with finite heat fluxes.
    auto lateState = *initial;
    configureColdSolidPlanetColumns(lateState, 20'000.0, 7'000.0, 280.0, 80'000.0);
    lateState.cumulativeRadiogenicHeatJoules = 9.229e30;
    lateState.cumulativeRadiatedEnergyJoules = 2.0e31;
    lateState.cumulativeSolarInputEnergyJoules = 1.0e31;
    constexpr std::int64_t lateEpochBeginWholeSeconds = 144'155'116'800'000'000LL;
    const auto lateStepFirst = planetEvolution::advancePlanetColumns(
        lateState, time::PhysicalInterval{.beginSeconds = time::ExactSeconds{lateEpochBeginWholeSeconds},
                                          .durationSeconds = time::ExactSeconds{32}});
    requireSimulationCondition(failures, lateStepFirst.has_value(), "4.568 Gyr 32-second Day-Time step succeeds");
    if (lateStepFirst) {
        const auto lateStepSecond = planetEvolution::advancePlanetColumns(
            lateStepFirst->columns,
            time::PhysicalInterval{.beginSeconds = time::ExactSeconds{lateEpochBeginWholeSeconds + 32LL},
                                   .durationSeconds = time::ExactSeconds{32}});
        requireSimulationCondition(failures, lateStepSecond.has_value(),
                                   "4.568 Gyr 32-second continuation step succeeds");
        if (lateStepSecond) {
            const auto compensatedDelta = [](double afterTotal, double afterCompensation, double beforeTotal,
                                             double beforeCompensation) noexcept {
                return (afterTotal - beforeTotal) + (afterCompensation - beforeCompensation);
            };
            const double radiatedFirst = compensatedDelta(
                lateStepFirst->columns.cumulativeRadiatedEnergyJoules,
                lateStepFirst->columns.cumulativeRadiatedEnergyCompensationJoules,
                lateState.cumulativeRadiatedEnergyJoules, lateState.cumulativeRadiatedEnergyCompensationJoules);
            const double solarFirst = compensatedDelta(
                lateStepFirst->columns.cumulativeSolarInputEnergyJoules,
                lateStepFirst->columns.cumulativeSolarInputEnergyCompensationJoules,
                lateState.cumulativeSolarInputEnergyJoules, lateState.cumulativeSolarInputEnergyCompensationJoules);
            const double radiogenicFirst = compensatedDelta(
                lateStepFirst->columns.cumulativeRadiogenicHeatJoules,
                lateStepFirst->columns.cumulativeRadiogenicHeatCompensationJoules,
                lateState.cumulativeRadiogenicHeatJoules, lateState.cumulativeRadiogenicHeatCompensationJoules);
            const double radiatedSecond =
                compensatedDelta(lateStepSecond->columns.cumulativeRadiatedEnergyJoules,
                                 lateStepSecond->columns.cumulativeRadiatedEnergyCompensationJoules,
                                 lateStepFirst->columns.cumulativeRadiatedEnergyJoules,
                                 lateStepFirst->columns.cumulativeRadiatedEnergyCompensationJoules);
            const double radiogenicSecond =
                compensatedDelta(lateStepSecond->columns.cumulativeRadiogenicHeatJoules,
                                 lateStepSecond->columns.cumulativeRadiogenicHeatCompensationJoules,
                                 lateStepFirst->columns.cumulativeRadiogenicHeatJoules,
                                 lateStepFirst->columns.cumulativeRadiogenicHeatCompensationJoules);
            requireSimulationCondition(
                failures,
                std::isfinite(lateStepFirst->columns.surfaceHeatFluxWattsPerSquareMeter[0U]) &&
                    std::isfinite(lateStepFirst->columns.basalHeatFluxWattsPerSquareMeter[0U]) && radiatedFirst > 0.0 &&
                    solarFirst > 0.0 && radiogenicFirst > 1.0e14 && radiatedSecond > 0.0 && radiogenicSecond > 1.0e14 &&
                    std::abs(radiogenicSecond - radiogenicFirst) <= 1.0e-6 * radiogenicFirst,
                "4.568 Gyr 32 s step and continuation preserve sub-ULP thermal deltas over 9.2e30 J history");
        }
    }

    constexpr std::int64_t hundredMillionYearWholeSeconds = 3'155'760'000'000'000LL;
    const auto hundredMillionYearStep = planetEvolution::advancePlanetColumns(
        lateState, time::PhysicalInterval{.beginSeconds = time::ExactSeconds{hundredMillionYearWholeSeconds},
                                          .durationSeconds = time::ExactSeconds{1}});
    const double hundredMillionYearRadiatedDelta =
        hundredMillionYearStep ? ((hundredMillionYearStep->columns.cumulativeRadiatedEnergyJoules -
                                   lateState.cumulativeRadiatedEnergyJoules) +
                                  (hundredMillionYearStep->columns.cumulativeRadiatedEnergyCompensationJoules -
                                   lateState.cumulativeRadiatedEnergyCompensationJoules))
                               : 0.0;
    const double hundredMillionYearRadiogenicDelta =
        hundredMillionYearStep ? ((hundredMillionYearStep->columns.cumulativeRadiogenicHeatJoules -
                                   lateState.cumulativeRadiogenicHeatJoules) +
                                  (hundredMillionYearStep->columns.cumulativeRadiogenicHeatCompensationJoules -
                                   lateState.cumulativeRadiogenicHeatCompensationJoules))
                               : 0.0;
    requireSimulationCondition(
        failures,
        hundredMillionYearStep.has_value() && hundredMillionYearRadiatedDelta > 0.0 &&
            hundredMillionYearRadiogenicDelta > 0.0,
        "100 Myr 1-second Day-Time step preserves radiated and radiogenic energy deltas without ULP collapse");

    // 2. Event-specific phase-crossing refinement regression: seed-42 projectile #14 arrives at 68,321,312,887 s
    //    (2,164.972 yr) after fluid-lid solidification and must classify as a load-bearing solid crater (~25 km),
    //    matching an independent 0.25 yr thermal refinement control.
    const auto species = crustalImpacts::resolveBolideSpeciesCatalog(thermodynamics::defaultComponentLaws());
    const double escapeSpeed = std::sqrt(2.0 * initial->parameters.surfaceGravityMetersPerSecondSquared *
                                         initial->parameters.referenceRadiusMeters);
    const std::int64_t earlySpanWhole = static_cast<std::int64_t>(2500.0 * chronology::secondsPerJulianYear);
    const auto earlyStream = crustalImpacts::generateBolideImpactStreamInExactWindow(
        42U, 0LL, 0.0, earlySpanWhole, 0.0, initial->parameters.referenceRadiusMeters, escapeSpeed, species);
    requireSimulationCondition(failures, earlyStream.size() >= 14U,
                               "Seed 42 generates at least 14 bolides in first 2500 yr");
    if (earlyStream.size() < 14U) {
        return;
    }
    const auto& projectileFourteen = earlyStream[13U];
    const std::int64_t arrivalWhole = projectileFourteen.impactWholeSeconds;
    const std::uint32_t targetCell =
        world::voronoiSphere::locateVoronoiCell(*initial->grid, projectileFourteen.impactDirectionUnit);

    // Independent 0.25 yr thermal refinement control up to projectile #14's exact arrival second.
    auto refinedControl = *initial;
    const std::int64_t quarterYearWhole = chronology::secondsPerJulianYear / 4LL;
    std::int64_t cursorWhole = 0LL;
    while (cursorWhole < arrivalWhole) {
        const std::int64_t stepWhole = std::min(quarterYearWhole, arrivalWhole - cursorWhole);
        const auto evolved = columnThermal::evolveColumnThermal(
            refinedControl, time::PhysicalInterval{.beginSeconds = time::ExactSeconds{cursorWhole},
                                                   .durationSeconds = time::ExactSeconds{stepWhole}});
        requireSimulationCondition(failures, evolved.has_value(), "0.25 yr thermal refinement step succeeds");
        if (!evolved) {
            return;
        }
        cursorWhole += stepWhole;
    }
    const double refinedCrustTemperatureKelvin = refinedControl.crustTemperatureKelvin[targetCell];
    const double refinedCompetence = columnImpacts::computeColumnSolidCrustCompetence(refinedControl, targetCell);
    requireSimulationCondition(
        failures, refinedCompetence > 0.5,
        "0.25 yr thermal refinement confirms load-bearing solid crust at projectile #14 arrival");

    // Advance coupled planet right up to arrivalWhole (just before impact) and through arrivalWhole + 1 s
    // (post-impact).
    const auto beforeImpactStep = planetEvolution::advancePlanetColumns(
        *initial, time::PhysicalInterval{.beginSeconds = time::ExactSeconds{0},
                                         .durationSeconds = time::ExactSeconds{arrivalWhole}});
    const auto throughImpactStep = planetEvolution::advancePlanetColumns(
        *initial, time::PhysicalInterval{.beginSeconds = time::ExactSeconds{0},
                                         .durationSeconds = time::ExactSeconds{arrivalWhole + 1LL}});
    requireSimulationCondition(failures, beforeImpactStep.has_value() && throughImpactStep.has_value(),
                               "Coupled fluid-lid advance through seed-42 projectile #14 arrival succeeds");
    if (!beforeImpactStep || !throughImpactStep) {
        return;
    }

    const double coupledCrustTemperatureKelvin = beforeImpactStep->columns.crustTemperatureKelvin[targetCell];
    requireSimulationNear(failures, "Coupled fluid-lid crust temperature at projectile #14 vs 0.25 yr control",
                          coupledCrustTemperatureKelvin, refinedCrustTemperatureKelvin, 2.0, "K");

    bool matchedProjectileFourteenCrater = false;
    for (const auto& crater : throughImpactStep->columns.impactCraters.macroCraters) {
        const core::Vector3Double craterDirection{crater.centerDirectionX, crater.centerDirectionY,
                                                  crater.centerDirectionZ};
        const double cosineSeparation =
            core::computeDotProduct(craterDirection, projectileFourteen.impactDirectionUnit);
        const double diameterMeters = 2.0 * static_cast<double>(crater.rimRadiusMeters);
        if (cosineSeparation > 0.9999 && diameterMeters >= 20'000.0 && diameterMeters <= 30'000.0) {
            matchedProjectileFourteenCrater = true;
            break;
        }
    }
    requireSimulationCondition(
        failures, throughImpactStep->impacts.solidCrustImpactCount >= 1U && matchedProjectileFourteenCrater,
        "Seed-42 projectile #14 at 2164.972 yr forms a ~25 km load-bearing solid crater matching refined control");
}

} // namespace

int runColumnImpactsTests() {
    int failures = 0;
    checkExactVolumeConservingCraterScalingAcrossRegimes(failures);
    checkMagmaOceanAndSolidIronConstituentConservation(failures);
    checkResolvedBasinCenterEdgeVertexAndNoVanishingCraters(failures);
    checkSubResolutionCraterPlateCrackingAndSmoothSkinBlend(failures);
    checkSecondOrderRungeKuttaSemiLagrangianRigidRotationAdvection(failures);
    checkStationaryOceanicSurvivalAndResurfacingSemigroup(failures);
    checkBombardmentParallelParitySubdivisionAndHistorySemantics(failures);
    checkEvictedCraterPositiveRimVolumeBasisAccuracy(failures);
    checkMagmaOceanQuenchPhaseCouplingAndStrictFaultRejection(failures);
    checkLateEpochShortStepsAndPhaseCrossingProjectileRefinement(failures);
    return failures;
}

} // namespace derivean::simulation::test
