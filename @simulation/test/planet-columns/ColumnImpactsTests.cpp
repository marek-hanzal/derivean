// Cohesive deep-time column-impacts regression suite (7,248 lines): verifies gravity-consistent crater volume
// conservation, molten-vs-solid metallic iron constituent conservation, kinetic-energy/momentum/escaped-mass closure,
// magma-ocean Step 0 phase transition coupling, Nyquist center/edge/vertex basin excavation, O'Neill plate cracking
// newly fractured edge counting and fracture history emission, smooth shock-skin continuity, >120 deg 1T==4T RK2
// rigid-rotation advection, dt-independent physical resurfacing, strict malformed catalog & zero-capacity rejection,
// Stage 1/2 eviction, and volume-conserving physical crater aftermath morphology & gardened regolith continuity.
#include "SimulationTestSupport.hpp"

#include "chronology/constant/JulianTime.hpp"
#include "column-atmosphere/constant/ColumnAtmosphereConstants.hpp"
#include "column-atmosphere/fn/AtmosphericRadiativeTransfer.hpp"
#include "column-atmosphere/fn/VolatileSaturationLaws.hpp"
#include "column-erosion/fn/EvolveColumnSurfaceErosion.hpp"
#include "column-flexure/fn/EvolveColumnFlexure.hpp"
#include "column-impacts/fn/ApplyColumnImpactBasin.hpp"
#include "column-impacts/fn/EvolveColumnImpacts.hpp"
#include "column-impacts/fn/EvolveMacroCraterCatalog.hpp"
#include "column-impacts/fn/SampleColumnImpactProperties.hpp"
#include "column-thermal/fn/EvolveColumnThermal.hpp"
#include "crustal-impacts/fn/BolideImpactPhysics.hpp"
#include "crustal-impacts/fn/BuildImpactCraterSpatialIndex.hpp"
#include "crustal-impacts/fn/EvaluateBolideAtmosphericEntry.hpp"
#include "crustal-impacts/fn/EvaluateCraterAftermathMorphology.hpp"
#include "crustal-impacts/fn/EvaluateImpactCraterCatalog.hpp"
#include "crustal-impacts/fn/EvaluateImpactGardenedRegolith.hpp"
#include "crustal-impacts/fn/GardenedRegolithInternal.hpp"
#include "crustal-impacts/fn/GenerateBolideImpactStream.hpp"
#include "crustal-impacts/fn/MaterialCoordinateMapping.hpp"
#include "crustal-impacts/fn/PrepareRegionalImpactCraterSet.hpp"
#include "history/schema/HistoryEventRecord.hpp"
#include "history/service/CausalHistoryLedger.hpp"
#include "planet-chronology/constant/PlanetGenerationTime.hpp"
#include "planet-columns/SeedPlanetColumnStratigraphyTestHelper.hpp"
#include "planet-columns/constant/PlanetColumnConstants.hpp"
#include "planet-columns/fn/ColumnEdgeDamage.hpp"
#include "planet-columns/fn/ColumnEnthalpy.hpp"
#include "planet-columns/fn/ColumnIsostasy.hpp"
#include "planet-columns/fn/PlanetColumnBalance.hpp"
#include "planet-columns/fn/SyncPlanetColumnStratigraphy.hpp"
#include "planet-evolution/fn/AdvancePlanetColumns.hpp"
#include "planet-evolution/fn/InitializePlanetEvolution.hpp"
#include "rheology/fn/MeltMobility.hpp"
#include "rheology/fn/ShearViscosity.hpp"
#include "thermodynamics/constant/CrustalMaterialEquationsOfState.hpp"
#include "thermodynamics/constant/MaterialEquationsOfState.hpp"
#include "thermodynamics/fn/ComponentLaws.hpp"
#include "thermodynamics/fn/MaterialEvaluation.hpp"
#include "vector/fn/Vector3DoubleOperations.hpp"
#include "voronoi-sphere/fn/BuildVoronoiSphereGrid.hpp"
#include "work-queue/service/WorkQueue.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <cstring>
#include <numbers>
#include <thread>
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
        planetColumns::seedColumnStratigraphyFromBulkScalars(columns, index);
        columns.relaxedCrustalMassPerAreaKilogramsPerSquareMeter[index] = totalCrustMass / area;
        columns.crustTemperatureKelvin[index] = crustBulkTemperatureKelvin;
        columns.crustInternalEnergyJoules[index] =
            totalCrustMass *
            planetColumns::crustSpecificEnthalpyJoulesPerKilogram(crustBulkTemperatureKelvin, felsicFraction);
        columns.surfaceTemperatureKelvin[index] = surfaceTemperatureKelvin;
        columns.surfaceLiquidFraction[index] = 0.0;
        columns.lithosphereThicknessMeters[index] = lithosphereThicknessMeters;
        columns.crustAgeSeconds[index] = crustAgeMillionsOfYears * 1.0e6 * chronology::secondsPerJulianYear;
        columns.mantleTemperatureKelvin[index] = 1600.0;
        columns.mantleInternalEnergyJoules[index] = columns.mantleMassKilograms[index] * mantleSpecificHeat * 1600.0;
        columns.brittleDamage[index] = 0.0;
    }
    columnImpacts::initializeColumnImpactCatalog(columns);
    planetColumns::computeColumnIsostasy(columns);
}

void commitSummaryLedgers(planetColumns::PlanetColumns& columns,
                          const columnImpacts::ColumnImpactStepSummary& summary) noexcept {
    auto& ledger = columns.bolideLedger;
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
    parameters.enableAtmosphere = false;
    auto state = planetEvolution::initializePlanetColumns(parameters);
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
    auto solidState = planetEvolution::initializePlanetColumns(parameters);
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
    parameters.enableAtmosphere = false;
    auto baseState = planetEvolution::initializePlanetColumns(parameters);
    requireSimulationCondition(failures, baseState.has_value(),
                               "L6 initializes for Nyquist resolved impact basin test");
    if (!baseState) {
        return;
    }

    // Mature cold cratonic lithosphere (unified H_L = 180 km enclosing 37 km crust + 120 km sub-Moho keel).
    configureColdSolidPlanetColumns(*baseState, 30'000.0, 7'000.0, 280.0, 180'000.0);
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
                time::PhysicalInterval{
                    .beginSeconds =
                        time::ExactSeconds{static_cast<std::int64_t>(chronology::planetGenerationEnd.epochSeconds)},
                    .durationSeconds =
                        time::ExactSeconds{static_cast<std::int64_t>(1.0e6 * chronology::secondsPerJulianYear)}},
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
    parameters.enableAtmosphere = false;
    auto state = planetEvolution::initializePlanetColumns(parameters);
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
    std::uint32_t expectedFracturedEdgeCount = 0U;
    for (std::size_t edgeIndex = 0U; edgeIndex < state->edgeCount(); ++edgeIndex) {
        if (planetColumns::evaluateColumnEdgeDamage(*state, edgeIndex) >= 0.50) {
            ++expectedFracturedEdgeCount;
        }
    }
    requireSimulationCondition(failures,
                               giantSummary.plateCrackingImpactCount == 1U &&
                                   giantSummary.newlyFracturedEdgeCount == expectedFracturedEdgeCount &&
                                   expectedFracturedEdgeCount > 0U && maximumDamageAfterGiant > 0.2 &&
                                   maximumDamageAfterGiant <= planetColumns::maximumBrittleDamageValue,
                               "O'Neill-gated giant impact counts unique newly fractured edges crossing derived "
                               "geometric pair damage >= 0.50");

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

    // 4. Exposed thin-lid smooth skin heating across phi = 0.399 vs 0.401, giant shock-melting skin flash on a cold
    //    80 km continent, and surface-accessibility gating of crater viscous relaxation (deep lower-crustal melt
    //    beneath a cool 285 K, 80 km continent keeps cold solid creep rather than collapsing viscosity by ~20 orders).
    {
        auto exposedLow = *state;
        auto exposedHigh = *state;
        exposedLow.lithosphereThicknessMeters[probeCell] = 1'500.0;
        exposedHigh.lithosphereThicknessMeters[probeCell] = 1'500.0;
        exposedLow.surfaceTemperatureKelvin[probeCell] = 300.0;
        exposedHigh.surfaceTemperatureKelvin[probeCell] = 300.0;
        exposedLow.crustInternalEnergyJoules[probeCell] =
            crustMass * planetColumns::crustSpecificEnthalpyJoulesPerKilogram(lowerTemperatureKelvin, felsicFraction);
        exposedHigh.crustInternalEnergyJoules[probeCell] =
            crustMass * planetColumns::crustSpecificEnthalpyJoulesPerKilogram(upperTemperatureKelvin, felsicFraction);
        columnImpacts::refreshColumnThermalStateAfterImpact(exposedLow, probeCell, 1.0e18, 0.0);
        columnImpacts::refreshColumnThermalStateAfterImpact(exposedHigh, probeCell, 1.0e18, 0.0);
        const double exposedSkinJumpKelvin =
            std::abs(exposedHigh.surfaceTemperatureKelvin[probeCell] - exposedLow.surfaceTemperatureKelvin[probeCell]);

        auto giantShockContinent = *state;
        giantShockContinent.lithosphereThicknessMeters[probeCell] = 80'000.0;
        giantShockContinent.surfaceTemperatureKelvin[probeCell] = 285.0;
        const double coldEnthalpy =
            crustMass * planetColumns::crustSpecificEnthalpyJoulesPerKilogram(600.0, felsicFraction);
        const double moltenTemperatureKelvin =
            phase.solidusTemperatureKelvin + 0.65 * (phase.liquidusTemperatureKelvin - phase.solidusTemperatureKelvin);
        const double moltenEnthalpy =
            crustMass * planetColumns::crustSpecificEnthalpyJoulesPerKilogram(moltenTemperatureKelvin, felsicFraction);
        const double giantShockHeatJoules = moltenEnthalpy - coldEnthalpy;
        giantShockContinent.crustInternalEnergyJoules[probeCell] = moltenEnthalpy;
        columnImpacts::refreshColumnThermalStateAfterImpact(giantShockContinent, probeCell, giantShockHeatJoules, 0.0);

        auto relaxationPlanet = *state;
        configureColdSolidPlanetColumns(relaxationPlanet, 35'000.0, 0.0, 285.0, 80'000.0);
        relaxationPlanet.crustTemperatureKelvin[probeCell] = 1150.0;
        relaxationPlanet.surfaceLiquidFraction[probeCell] = 0.0;
        constexpr double craterDiameterMeters = 20'000.0;
        const double solidRatePerSecond = columnImpacts::computeColumnCraterViscousRelaxationRatePerSecond(
            relaxationPlanet, probeCell, craterDiameterMeters, gravity);
        relaxationPlanet.surfaceLiquidFraction[probeCell] = 0.45;
        const double deepMeltContinentRatePerSecond = columnImpacts::computeColumnCraterViscousRelaxationRatePerSecond(
            relaxationPlanet, probeCell, craterDiameterMeters, gravity);
        relaxationPlanet.lithosphereThicknessMeters[probeCell] = 1'500.0;
        const double exposedThinMoltenRatePerSecond = columnImpacts::computeColumnCraterViscousRelaxationRatePerSecond(
            relaxationPlanet, probeCell, craterDiameterMeters, gravity);
        requireSimulationCondition(
            failures,
            exposedLow.surfaceTemperatureKelvin[probeCell] > 500.0 && exposedSkinJumpKelvin < 25.0 &&
                giantShockContinent.surfaceTemperatureKelvin[probeCell] > 1000.0 && solidRatePerSecond > 0.0 &&
                deepMeltContinentRatePerSecond == solidRatePerSecond &&
                exposedThinMoltenRatePerSecond > 1.0e10 * deepMeltContinentRatePerSecond,
            "Exposed thin-lid and giant shock melting heat smoothly while deep lower-crustal melt under a cool 80 km "
            "continent preserves cold solid crater viscous relaxation");
    }
}

void checkSecondOrderRungeKuttaSemiLagrangianRigidRotationAdvection(int& failures) {
    planetColumns::PlanetParameters parameters{};
    parameters.seed = 42U;
    parameters.subdivisionLevel = 4U;
    parameters.mixingAmplitude = 0.0;
    parameters.uniformInsolationControl = true;
    parameters.enableAtmosphere = false;
    parameters.enableBolideBombardment = false;
    auto state = planetEvolution::initializePlanetColumns(parameters);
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
    parameters.enableAtmosphere = false;
    parameters.enableBolideBombardment = false;
    auto initial = planetEvolution::initializePlanetColumns(parameters);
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
    auto initial = planetEvolution::initializePlanetColumns(parameters);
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
    parameters.enableAtmosphere = false;
    auto initial = planetEvolution::initializePlanetColumns(parameters);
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

    // 3. Strict catalog validation: NaN burial depth, descending history knot, and zero crater direction fail.
    auto nanBurialState = *initial;
    nanBurialState.impactCraters.cellImpactBurialDepthMeters[0U] = std::numeric_limits<float>::quiet_NaN();
    requireSimulationCondition(failures, !planetColumns::validatePlanetColumnsState(nanBurialState).has_value(),
                               "Validator rejects NaN burial depth");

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

    auto negativeBurialDepth = *initial;
    negativeBurialDepth.impactCraters.cellImpactBurialDepthMeters[0U] = -1.0F;
    requireSimulationCondition(failures, !planetColumns::validatePlanetColumnsState(negativeBurialDepth).has_value(),
                               "Validator rejects negative burial depth");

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
    parameters.enableAtmosphere = false;
    auto initial = planetEvolution::initializePlanetColumns(parameters);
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

    const auto projectileFourteenTarget =
        columnImpacts::sampleColumnImpactTargetProperties(beforeImpactStep->columns, targetCell, escapeSpeed);
    const double expectedProjectileFourteenDiameterMeters =
        crustalImpacts::computeBolideImpactResponse(projectileFourteen, projectileFourteenTarget)
            .finalRimDiameterMeters;
    bool matchedProjectileFourteenCrater = false;
    for (const auto& crater : throughImpactStep->columns.impactCraters.macroCraters) {
        const core::Vector3Double craterDirection{crater.centerDirectionX, crater.centerDirectionY,
                                                  crater.centerDirectionZ};
        const double cosineSeparation =
            core::computeDotProduct(craterDirection, projectileFourteen.impactDirectionUnit);
        const double diameterMeters = 2.0 * static_cast<double>(crater.rimRadiusMeters);
        if (cosineSeparation > 0.9999 && expectedProjectileFourteenDiameterMeters > 0.0 &&
            std::abs(diameterMeters - expectedProjectileFourteenDiameterMeters) <=
                0.15 * expectedProjectileFourteenDiameterMeters) {
            matchedProjectileFourteenCrater = true;
            break;
        }
    }
    requireSimulationCondition(
        failures, throughImpactStep->impacts.solidCrustImpactCount >= 1U && matchedProjectileFourteenCrater,
        "Seed-42 projectile #14 at 2164.972 yr forms a ~25 km load-bearing solid crater matching refined control");
}

void checkCraterAftermathMorphologyVolumeAndGardenedRegolith(int& failures) {
    // 1. Exact analytical zero-net-volume radial kernel & multi-seed (32 seeds) angular cleaved rock block balance.
    double radialKernelIntegral = 0.0;
    constexpr std::uint32_t radialSampleCount = 128U;
    for (std::uint32_t sampleIndex = 0U; sampleIndex < radialSampleCount; ++sampleIndex) {
        const double radius = (static_cast<double>(sampleIndex) + 0.5) / static_cast<double>(radialSampleCount);
        radialKernelIntegral += crustalImpacts::evaluateZeroNetVolumeRadialKernel(radius * radius, 0.48) * radius /
                                static_cast<double>(radialSampleCount);
    }
    requireSimulationNear(failures, "Zero-net-volume radial kernel polar integral", radialKernelIntegral, 0.0, 1.0e-4,
                          "dimensionless");
    requireSimulationNear(failures, "Zero-net-volume radial kernel center peak",
                          crustalImpacts::evaluateZeroNetVolumeRadialKernel(0.0, 0.48), 1.0, 1.0e-12, "dimensionless");
    requireSimulationCondition(failures, crustalImpacts::evaluateZeroNetVolumeRadialKernel(1.0, 0.48) == 0.0,
                               "Zero-net-volume radial kernel vanishes identically at support edge");

    double worstRelativeBlockVolumeError = 0.0;
    double meanRelativeBlockVolumeError = 0.0;
    double worstBoundaryValue = 0.0;
    constexpr std::uint32_t blockSeedCount = 32U;
    constexpr std::uint32_t gridSide = 64U;
    const double cellStep = 2.0 / static_cast<double>(gridSide);
    const double cellArea = cellStep * cellStep;
    for (std::uint32_t seedIndex = 0U; seedIndex < blockSeedCount; ++seedIndex) {
        const std::uint64_t seed = crustalImpacts::advanceDeterministicImpactHash(
            0x123456789ABCDEF0ULL ^ (static_cast<std::uint64_t>(seedIndex) * 0x9E3779B97F4A7C15ULL));
        double blockNetVolume = 0.0;
        double blockPositiveVolume = 0.0;
        for (std::uint32_t row = 0U; row < gridSide; ++row) {
            const double coordinateY = -1.0 + (static_cast<double>(row) + 0.5) * cellStep;
            for (std::uint32_t column = 0U; column < gridSide; ++column) {
                const double coordinateX = -1.0 + (static_cast<double>(column) + 0.5) * cellStep;
                double heightFactor = 0.0;
                double interior = 0.0;
                crustalImpacts::evaluateAngularCleavedBlockKernel(coordinateX, coordinateY, 0.46, seed, heightFactor,
                                                                  interior);
                blockNetVolume += heightFactor * cellArea;
                if (heightFactor > 0.0) {
                    blockPositiveVolume += heightFactor * cellArea;
                }
            }
        }
        const double relativeError = blockPositiveVolume > 0.0 ? (blockNetVolume / blockPositiveVolume) : 1.0;
        worstRelativeBlockVolumeError = std::max(worstRelativeBlockVolumeError, std::abs(relativeError));
        meanRelativeBlockVolumeError += relativeError / static_cast<double>(blockSeedCount);
        for (std::uint32_t rayIndex = 0U; rayIndex < 32U; ++rayIndex) {
            const double angle = (2.0 * std::numbers::pi * static_cast<double>(rayIndex)) / 32.0;
            double edgeHeight = 0.0;
            double edgeInterior = 0.0;
            crustalImpacts::evaluateAngularCleavedBlockKernel(0.999999 * std::cos(angle), 0.999999 * std::sin(angle),
                                                              0.46, seed, edgeHeight, edgeInterior);
            worstBoundaryValue = std::max(worstBoundaryValue, std::abs(edgeHeight));
        }
    }
    requireSimulationCondition(
        failures,
        worstRelativeBlockVolumeError < 0.015 && std::abs(meanRelativeBlockVolumeError) < 0.005 &&
            worstBoundaryValue < 1.0e-6,
        "32-seed angular cleaved rock blocks balance 2D volume (< 1.5% worst, < 0.5% mean) with zero edge cliff");

    // 2. Non-axisymmetry, pullback-Jacobian volume conservation (< 0.3%), secondary-pit azimuth continuity, burial
    //    continuity across 0+ and effectiveExcavation+, advection invariance, and live ejecta-scale conservation.
    constexpr double gravity = crustalImpacts::earthReferenceSurfaceGravityMetersPerSecondSquared;
    const auto verifyAftermathCrater = [&](double diameterMeters, double impactAngleRadians,
                                           bool checkVerticalNonAxisymmetry) {
        const auto dimensions = crustalImpacts::computeVolumeConservingCraterDimensions(diameterMeters, gravity);
        const core::Vector3Double birthDirection{0.0, 1.0, 0.0};
        const crustalImpacts::ImpactCraterRecord crater{
            .centerDirectionX = 0.0F,
            .centerDirectionY = 1.0F,
            .centerDirectionZ = 0.0F,
            .rimRadiusMeters = static_cast<float>(dimensions.rimRadiusMeters),
            .excavationDepthMeters = static_cast<float>(dimensions.excavationDepthMeters),
            .rimHeightMeters = static_cast<float>(dimensions.rimHeightMeters),
            .centralUpliftHeightMeters = static_cast<float>(dimensions.centralUpliftHeightMeters),
            .complexityBlend = static_cast<float>(dimensions.complexityBlend),
            .impactAngleRadians = static_cast<float>(impactAngleRadians),
            .impactAzimuthRadians = 0.73F,
            .morphologySeed = crustalImpacts::computeImmutableBirthMorphologySeed(
                birthDirection, dimensions.rimRadiusMeters, impactAngleRadians, 0.73),
        };
        const auto geometry = crustalImpacts::prepareObliqueCraterGeometry(crater);

        if (checkVerticalNonAxisymmetry) {
            double minimumRimElevation = 1.0e9;
            double maximumRimElevation = -1.0e9;
            for (std::uint32_t sampleIndex = 0U; sampleIndex < 64U; ++sampleIndex) {
                const double angle = (2.0 * std::numbers::pi * static_cast<double>(sampleIndex)) / 64.0;
                const auto rimSample = crustalImpacts::evaluateCraterAftermathProfileWithGeometry(
                    crater, geometry, dimensions.rimRadiusMeters * std::cos(angle),
                    dimensions.rimRadiusMeters * std::sin(angle), gravity);
                minimumRimElevation = std::min(minimumRimElevation, rimSample.elevationDeltaMeters);
                maximumRimElevation = std::max(maximumRimElevation, rimSample.elevationDeltaMeters);
            }
            requireSimulationCondition(failures,
                                       (maximumRimElevation - minimumRimElevation) > 0.25 * dimensions.rimHeightMeters,
                                       "Vertical 90-degree crater exhibits polygonal rim irregularity around azimuth");
            const auto verifyFiniteDifferenceSlopes = [&](double probeAlongMeters, double probeCrossMeters) {
                const auto slopeProbe = crustalImpacts::evaluateCraterAftermathProfileWithGeometry(
                    crater, geometry, probeAlongMeters, probeCrossMeters, gravity);
                constexpr double stepMeters = 2.0e-3;
                const double elevationPlusX =
                    crustalImpacts::evaluateCraterAftermathProfileWithGeometry(
                        crater, geometry, probeAlongMeters + stepMeters, probeCrossMeters, gravity, 1.0, false)
                        .elevationDeltaMeters;
                const double elevationMinusX =
                    crustalImpacts::evaluateCraterAftermathProfileWithGeometry(
                        crater, geometry, probeAlongMeters - stepMeters, probeCrossMeters, gravity, 1.0, false)
                        .elevationDeltaMeters;
                const double elevationPlusY =
                    crustalImpacts::evaluateCraterAftermathProfileWithGeometry(
                        crater, geometry, probeAlongMeters, probeCrossMeters + stepMeters, gravity, 1.0, false)
                        .elevationDeltaMeters;
                const double elevationMinusY =
                    crustalImpacts::evaluateCraterAftermathProfileWithGeometry(
                        crater, geometry, probeAlongMeters, probeCrossMeters - stepMeters, gravity, 1.0, false)
                        .elevationDeltaMeters;
                const double finiteAlongSlope = (elevationPlusX - elevationMinusX) / (2.0 * stepMeters);
                const double finiteCrossSlope = (elevationPlusY - elevationMinusY) / (2.0 * stepMeters);
                requireSimulationNear(failures, "Aftermath downrange slope matches independent central difference",
                                      slopeProbe.downrangeSlopeMetersPerMeter, finiteAlongSlope, 1.0e-2, "m/m");
                requireSimulationNear(failures, "Aftermath crossrange slope matches independent central difference",
                                      slopeProbe.crossrangeSlopeMetersPerMeter, finiteCrossSlope, 1.0e-2, "m/m");
            };
            verifyFiniteDifferenceSlopes(66.0, 0.0);
            verifyFiniteDifferenceSlopes(50.0, 18.0);

            // Codex P1 #1 exact repro: flooded simple crater floor stays strictly level across azimuth (zero warp).
            auto floodedSimple = crater;
            floodedSimple.burialFillMeters = 10.0F;
            const auto floodedA = crustalImpacts::evaluateCraterAftermathProfileWithGeometry(
                floodedSimple, geometry, 16.2 * std::cos(1.4), 16.2 * std::sin(1.4), gravity, 1.0, false);
            const auto floodedB = crustalImpacts::evaluateCraterAftermathProfileWithGeometry(
                floodedSimple, geometry, 16.2 * std::cos(2.1), 16.2 * std::sin(2.1), gravity, 1.0, false);
            requireSimulationNear(failures, "Flooded 120 m crater floor stays strictly level across azimuth",
                                  floodedA.elevationDeltaMeters, floodedB.elevationDeltaMeters, 1.0e-5, "m");
            requireSimulationNear(failures, "Flooded 120 m crater floor matches exact analytical flood level",
                                  floodedA.elevationDeltaMeters, -dimensions.excavationDepthMeters + 10.0, 1.0e-3, "m");
        } else {
            // Local P1 #1 & P3 #5 exact repros: complex crater floor never plunges > 1.12x depth and 50%/85%/90%
            // mare-flooded floors (including u = 0.85 inner wall at 90% flood) stay strictly level without leakage.
            const double effectiveComplexDepth =
                dimensions.excavationDepthMeters *
                (geometry.isElliptical ? (geometry.semiMinorAxisMeters / geometry.rimRadiusMeters) : 1.0);
            double minimumUnburiedInterior = 0.0;
            for (int radiusPercent = 15; radiusPercent <= 45; radiusPercent += 5) {
                const double radiusFraction = 0.01 * static_cast<double>(radiusPercent);
                for (int angleIndex = 0; angleIndex < 16; ++angleIndex) {
                    const double angle = (2.0 * std::numbers::pi * static_cast<double>(angleIndex)) / 16.0;
                    const auto interiorSample = crustalImpacts::evaluateCraterAftermathProfileWithGeometry(
                        crater, geometry, radiusFraction * geometry.semiMajorAxisMeters * std::cos(angle),
                        radiusFraction * geometry.semiMinorAxisMeters * std::sin(angle), gravity, 1.0, false);
                    minimumUnburiedInterior = std::min(minimumUnburiedInterior, interiorSample.elevationDeltaMeters);
                }
            }
            requireSimulationCondition(failures, minimumUnburiedInterior >= -1.12 * effectiveComplexDepth,
                                       "Unburied complex crater interior avoids radial-Jacobian floor trenching");

            for (const double floodFraction : {0.50, 0.85, 0.90}) {
                auto floodedComplex = crater;
                const double floodMeters = floodFraction * effectiveComplexDepth;
                floodedComplex.burialFillMeters = static_cast<float>(floodMeters);
                const double expectedFloodLevel = -effectiveComplexDepth + floodMeters;
                double maximumFloodDeviation = 0.0;
                const std::array<double, 4U> probeRadii = floodFraction >= 0.89
                                                              ? std::array<double, 4U>{0.20, 0.35, 0.55, 0.68}
                                                              : std::array<double, 4U>{0.18, 0.28, 0.38, 0.44};
                for (const double probeRadius : probeRadii) {
                    for (int angleIndex = 0; angleIndex < 16; ++angleIndex) {
                        const double angle = (2.0 * std::numbers::pi * static_cast<double>(angleIndex)) / 16.0;
                        const auto floodSample = crustalImpacts::evaluateCraterAftermathProfileWithGeometry(
                            floodedComplex, geometry, probeRadius * geometry.semiMajorAxisMeters * std::cos(angle),
                            probeRadius * geometry.semiMinorAxisMeters * std::sin(angle), gravity, 1.0, false);
                        maximumFloodDeviation = std::max(
                            maximumFloodDeviation, std::abs(floodSample.elevationDeltaMeters - expectedFloodLevel));
                    }
                }
                requireSimulationCondition(
                    failures, maximumFloodDeviation < 0.5,
                    "Mare-flooded 20 km complex crater lake stays level without warp or rim-crest leakage");
            }

            // Codex P1 #1 & P3: shallow 1 m, 5 m, 10 m flooding on 20 km oblique complex crater must NEVER dip below
            // the lava lake level, adds strictly positive monotonic fill volume (integrated as flooded - unburied at
            // identical grid points so it is refinement-invariant), and clears exposedOpticalExcavationDepthMeters on
            // submerged floors (Codex P2 #4).
            double previousAddedLavaVolume = 0.0;
            for (const double shallowFloodMeters : {1.0, 5.0, 10.0}) {
                auto shallowCrater = crater;
                shallowCrater.burialFillMeters = static_cast<float>(shallowFloodMeters);
                const double expectedFloodLevel = -effectiveComplexDepth + shallowFloodMeters;
                double minimumFloodHeight = 1.0e9;
                double maximumSubmergedOpticalDepth = 0.0;
                for (const auto& [probeAlong, probeCross] :
                     std::array<std::pair<double, double>, 2U>{{{4242.14, -1888.72}, {4669.25, -203.86}}}) {
                    const auto sample = crustalImpacts::evaluateCraterAftermathProfileWithGeometry(
                        shallowCrater, geometry, probeAlong, probeCross, gravity, 1.0, false);
                    minimumFloodHeight = std::min(minimumFloodHeight, sample.elevationDeltaMeters);
                    if (shallowFloodMeters >= 5.0) {
                        maximumSubmergedOpticalDepth =
                            std::max(maximumSubmergedOpticalDepth, sample.exposedOpticalExcavationDepthMeters);
                    }
                }
                double addedLavaFillVolume = 0.0;
                constexpr std::uint32_t floodRadialBins = 96U;
                constexpr std::uint32_t floodAzimuthBins = 96U;
                const double floodRadialStep = geometry.outerMultiple / static_cast<double>(floodRadialBins);
                const double floodAzimuthStep = (2.0 * std::numbers::pi) / static_cast<double>(floodAzimuthBins);
                for (std::uint32_t radialIndex = 0U; radialIndex < floodRadialBins; ++radialIndex) {
                    const double radius = (static_cast<double>(radialIndex) + 0.5) * floodRadialStep;
                    const double area = geometry.rimRadiusMeters * geometry.rimRadiusMeters * radius * floodRadialStep *
                                        floodAzimuthStep;
                    for (std::uint32_t azimuthIndex = 0U; azimuthIndex < floodAzimuthBins; ++azimuthIndex) {
                        const double angle = (static_cast<double>(azimuthIndex) + 0.5) * floodAzimuthStep;
                        const double downrange = radius * geometry.semiMajorAxisMeters * std::cos(angle);
                        const double crossrange = radius * geometry.semiMinorAxisMeters * std::sin(angle);
                        const auto floodedSample = crustalImpacts::evaluateCraterAftermathProfileWithGeometry(
                            shallowCrater, geometry, downrange, crossrange, gravity, 1.0, false);
                        const auto unburiedSample = crustalImpacts::evaluateCraterAftermathProfileWithGeometry(
                            crater, geometry, downrange, crossrange, gravity, 1.0, false);
                        addedLavaFillVolume +=
                            (floodedSample.elevationDeltaMeters - unburiedSample.elevationDeltaMeters) * area;
                        if (radius < 0.85) {
                            minimumFloodHeight = std::min(minimumFloodHeight, floodedSample.elevationDeltaMeters);
                        }
                    }
                }
                requireSimulationCondition(failures, minimumFloodHeight >= expectedFloodLevel - 1.0e-5,
                                           "Shallow 1/5/10 m mare flooding never dips below analytical flood surface");
                requireSimulationCondition(
                    failures, addedLavaFillVolume > 0.0 && addedLavaFillVolume > previousAddedLavaVolume,
                    "Shallow 1/5/10 m mare flooding adds strictly positive monotonic lava fill volume vs V(0)");
                if (shallowFloodMeters >= 5.0) {
                    requireSimulationCondition(
                        failures, maximumSubmergedOpticalDepth < 1.0e-6,
                        "Submerged flooded crater floor emits zero exposed optical excavation darkening");
                }
                previousAddedLavaVolume = addedLavaFillVolume;
            }

            // Codex P2 #5: small degraded crater (D = 50 m, degradation = 0.95 -> totalRelief < 1.0 m) fades ALL
            // optical channels smoothly to zero as burialFill -> totalRelief (no max(totalRelief, 1.0) cliff).
            const auto smallDimensions = crustalImpacts::computeVolumeConservingCraterDimensions(50.0, gravity);
            crustalImpacts::ImpactCraterRecord degradedSmallCrater{};
            degradedSmallCrater.centerDirectionY = 1.0F;
            degradedSmallCrater.rimRadiusMeters = static_cast<float>(smallDimensions.rimRadiusMeters);
            degradedSmallCrater.excavationDepthMeters = static_cast<float>(smallDimensions.excavationDepthMeters);
            degradedSmallCrater.rimHeightMeters = static_cast<float>(smallDimensions.rimHeightMeters);
            degradedSmallCrater.impactAngleRadians = static_cast<float>(0.5 * std::numbers::pi);
            degradedSmallCrater.degradationFraction = 0.95F;
            degradedSmallCrater.morphologySeed = 0x55AA33CC11EE7799ULL;
            const double smallTotalRelief =
                (smallDimensions.excavationDepthMeters + smallDimensions.rimHeightMeters) * 0.05;
            degradedSmallCrater.burialFillMeters = static_cast<float>(smallTotalRelief - 1.0e-3);
            const auto smallGeometry = crustalImpacts::prepareObliqueCraterGeometry(degradedSmallCrater);
            const auto justBeforeFullBurial = crustalImpacts::evaluateCraterAftermathProfileWithGeometry(
                degradedSmallCrater, smallGeometry, 0.70 * smallGeometry.rimRadiusMeters, 0.0, gravity, 1.0, false);
            degradedSmallCrater.burialFillMeters = static_cast<float>(smallTotalRelief + 1.0e-3);
            const auto justAfterFullBurial = crustalImpacts::evaluateCraterAftermathProfileWithGeometry(
                degradedSmallCrater, smallGeometry, 0.70 * smallGeometry.rimRadiusMeters, 0.0, gravity, 1.0, false);
            requireSimulationCondition(
                failures,
                justBeforeFullBurial.wallTalusFraction < 0.01 && justBeforeFullBurial.boulderCoverage < 0.01 &&
                    justBeforeFullBurial.brecciaDamageBoost < 0.01 && justAfterFullBurial.wallTalusFraction == 0.0 &&
                    justAfterFullBurial.elevationDeltaMeters == 0.0,
                "Sub-meter remaining-relief degraded crater vanishes optically without jump at full burial");
        }

        // Local P2 #3 & Codex P2 #4: ejectaThicknessMeters is continuous across u = 0.96 & 0.94*outer at scale = 0.15.
        double maximumScaledEjectaStep = 0.0;
        const std::array<double, 2U> ejectaCenters{0.96, 0.94 * geometry.outerMultiple};
        for (const double centerFraction : ejectaCenters) {
            double previousThickness = -1.0;
            for (int stepIndex = -10; stepIndex <= 10; ++stepIndex) {
                const double radiusFraction = centerFraction + 0.001 * static_cast<double>(stepIndex);
                const auto scaledProbe = crustalImpacts::evaluateCraterAftermathProfileWithGeometry(
                    crater, geometry, radiusFraction * geometry.semiMajorAxisMeters, 0.0, gravity, 0.15, false);
                if (previousThickness >= 0.0) {
                    maximumScaledEjectaStep = std::max(maximumScaledEjectaStep,
                                                       std::abs(scaledProbe.ejectaThicknessMeters - previousThickness));
                }
                previousThickness = scaledProbe.ejectaThicknessMeters;
            }
        }
        requireSimulationCondition(
            failures, maximumScaledEjectaStep < 0.05 * dimensions.rimHeightMeters,
            "Live positiveEjectaVolumeScale=0.15 keeps ejectaThicknessMeters continuous across apron boundaries");

        // Codex P2 #6: boulders and wall talus fade smoothly to near-zero as degradation -> 1.0 (no retirement pop).
        auto retiringCrater = crater;
        retiringCrater.degradationFraction = 0.999F;
        double maximumRetiringOptical = 0.0;
        for (const double probeRadius : {0.55, 0.78, 1.05, 1.35}) {
            for (int angleIndex = 0; angleIndex < 12; ++angleIndex) {
                const double angle = (2.0 * std::numbers::pi * static_cast<double>(angleIndex)) / 12.0;
                const auto retiringSample = crustalImpacts::evaluateCraterAftermathProfileWithGeometry(
                    retiringCrater, geometry, probeRadius * geometry.semiMajorAxisMeters * std::cos(angle),
                    probeRadius * geometry.semiMinorAxisMeters * std::sin(angle), gravity, 1.0, false);
                maximumRetiringOptical = std::max(
                    {maximumRetiringOptical, retiringSample.boulderCoverage, retiringSample.wallTalusFraction});
            }
        }
        requireSimulationCondition(failures, maximumRetiringOptical < 0.01,
                                   "Degraded crater boulders and wall talus fade smoothly to zero before retirement");

        // Exact pullback-Jacobian 2D volume conservation for both unscaled (1.0) and live scaled (0.45) ejecta.
        constexpr std::uint32_t radialBins = 128U;
        constexpr std::uint32_t azimuthBins = 128U;
        const double radialStep = geometry.outerMultiple / static_cast<double>(radialBins);
        const double azimuthStep = (2.0 * std::numbers::pi) / static_cast<double>(azimuthBins);
        const double smoothPositiveRimVolume =
            crustalImpacts::computeCraterPositiveRimVolumeCubicMeters(crater, gravity);
        double signedVolume = 0.0;
        double scaledSignedVolume = 0.0;
        double maximumBoulderCoverage = 0.0;
        double maximumRayIntensity = 0.0;
        constexpr double liveRimScale = 0.45;
        for (std::uint32_t radialIndex = 0U; radialIndex < radialBins; ++radialIndex) {
            const double normalizedRadius = (static_cast<double>(radialIndex) + 0.5) * radialStep;
            const double areaElement =
                geometry.rimRadiusMeters * geometry.rimRadiusMeters * normalizedRadius * radialStep * azimuthStep;
            for (std::uint32_t azimuthIndex = 0U; azimuthIndex < azimuthBins; ++azimuthIndex) {
                const double angle = (static_cast<double>(azimuthIndex) + 0.5) * azimuthStep;
                const double downrange = normalizedRadius * geometry.semiMajorAxisMeters * std::cos(angle);
                const double crossrange = normalizedRadius * geometry.semiMinorAxisMeters * std::sin(angle);
                const auto sample = crustalImpacts::evaluateCraterAftermathProfileWithGeometry(
                    crater, geometry, downrange, crossrange, gravity, 1.0);
                const auto scaledSample = crustalImpacts::evaluateCraterAftermathProfileWithGeometry(
                    crater, geometry, downrange, crossrange, gravity, liveRimScale);
                signedVolume += sample.elevationDeltaMeters * areaElement;
                scaledSignedVolume += scaledSample.elevationDeltaMeters * areaElement;
                maximumBoulderCoverage = std::max(maximumBoulderCoverage, sample.boulderCoverage);
                maximumRayIntensity = std::max(maximumRayIntensity, sample.ejectaRayIntensity);
            }
        }
        const double expectedScaledSignedVolume = (liveRimScale - 1.0) * smoothPositiveRimVolume;
        requireSimulationCondition(
            failures,
            smoothPositiveRimVolume > 0.0 && std::abs(signedVolume) < 0.003 * smoothPositiveRimVolume &&
                std::abs(scaledSignedVolume - expectedScaledSignedVolume) < 0.003 * smoothPositiveRimVolume &&
                maximumBoulderCoverage > 0.5 && maximumRayIntensity > 0.3,
            "Pullback-Jacobian aftermath conserves 2D displaced volume (< 0.3%) across full and live-scaled ejecta");

        // Fine-azimuth continuity scan across outer secondary crater rings (zero vertical azimuth cliffs).
        double maximumSecondaryJumpMeters = 0.0;
        constexpr std::array<double, 4U> probeRadii{1.44, 1.78, 2.25, 2.68};
        for (const double probeRadius : probeRadii) {
            if (probeRadius >= geometry.outerMultiple) {
                continue;
            }
            for (std::uint32_t step = 0U; step < 512U; ++step) {
                const double angleA = (2.0 * std::numbers::pi * static_cast<double>(step)) / 512.0;
                const double angleB = angleA + 1.0e-5;
                const auto sampleA = crustalImpacts::evaluateCraterAftermathProfileWithGeometry(
                    crater, geometry, probeRadius * geometry.semiMajorAxisMeters * std::cos(angleA),
                    probeRadius * geometry.semiMinorAxisMeters * std::sin(angleA), gravity);
                const auto sampleB = crustalImpacts::evaluateCraterAftermathProfileWithGeometry(
                    crater, geometry, probeRadius * geometry.semiMajorAxisMeters * std::cos(angleB),
                    probeRadius * geometry.semiMinorAxisMeters * std::sin(angleB), gravity);
                maximumSecondaryJumpMeters = std::max(
                    maximumSecondaryJumpMeters, std::abs(sampleB.elevationDeltaMeters - sampleA.elevationDeltaMeters));
            }
        }
        requireSimulationCondition(failures, maximumSecondaryJumpMeters < 0.02 * dimensions.rimHeightMeters,
                                   "Outer secondary crater rings are azimuthally continuous without vertical cliffs");

        // Rigid tectonic drift invariance: moving centerDirection and azimuth preserves local aftermath identically.
        auto driftedCrater = crater;
        const core::Vector3Double driftedCenter = core::normalizeVector({0.0001, 1.0, -0.0002});
        driftedCrater.centerDirectionX = static_cast<float>(driftedCenter.coordinateX);
        driftedCrater.centerDirectionY = static_cast<float>(driftedCenter.coordinateY);
        driftedCrater.centerDirectionZ = static_cast<float>(driftedCenter.coordinateZ);
        driftedCrater.impactAzimuthRadians = 1.91F;
        const auto driftedGeometry = crustalImpacts::prepareObliqueCraterGeometry(driftedCrater);
        const auto localBeforeDrift = crustalImpacts::evaluateCraterAftermathProfileWithGeometry(
            crater, geometry, 0.9 * geometry.semiMajorAxisMeters, 0.0, gravity);
        const auto localAfterDrift = crustalImpacts::evaluateCraterAftermathProfileWithGeometry(
            driftedCrater, driftedGeometry, 0.9 * driftedGeometry.semiMajorAxisMeters, 0.0, gravity);
        requireSimulationNear(failures, "Crater aftermath morphology is invariant under tectonic plate drift",
                              localAfterDrift.elevationDeltaMeters, localBeforeDrift.elevationDeltaMeters, 1.0e-9, "m");

        // Vanishing-fillet burial continuity at both burialFill = 0 -> 1 mm and effectiveExcavation -> +1 mm.
        auto floorBuriedCrater = crater;
        floorBuriedCrater.burialFillMeters = 1.0e-3F;
        const auto floorUnburied = crustalImpacts::evaluateCraterAftermathProfileWithGeometry(
            crater, geometry, 0.46 * geometry.semiMajorAxisMeters * std::cos(2.775074),
            0.46 * geometry.semiMinorAxisMeters * std::sin(2.775074), gravity);
        const auto floorTinyBurial = crustalImpacts::evaluateCraterAftermathProfileWithGeometry(
            floorBuriedCrater, geometry, 0.46 * geometry.semiMajorAxisMeters * std::cos(2.775074),
            0.46 * geometry.semiMinorAxisMeters * std::sin(2.775074), gravity);
        requireSimulationNear(failures, "Floor aftermath is continuous across burialFill = 0+",
                              floorTinyBurial.elevationDeltaMeters, floorUnburied.elevationDeltaMeters, 0.05, "m");

        auto rimThresholdLow = crater;
        auto rimThresholdHigh = crater;
        const double depthThreshold =
            dimensions.excavationDepthMeters *
            (geometry.isElliptical ? (geometry.semiMinorAxisMeters / geometry.rimRadiusMeters) : 1.0);
        rimThresholdLow.burialFillMeters = static_cast<float>(depthThreshold);
        rimThresholdHigh.burialFillMeters = static_cast<float>(depthThreshold + 1.0e-3);
        const auto rimBeforeExcess = crustalImpacts::evaluateCraterAftermathProfileWithGeometry(
            rimThresholdLow, geometry, 1.97 * geometry.semiMajorAxisMeters * std::cos(4.607669),
            1.97 * geometry.semiMinorAxisMeters * std::sin(4.607669), gravity);
        const auto rimAfterExcess = crustalImpacts::evaluateCraterAftermathProfileWithGeometry(
            rimThresholdHigh, geometry, 1.97 * geometry.semiMajorAxisMeters * std::cos(4.607669),
            1.97 * geometry.semiMinorAxisMeters * std::sin(4.607669), gravity);
        requireSimulationNear(failures, "Rim/apron aftermath is continuous across burialFill == effectiveExcavation",
                              rimAfterExcess.elevationDeltaMeters, rimBeforeExcess.elevationDeltaMeters, 0.05, "m");

        const auto outerEdgeSample = crustalImpacts::evaluateCraterAftermathProfileWithGeometry(
            crater, geometry, geometry.outerBoundingRadiusMeters, 0.0, gravity);
        requireSimulationCondition(failures,
                                   outerEdgeSample.elevationDeltaMeters == 0.0 &&
                                       outerEdgeSample.boulderCoverage == 0.0 &&
                                       outerEdgeSample.ejectaRayIntensity == 0.0,
                                   "Aftermath crater vanishes identically at outerBoundingRadiusMeters");

        auto fullyBuried = crater;
        fullyBuried.burialFillMeters =
            static_cast<float>(dimensions.excavationDepthMeters + dimensions.rimHeightMeters);
        const auto buriedSample = crustalImpacts::evaluateCraterAftermathProfileWithGeometry(
            fullyBuried, geometry, dimensions.rimRadiusMeters, 0.0, gravity);
        requireSimulationCondition(failures,
                                   buriedSample.elevationDeltaMeters == 0.0 && buriedSample.boulderCoverage == 0.0 &&
                                       buriedSample.ejectaRayIntensity == 0.0,
                                   "Fully buried crater emits zero aftermath elevation, boulders, or rays");
    };
    verifyAftermathCrater(120.0, 0.5 * std::numbers::pi, true);
    verifyAftermathCrater(20'000.0, (25.0 / 180.0) * std::numbers::pi, false);

    // 3. Fluence-gated, material-bound impact-gardened regolith: exact zero when unbombarded, linear boundary decay
    //    without bleeding into F == 0 cells, rigid plate advection, full burial attenuation, and cube-face continuity.
    planetColumns::PlanetParameters parameters{};
    parameters.seed = 42U;
    parameters.subdivisionLevel = 3U;
    parameters.mixingAmplitude = 0.0;
    parameters.uniformInsolationControl = true;
    parameters.enableAtmosphere = false;
    auto state = planetEvolution::initializePlanetColumns(parameters);
    requireSimulationCondition(failures, state.has_value(), "L3 initializes for gardened regolith test");
    if (!state) {
        return;
    }
    const auto& grid = *state->grid;
    const double radiusMeters = state->parameters.referenceRadiusMeters;
    const auto emptyIndex = crustalImpacts::buildImpactCraterSpatialIndex(grid, radiusMeters, state->impactCraters);
    const auto unbombarded = crustalImpacts::evaluateImpactGardenedRegolithAtDirection(
        grid, state->impactCraters, emptyIndex, grid.cellDirections[0U], 0U);
    requireSimulationCondition(failures,
                               unbombarded.elevationDeltaMeters == 0.0 && unbombarded.boulderCoverage == 0.0 &&
                                   unbombarded.ejectaRayIntensity == 0.0 && unbombarded.roughnessVariation == 0.0,
                               "Unbombarded surface has strictly zero impact-gardened regolith relief");

    // Boundary-triangle test: high-fluence cell 0 (F = 6.0) next to unbombarded cell (F = 0.0) must not bleed > 99%.
    const std::uint32_t unbombardedNeighbor = grid.cellNeighborIndices[0U][0U];
    state->impactCraters.cellImpactFluencePerSquareKilometer[0U] = 6.0F;
    const auto boundaryIndex = crustalImpacts::buildImpactCraterSpatialIndex(grid, radiusMeters, state->impactCraters);
    const core::Vector3Double nearUnbombarded =
        core::normalizeVector(core::addVectors(core::scaleVector(grid.cellDirections[0U], 0.01),
                                               core::scaleVector(grid.cellDirections[unbombardedNeighbor], 0.99)));
    const auto boundarySample = crustalImpacts::evaluateImpactGardenedRegolithAtDirection(
        grid, state->impactCraters, boundaryIndex, nearUnbombarded, unbombardedNeighbor);
    requireSimulationCondition(
        failures, std::abs(boundarySample.elevationDeltaMeters) < 0.05 && boundarySample.boulderCoverage < 0.02,
        "High-fluence regolith decays linearly across boundary triangles without saturating F == 0 cells");

    // Uniform bombarded field: relief, boulders, rigid plate advection, 1000 m burial extinction, & cube-face seam.
    std::fill(state->impactCraters.cellImpactFluencePerSquareKilometer.begin(),
              state->impactCraters.cellImpactFluencePerSquareKilometer.end(), 1.0F);
    const auto bombardedIndex = crustalImpacts::buildImpactCraterSpatialIndex(grid, radiusMeters, state->impactCraters);
    double minimumRegolithMeters = 1.0e9;
    double maximumRegolithMeters = -1.0e9;
    double maximumFieldBoulderCoverage = 0.0;
    core::Vector3Double boulderWorldDirection = grid.cellDirections[0U];
    double boulderElevationAtBirth = 0.0;
    const core::Vector3Double anchor = grid.cellDirections[0U];
    const core::Vector3Double east = grid.cellEastTangents[0U];
    const core::Vector3Double north = grid.cellNorthTangents[0U];
    for (int sampleY = -8; sampleY < 8; ++sampleY) {
        for (int sampleX = -8; sampleX < 8; ++sampleX) {
            const core::Vector3Double direction = core::normalizeVector(core::addVectors(
                anchor,
                core::addVectors(core::scaleVector(east, (static_cast<double>(sampleX) * 12.0) / radiusMeters),
                                 core::scaleVector(north, (static_cast<double>(sampleY) * 12.0) / radiusMeters))));
            const auto sample = crustalImpacts::evaluateImpactGardenedRegolithAtDirection(
                grid, state->impactCraters, bombardedIndex, direction, 0U);
            minimumRegolithMeters = std::min(minimumRegolithMeters, sample.elevationDeltaMeters);
            maximumRegolithMeters = std::max(maximumRegolithMeters, sample.elevationDeltaMeters);
            if (sample.boulderCoverage > maximumFieldBoulderCoverage) {
                maximumFieldBoulderCoverage = sample.boulderCoverage;
                boulderWorldDirection = direction;
                boulderElevationAtBirth = sample.elevationDeltaMeters;
            }
        }
    }
    requireSimulationCondition(
        failures, (maximumRegolithMeters - minimumRegolithMeters) > 0.5 && maximumFieldBoulderCoverage > 0.25,
        "Bombarded surface develops impact-gardened regolith relief and field boulders");

    // Material-bound rigid plate drift: rotating all material origins by -angle moves the boulder rigidly by +angle.
    // Note: float32 cellMaterialOrigin storage has ~0.38 m unit-sphere quantization on Earth radius, bounding elevation
    // deviation to < 0.25 m across tilted boulders/fine churn while moving the boulder completely off its old site.
    auto driftedRegolithCatalog = state->impactCraters;
    const core::Vector3Double driftAxis = core::normalizeVector({0.3, -0.5, 0.8});
    const double driftAngleRadians = 1000.0 / radiusMeters;
    for (std::uint32_t cellIndex = 0U; cellIndex < grid.totalCellCount; ++cellIndex) {
        const core::Vector3Double origin =
            rotateVectorRodrigues(grid.cellDirections[cellIndex], driftAxis, -driftAngleRadians);
        driftedRegolithCatalog.cellMaterialOriginX[cellIndex] = static_cast<float>(origin.coordinateX);
        driftedRegolithCatalog.cellMaterialOriginY[cellIndex] = static_cast<float>(origin.coordinateY);
        driftedRegolithCatalog.cellMaterialOriginZ[cellIndex] = static_cast<float>(origin.coordinateZ);
    }
    const auto driftedRegolithIndex =
        crustalImpacts::buildImpactCraterSpatialIndex(grid, radiusMeters, driftedRegolithCatalog);
    const core::Vector3Double transportedBoulderDirection =
        rotateVectorRodrigues(boulderWorldDirection, driftAxis, driftAngleRadians);
    const std::uint32_t transportedCell = world::voronoiSphere::locateVoronoiCell(grid, transportedBoulderDirection);
    const auto transportedBoulderSample = crustalImpacts::evaluateImpactGardenedRegolithAtDirection(
        grid, driftedRegolithCatalog, driftedRegolithIndex, transportedBoulderDirection, transportedCell);
    const auto oldSiteAfterDriftSample = crustalImpacts::evaluateImpactGardenedRegolithAtDirection(
        grid, driftedRegolithCatalog, driftedRegolithIndex, boulderWorldDirection, 0U);
    requireSimulationNear(failures, "Gardened regolith boulder advects rigidly with material-origin coordinates",
                          transportedBoulderSample.elevationDeltaMeters, boulderElevationAtBirth, 0.25, "m");
    requireSimulationNear(failures, "Gardened regolith boulder coverage advects rigidly with plate drift",
                          transportedBoulderSample.boulderCoverage, maximumFieldBoulderCoverage, 0.05, "dimensionless");
    requireSimulationCondition(failures, oldSiteAfterDriftSample.boulderCoverage < 0.25,
                               "Drifted plate carries field boulder away from its former world-space coordinates");

    // Verify smooth C^2 micro-crater halo continuity across rim crest (zero albedo cliff across 2 mm steps).
    double maximumMicroHaloStep = 0.0;
    double maximumMicroHaloIntensity = 0.0;
    for (int sampleIndex = 0; sampleIndex < 400; ++sampleIndex) {
        const double offsetMeters = static_cast<double>(sampleIndex) * 0.5;
        const core::Vector3Double probeA =
            core::normalizeVector(core::addVectors(anchor, core::scaleVector(east, offsetMeters / radiusMeters)));
        const core::Vector3Double probeB = core::normalizeVector(
            core::addVectors(anchor, core::scaleVector(east, (offsetMeters + 0.002) / radiusMeters)));
        const auto sampleA = crustalImpacts::evaluateImpactGardenedRegolithAtDirection(grid, state->impactCraters,
                                                                                       bombardedIndex, probeA, 0U);
        const auto sampleB = crustalImpacts::evaluateImpactGardenedRegolithAtDirection(grid, state->impactCraters,
                                                                                       bombardedIndex, probeB, 0U);
        maximumMicroHaloIntensity = std::max(maximumMicroHaloIntensity, sampleA.ejectaRayIntensity);
        maximumMicroHaloStep =
            std::max(maximumMicroHaloStep, std::abs(sampleB.ejectaRayIntensity - sampleA.ejectaRayIntensity));
    }
    requireSimulationCondition(failures, maximumMicroHaloIntensity > 0.05 && maximumMicroHaloStep < 0.01,
                               "Gardened regolith micro-crater ejecta halo is continuous across 2 mm rim steps");

    // Codex P1 #2: verify small 50 m rigid drift (below legacy 64 m threshold) activates material-origin mapping.
    auto smallDriftCatalog = state->impactCraters;
    const double smallDriftAngleRadians = 50.0 / radiusMeters;
    for (std::uint32_t cellIndex = 0U; cellIndex < grid.totalCellCount; ++cellIndex) {
        const core::Vector3Double origin =
            rotateVectorRodrigues(grid.cellDirections[cellIndex], driftAxis, -smallDriftAngleRadians);
        smallDriftCatalog.cellMaterialOriginX[cellIndex] = static_cast<float>(origin.coordinateX);
        smallDriftCatalog.cellMaterialOriginY[cellIndex] = static_cast<float>(origin.coordinateY);
        smallDriftCatalog.cellMaterialOriginZ[cellIndex] = static_cast<float>(origin.coordinateZ);
    }
    const auto smallDriftIndex = crustalImpacts::buildImpactCraterSpatialIndex(grid, radiusMeters, smallDriftCatalog);
    const core::Vector3Double smallDriftedBoulderDirection =
        rotateVectorRodrigues(boulderWorldDirection, driftAxis, smallDriftAngleRadians);
    const std::uint32_t smallDriftedCell = world::voronoiSphere::locateVoronoiCell(grid, smallDriftedBoulderDirection);
    const auto smallDriftedBoulderSample = crustalImpacts::evaluateImpactGardenedRegolithAtDirection(
        grid, smallDriftCatalog, smallDriftIndex, smallDriftedBoulderDirection, smallDriftedCell);
    const auto smallDriftOldSiteSample = crustalImpacts::evaluateImpactGardenedRegolithAtDirection(
        grid, smallDriftCatalog, smallDriftIndex, boulderWorldDirection, 0U);
    requireSimulationCondition(failures, smallDriftIndex.hasAnyMaterialOriginDrift,
                               "50 m rigid plate drift activates hasAnyMaterialOriginDrift immediately");
    requireSimulationNear(failures, "50 m rigid plate drift advects gardened regolith boulder",
                          smallDriftedBoulderSample.elevationDeltaMeters, boulderElevationAtBirth, 0.25, "m");
    requireSimulationCondition(failures, smallDriftOldSiteSample.boulderCoverage < 0.25,
                               "50 m rigid plate drift moves boulder off former world coordinates");

    // Local P1 #2 & Codex P1 #2: verify strict C^0 continuity across mixed-generation remelt edge & Voronoi bisector
    // under 50 km rigid tectonic drift (1 mm step across both shared (V0, V1) edge and internal (V0, V1) bisector).
    auto mixedGenerationCatalog = state->impactCraters;
    const std::uint32_t secondNeighbor = grid.cellNeighborIndices[0U][1U];
    mixedGenerationCatalog.cellSurfaceGenerationId[secondNeighbor] = 1U;
    const double fiftyKilometerDriftRadians = 50'000.0 / radiusMeters;
    for (std::uint32_t cellIndex = 0U; cellIndex < grid.totalCellCount; ++cellIndex) {
        const core::Vector3Double origin =
            rotateVectorRodrigues(grid.cellDirections[cellIndex], driftAxis, -fiftyKilometerDriftRadians);
        mixedGenerationCatalog.cellMaterialOriginX[cellIndex] = static_cast<float>(origin.coordinateX);
        mixedGenerationCatalog.cellMaterialOriginY[cellIndex] = static_cast<float>(origin.coordinateY);
        mixedGenerationCatalog.cellMaterialOriginZ[cellIndex] = static_cast<float>(origin.coordinateZ);
    }
    const auto mixedGenerationIndex =
        crustalImpacts::buildImpactCraterSpatialIndex(grid, radiusMeters, mixedGenerationCatalog);
    const core::Vector3Double edgeMidpoint =
        core::normalizeVector(core::addVectors(grid.cellDirections[0U], grid.cellDirections[unbombardedNeighbor]));
    const core::Vector3Double edgeNormalInward = core::normalizeVector(core::subtractVectors(
        grid.cellDirections[secondNeighbor],
        core::scaleVector(edgeMidpoint, core::computeDotProduct(grid.cellDirections[secondNeighbor], edgeMidpoint))));
    const double oneMillimeterRadians = 1.0e-3 / radiusMeters;
    const core::Vector3Double mixedEdgeSideA = core::normalizeVector(
        core::addVectors(edgeMidpoint, core::scaleVector(edgeNormalInward, oneMillimeterRadians)));
    const core::Vector3Double mixedEdgeSideB = core::normalizeVector(
        core::subtractVectors(edgeMidpoint, core::scaleVector(edgeNormalInward, oneMillimeterRadians)));
    const auto mixedEdgeSampleA = crustalImpacts::evaluateImpactGardenedRegolithAtDirection(
        grid, mixedGenerationCatalog, mixedGenerationIndex, mixedEdgeSideA,
        world::voronoiSphere::locateVoronoiCell(grid, mixedEdgeSideA));
    const auto mixedEdgeSampleB = crustalImpacts::evaluateImpactGardenedRegolithAtDirection(
        grid, mixedGenerationCatalog, mixedGenerationIndex, mixedEdgeSideB,
        world::voronoiSphere::locateVoronoiCell(grid, mixedEdgeSideB));
    requireSimulationNear(failures, "Gardened regolith elevation is C^0 continuous across drifted mixed-gen edge",
                          mixedEdgeSampleA.elevationDeltaMeters, mixedEdgeSampleB.elevationDeltaMeters, 5.0e-3, "m");
    requireSimulationNear(failures, "Gardened regolith boulders are C^0 continuous across drifted mixed-gen edge",
                          mixedEdgeSampleA.boulderCoverage, mixedEdgeSampleB.boulderCoverage, 0.01, "dimensionless");

    const core::Vector3Double mixedInterior = core::normalizeVector(
        core::addVectors(core::scaleVector(grid.cellDirections[0U], 0.42),
                         core::addVectors(core::scaleVector(grid.cellDirections[unbombardedNeighbor], 0.42),
                                          core::scaleVector(grid.cellDirections[secondNeighbor], 0.16))));
    const core::Vector3Double bisectorTangent =
        core::normalizeVector(core::subtractVectors(grid.cellDirections[unbombardedNeighbor], grid.cellDirections[0U]));
    const core::Vector3Double bisectorSideA = core::normalizeVector(
        core::addVectors(mixedInterior, core::scaleVector(bisectorTangent, oneMillimeterRadians)));
    const core::Vector3Double bisectorSideB = core::normalizeVector(
        core::subtractVectors(mixedInterior, core::scaleVector(bisectorTangent, oneMillimeterRadians)));
    const auto bisectorSampleA = crustalImpacts::evaluateImpactGardenedRegolithAtDirection(
        grid, mixedGenerationCatalog, mixedGenerationIndex, bisectorSideA,
        world::voronoiSphere::locateVoronoiCell(grid, bisectorSideA));
    const auto bisectorSampleB = crustalImpacts::evaluateImpactGardenedRegolithAtDirection(
        grid, mixedGenerationCatalog, mixedGenerationIndex, bisectorSideB,
        world::voronoiSphere::locateVoronoiCell(grid, bisectorSideB));
    requireSimulationNear(failures, "Gardened regolith elevation is continuous across mixed-gen Voronoi bisector",
                          bisectorSampleA.elevationDeltaMeters, bisectorSampleB.elevationDeltaMeters, 5.0e-3, "m");
    requireSimulationNear(failures, "Gardened regolith boulders are continuous across mixed-gen Voronoi bisector",
                          bisectorSampleA.boulderCoverage, bisectorSampleB.boulderCoverage, 0.01, "dimensionless");

    // Local P2 #4: verify piecewise cohort burial regrowth is continuous across zero-fluence volcanic burial jumps.
    auto cohortTrackCatalog = state->impactCraters;
    const auto evaluateCohortTrackStrength = [&](double postBurialFluence) {
        cohortTrackCatalog.cellImpactFluencePerSquareKilometer[0U] = static_cast<float>(postBurialFluence);
        auto& track = cohortTrackCatalog.cellImpactHistoryTracks[0U];
        track.knotCount = 4U;
        track.knots[0U] = {0.0F, 0.0F, 0.0F};
        track.knots[1U] = {0.01F, 0.0F, 0.0F};
        track.knots[2U] = {0.01F, 500.0F, 0.0F};
        track.knots[3U] = {static_cast<float>(postBurialFluence), 500.0F, 0.0F};
        return crustalImpacts::detail::computeVertexGardenedRegolithStrength(cohortTrackCatalog, 0U);
    };
    const double strengthImmediatelyAfterBurial = evaluateCohortTrackStrength(0.01);
    const double strengthBeforeOldLagCutoff = evaluateCohortTrackStrength(0.010799);
    const double strengthAfterOldLagCutoff = evaluateCohortTrackStrength(0.010801);
    const double strengthAfterRegrowth = evaluateCohortTrackStrength(0.0112);
    requireSimulationCondition(
        failures,
        strengthImmediatelyAfterBurial < 1.0e-6 && strengthBeforeOldLagCutoff > 0.55 &&
            std::abs(strengthAfterOldLagCutoff - strengthBeforeOldLagCutoff) < 0.005 &&
            strengthAfterRegrowth > strengthAfterOldLagCutoff,
        "Piecewise cohort burial integration regrows gardened regolith smoothly across zero-fluence burial jumps");

    // Codex P1 #2: verify sub-meter (0.75 m) rigid drift has zero mixed-generation edge cliff (no 0.905 m dead-zone).
    auto tinyDriftMixedCatalog = state->impactCraters;
    tinyDriftMixedCatalog.cellSurfaceGenerationId[secondNeighbor] = 1U;
    const double tinyDriftRadians = 0.75 / radiusMeters;
    const core::Vector3Double xAxis{1.0, 0.0, 0.0};
    for (std::uint32_t cellIndex = 0U; cellIndex < grid.totalCellCount; ++cellIndex) {
        const core::Vector3Double origin =
            rotateVectorRodrigues(grid.cellDirections[cellIndex], xAxis, -tinyDriftRadians);
        tinyDriftMixedCatalog.cellMaterialOriginX[cellIndex] = static_cast<float>(origin.coordinateX);
        tinyDriftMixedCatalog.cellMaterialOriginY[cellIndex] = static_cast<float>(origin.coordinateY);
        tinyDriftMixedCatalog.cellMaterialOriginZ[cellIndex] = static_cast<float>(origin.coordinateZ);
    }
    const auto tinyDriftMixedIndex =
        crustalImpacts::buildImpactCraterSpatialIndex(grid, radiusMeters, tinyDriftMixedCatalog);
    const auto tinyEdgeA = crustalImpacts::evaluateImpactGardenedRegolithAtDirection(
        grid, tinyDriftMixedCatalog, tinyDriftMixedIndex, mixedEdgeSideA,
        world::voronoiSphere::locateVoronoiCell(grid, mixedEdgeSideA));
    const auto tinyEdgeB = crustalImpacts::evaluateImpactGardenedRegolithAtDirection(
        grid, tinyDriftMixedCatalog, tinyDriftMixedIndex, mixedEdgeSideB,
        world::voronoiSphere::locateVoronoiCell(grid, mixedEdgeSideB));
    requireSimulationNear(failures, "0.75 m rigid drift stays C^0 continuous across mixed-generation edge",
                          tinyEdgeA.elevationDeltaMeters, tinyEdgeB.elevationDeltaMeters, 5.0e-3, "m");

    // Local P1 #1 & Codex P1 #3: real appendCellImpactHistoryKnot + advectAndRelaxColumnImpactCatalog 1 -> 2 knot
    // transition starting from empty track (no synthetic (0,0) knot) must NEVER resurrect 500 m-buried regolith.
    auto realTrackCatalog = state->impactCraters;
    realTrackCatalog.cellImpactFluencePerSquareKilometer[0U] = 0.01F;
    realTrackCatalog.cellImpactBurialDepthMeters[0U] = 500.0F;
    realTrackCatalog.cellImpactHistoryTracks[0U] = {};
    crustalImpacts::appendCellImpactHistoryKnot(realTrackCatalog.cellImpactHistoryTracks[0U], 0.01, 500.0, 0.0);
    const double strengthAtOneKnot =
        crustalImpacts::detail::computeVertexGardenedRegolithStrength(realTrackCatalog, 0U);
    realTrackCatalog.cellImpactBurialDepthMeters[0U] = 501.0F;
    crustalImpacts::appendCellImpactHistoryKnot(realTrackCatalog.cellImpactHistoryTracks[0U], 0.01, 501.0, 0.0);
    const double strengthAtTwoKnotsMoreBurial =
        crustalImpacts::detail::computeVertexGardenedRegolithStrength(realTrackCatalog, 0U);
    realTrackCatalog.cellImpactFluencePerSquareKilometer[0U] = 0.010001F;
    crustalImpacts::appendCellImpactHistoryKnot(realTrackCatalog.cellImpactHistoryTracks[0U], 0.010001, 501.0, 0.0);
    const double strengthAtTinyPostBurialFluence =
        crustalImpacts::detail::computeVertexGardenedRegolithStrength(realTrackCatalog, 0U);
    requireSimulationCondition(
        failures,
        strengthAtOneKnot < 1.0e-6 && strengthAtTwoKnotsMoreBurial <= strengthAtOneKnot &&
            strengthAtTwoKnotsMoreBurial < 1.0e-6 && strengthAtTinyPostBurialFluence > 0.0 &&
            strengthAtTinyPostBurialFluence < 0.01,
        "Real 1->2 history-knot transition preserves burial attenuation without resurrecting buried regolith");

    auto advectedTrackState = *state;
    configureColdSolidPlanetColumns(advectedTrackState, 20'000.0, 7'000.0, 275.0, 100'000.0);
    advectedTrackState.impactCraters.cellImpactFluencePerSquareKilometer.assign(grid.totalCellCount, 0.01F);
    advectedTrackState.impactCraters.cellImpactBurialDepthMeters.assign(grid.totalCellCount, 0.0F);
    advectedTrackState.impactCraters.cellImpactHistoryTracks.assign(grid.totalCellCount, {});
    const std::vector<float> heavyBurialMeters(grid.totalCellCount, 500.0F);
    const std::vector<float> lightBurialMeters(grid.totalCellCount, 1.0F);
    const std::vector<float> zeroResurfacing(grid.totalCellCount, 0.0F);
    const columnImpacts::ColumnImpactSurfaceResurfacing heavyStepSurface{
        .cellStepResurfacingFraction = zeroResurfacing,
        .cellStepEruptiveBurialMeters = heavyBurialMeters,
    };
    const columnImpacts::ColumnImpactSurfaceResurfacing lightStepSurface{
        .cellStepResurfacingFraction = zeroResurfacing,
        .cellStepEruptiveBurialMeters = lightBurialMeters,
    };
    const std::uint64_t modernEpochStartSeconds = 4'000ULL * 31'557'600'000'000ULL;
    const std::uint64_t oneKiloyearSeconds = 31'557'600'000ULL;
    const time::PhysicalInterval firstInterval{.beginSeconds = time::ExactSeconds{modernEpochStartSeconds},
                                               .durationSeconds = time::ExactSeconds{oneKiloyearSeconds}};
    const time::PhysicalInterval secondInterval{.beginSeconds =
                                                    time::ExactSeconds{modernEpochStartSeconds + oneKiloyearSeconds},
                                                .durationSeconds = time::ExactSeconds{oneKiloyearSeconds}};
    const time::PhysicalInterval thirdInterval{
        .beginSeconds = time::ExactSeconds{modernEpochStartSeconds + 2ULL * oneKiloyearSeconds},
        .durationSeconds = time::ExactSeconds{oneKiloyearSeconds}};
    const auto firstAdvectResult =
        columnImpacts::advectAndRelaxColumnImpactCatalog(advectedTrackState, firstInterval, heavyStepSurface);
    const double strengthAfterFirstAdvect =
        crustalImpacts::detail::computeVertexGardenedRegolithStrength(advectedTrackState.impactCraters, 0U);
    const auto secondAdvectResult =
        columnImpacts::advectAndRelaxColumnImpactCatalog(advectedTrackState, secondInterval, lightStepSurface);
    const double strengthAfterSecondAdvect =
        crustalImpacts::detail::computeVertexGardenedRegolithStrength(advectedTrackState.impactCraters, 0U);
    const auto thirdAdvectResult =
        columnImpacts::advectAndRelaxColumnImpactCatalog(advectedTrackState, thirdInterval, lightStepSurface);
    const double strengthAfterThirdAdvect =
        crustalImpacts::detail::computeVertexGardenedRegolithStrength(advectedTrackState.impactCraters, 0U);
    requireSimulationCondition(
        failures,
        firstAdvectResult.has_value() && secondAdvectResult.has_value() && thirdAdvectResult.has_value() &&
            advectedTrackState.impactCraters.cellImpactHistoryTracks[0U].knotCount >= 2U &&
            strengthAfterFirstAdvect < 1.0e-4 && strengthAfterSecondAdvect < 1.0e-4 &&
            strengthAfterThirdAdvect < 1.0e-4,
        "advectAndRelaxColumnImpactCatalog preserves regolith burial attenuation across multi-step knot growth");

    // Codex P1 #2: motionless surface must stay bitwise invariant across zero-velocity
    // advectAndRelaxColumnImpactCatalog AND immune to distant-cell drift flipping hasAnyMaterialOriginDrift globally.
    auto motionlessState = *state;
    configureColdSolidPlanetColumns(motionlessState, 20'000.0, 7'000.0, 275.0, 100'000.0);
    motionlessState.impactCraters.cellImpactFluencePerSquareKilometer.assign(grid.totalCellCount, 0.002F);
    motionlessState.impactCraters.cellImpactBurialDepthMeters.assign(grid.totalCellCount, 0.0F);
    motionlessState.impactCraters.cellImpactHistoryTracks.assign(grid.totalCellCount, {});
    const auto motionlessBeforeIndex =
        crustalImpacts::buildImpactCraterSpatialIndex(grid, radiusMeters, motionlessState.impactCraters);
    const auto motionlessBeforeSample = crustalImpacts::evaluateImpactGardenedRegolithAtDirection(
        grid, motionlessState.impactCraters, motionlessBeforeIndex, boulderWorldDirection, 0U);
    const columnImpacts::ColumnImpactSurfaceResurfacing zeroSurface{
        .cellStepResurfacingFraction = zeroResurfacing,
        .cellStepEruptiveBurialMeters = zeroResurfacing,
    };
    const auto motionlessAdvectResult =
        columnImpacts::advectAndRelaxColumnImpactCatalog(motionlessState, firstInterval, zeroSurface);
    const auto motionlessAfterIndex =
        crustalImpacts::buildImpactCraterSpatialIndex(grid, radiusMeters, motionlessState.impactCraters);
    const auto motionlessAfterSample = crustalImpacts::evaluateImpactGardenedRegolithAtDirection(
        grid, motionlessState.impactCraters, motionlessAfterIndex, boulderWorldDirection, 0U);
    requireSimulationCondition(failures,
                               motionlessAdvectResult.has_value() && !motionlessAfterIndex.hasAnyMaterialOriginDrift,
                               "Zero-velocity advection preserves motionless cellMaterialOrigin bitwise");
    requireSimulationNear(failures, "Motionless regolith elevation stays invariant across zero-velocity step",
                          motionlessAfterSample.elevationDeltaMeters, motionlessBeforeSample.elevationDeltaMeters,
                          1.0e-6, "m");
    for (const std::uint32_t distantCell : {332U, 567U}) {
        if (distantCell < grid.totalCellCount) {
            const core::Vector3Double drifted =
                rotateVectorRodrigues(grid.cellDirections[distantCell], driftAxis, 10'000.0 / radiusMeters);
            motionlessState.impactCraters.cellMaterialOriginX[distantCell] = static_cast<float>(drifted.coordinateX);
            motionlessState.impactCraters.cellMaterialOriginY[distantCell] = static_cast<float>(drifted.coordinateY);
            motionlessState.impactCraters.cellMaterialOriginZ[distantCell] = static_cast<float>(drifted.coordinateZ);
        }
    }
    const auto remoteDriftIndex =
        crustalImpacts::buildImpactCraterSpatialIndex(grid, radiusMeters, motionlessState.impactCraters);
    const auto remoteDriftCellZeroSample = crustalImpacts::evaluateImpactGardenedRegolithAtDirection(
        grid, motionlessState.impactCraters, remoteDriftIndex, boulderWorldDirection, 0U);
    requireSimulationCondition(failures, remoteDriftIndex.hasAnyMaterialOriginDrift,
                               "Distant cell drift activates global hasAnyMaterialOriginDrift flag");
    requireSimulationNear(failures, "Distant cell drift causes zero regolith shift on motionless local plate",
                          remoteDriftCellZeroSample.elevationDeltaMeters, motionlessAfterSample.elevationDeltaMeters,
                          1.0e-12, "m");

    // Codex P1 #1: full-catalog flooded 20 km crater + pre-existing 0.001 km^-2 regolith & mesoscale craters must not
    // dip below the lava lake across 1 m / 5 m / 10 m burial (including floor grid & rim boundary continuity), while
    // later post-flood impacts genuinely re-garden the solidified mare lake.
    const auto floodCraterDimensions = crustalImpacts::computeVolumeConservingCraterDimensions(20'000.0, gravity);
    const core::Vector3Double floodCraterCenter = grid.cellDirections[0U];
    const crustalImpacts::ImpactCraterRecord floodCatalogCrater{
        .centerDirectionX = static_cast<float>(floodCraterCenter.coordinateX),
        .centerDirectionY = static_cast<float>(floodCraterCenter.coordinateY),
        .centerDirectionZ = static_cast<float>(floodCraterCenter.coordinateZ),
        .rimRadiusMeters = static_cast<float>(floodCraterDimensions.rimRadiusMeters),
        .excavationDepthMeters = static_cast<float>(floodCraterDimensions.excavationDepthMeters),
        .rimHeightMeters = static_cast<float>(floodCraterDimensions.rimHeightMeters),
        .centralUpliftHeightMeters = static_cast<float>(floodCraterDimensions.centralUpliftHeightMeters),
        .burialFillMeters = 0.0F,
        .complexityBlend = static_cast<float>(floodCraterDimensions.complexityBlend),
        .impactAngleRadians = static_cast<float>((25.0 / 180.0) * std::numbers::pi),
        .impactAzimuthRadians = 0.73F,
        .hostCellIndex = 0U,
        .morphologySeed = crustalImpacts::computeImmutableBirthMorphologySeed(
            floodCraterCenter, floodCraterDimensions.rimRadiusMeters, (25.0 / 180.0) * std::numbers::pi, 0.73),
    };
    planetColumns::PlanetColumns fiveMeterFloodedState = *state;
    for (const double burialMeters : {1.0, 5.0, 10.0}) {
        auto floodedCatalogState = *state;
        configureColdSolidPlanetColumns(floodedCatalogState, 20'000.0, 7'000.0, 275.0, 100'000.0);
        floodedCatalogState.impactCraters.referenceGravityMetersPerSecondSquared = gravity;
        floodedCatalogState.impactCraters.cellImpactFluencePerSquareKilometer.assign(grid.totalCellCount, 0.001F);
        floodedCatalogState.impactCraters.cellImpactBurialDepthMeters.assign(grid.totalCellCount, 0.0F);
        floodedCatalogState.impactCraters.cellImpactHistoryTracks.assign(grid.totalCellCount, {});
        static_cast<void>(floodedCatalogState.impactCraters.macroCraters.append(floodCatalogCrater));
        const std::vector<float> stepBurialVector(grid.totalCellCount, static_cast<float>(burialMeters));
        const columnImpacts::ColumnImpactSurfaceResurfacing stepSurface{
            .cellStepResurfacingFraction = zeroResurfacing,
            .cellStepEruptiveBurialMeters = stepBurialVector,
        };
        const auto floodedCatalogAdvect =
            columnImpacts::advectAndRelaxColumnImpactCatalog(floodedCatalogState, firstInterval, stepSurface);
        const auto floodedCatalogIndex =
            crustalImpacts::buildImpactCraterSpatialIndex(grid, radiusMeters, floodedCatalogState.impactCraters);
        const auto floodedCatalogGeometry =
            crustalImpacts::prepareObliqueCraterGeometry(floodedCatalogState.impactCraters.macroCraters[0U]);
        const double floodedCatalogGravity =
            std::clamp(floodedCatalogState.impactCraters.referenceGravityMetersPerSecondSquared, 0.1, 100.0);
        const double expectedFloorElevation =
            -static_cast<double>(floodedCatalogState.impactCraters.macroCraters[0U].excavationDepthMeters) +
            burialMeters;
        requireSimulationCondition(failures, floodedCatalogAdvect.has_value(),
                                   "Full-catalog shallow crater flooding step succeeds");
        for (const std::pair<double, double> probeOffset :
             std::array<std::pair<double, double>, 2U>{{{4669.25, -203.86}, {4621.25, -209.86}}}) {
            const core::Vector3Double floodProbeDirection = core::normalizeVector(core::addVectors(
                floodCraterCenter,
                core::addVectors(
                    core::scaleVector(floodedCatalogGeometry.downrangeAxis, probeOffset.first / radiusMeters),
                    core::scaleVector(floodedCatalogGeometry.crossrangeAxis, probeOffset.second / radiusMeters))));
            const auto fullCatalogFloodSample = crustalImpacts::evaluateImpactCraterCatalogAtDirection(
                grid, floodedCatalogState.impactCraters, floodedCatalogIndex, floodProbeDirection, 0U);
            const auto macroOnlyFloodSample = crustalImpacts::evaluatePreparedObliqueCraterAtDirection(
                floodedCatalogState.impactCraters.macroCraters[0U], floodedCatalogGeometry, floodProbeDirection,
                radiusMeters, nullptr, floodedCatalogGravity, true, 1.0, false);
            if (burialMeters >= 5.0) {
                requireSimulationNear(
                    failures, "Full-catalog flooded crater holds exact lava lake level at floor probes",
                    fullCatalogFloodSample.elevationDeltaMeters, macroOnlyFloodSample.elevationDeltaMeters, 0.01, "m");
            } else {
                requireSimulationCondition(
                    failures, fullCatalogFloodSample.elevationDeltaMeters >= expectedFloorElevation - 1.0e-3,
                    "Full-catalog 1 m flooded crater never dips below lava lake level at floor probes");
            }
            requireSimulationCondition(failures, fullCatalogFloodSample.exposedOpticalExcavationDepthMeters < 1.0e-6,
                                       "Full-catalog flooded crater emits zero exposed optical floor darkening");
        }
        // Check a dense 65x65 grid across the flooded crater interior: zero sub-lake dips below expectedFloorElevation!
        double worstSubLakeDipMeters = 0.0;
        std::uint32_t floodedFloorProbeCount = 0U;
        for (int rowIndex = -32; rowIndex <= 32; ++rowIndex) {
            for (int columnIndex = -32; columnIndex <= 32; ++columnIndex) {
                const double alongOffsetMeters = static_cast<double>(rowIndex) * 150.0;
                const double crossOffsetMeters = static_cast<double>(columnIndex) * 150.0;
                if (alongOffsetMeters * alongOffsetMeters + crossOffsetMeters * crossOffsetMeters > 4800.0 * 4800.0) {
                    continue;
                }
                const core::Vector3Double gridProbe = core::normalizeVector(core::addVectors(
                    floodCraterCenter,
                    core::addVectors(
                        core::scaleVector(floodedCatalogGeometry.downrangeAxis, alongOffsetMeters / radiusMeters),
                        core::scaleVector(floodedCatalogGeometry.crossrangeAxis, crossOffsetMeters / radiusMeters))));
                const auto sampleAtGridPoint = crustalImpacts::evaluateImpactCraterCatalogAtDirection(
                    grid, floodedCatalogState.impactCraters, floodedCatalogIndex, gridProbe, 0U);
                worstSubLakeDipMeters =
                    std::max(worstSubLakeDipMeters, expectedFloorElevation - sampleAtGridPoint.elevationDeltaMeters);
                ++floodedFloorProbeCount;
            }
        }
        requireSimulationCondition(
            failures, floodedFloorProbeCount > 1000U && worstSubLakeDipMeters < 1.0e-3,
            "Full-catalog flooded crater has zero pre-flood regolith or mesoscale dips below lava lake");
        // Verify C^0/C^2 continuity across the flooded crater rim (warpedRadius == 1.0, 1 mm step).
        const double rimStepOffsetMeters = floodedCatalogGeometry.semiMajorAxisMeters;
        const core::Vector3Double insideRimDirection = core::normalizeVector(
            core::addVectors(floodCraterCenter, core::scaleVector(floodedCatalogGeometry.downrangeAxis,
                                                                  (rimStepOffsetMeters - 1.0e-3) / radiusMeters)));
        const core::Vector3Double outsideRimDirection = core::normalizeVector(
            core::addVectors(floodCraterCenter, core::scaleVector(floodedCatalogGeometry.downrangeAxis,
                                                                  (rimStepOffsetMeters + 1.0e-3) / radiusMeters)));
        const auto insideRimSample = crustalImpacts::evaluateImpactCraterCatalogAtDirection(
            grid, floodedCatalogState.impactCraters, floodedCatalogIndex, insideRimDirection,
            world::voronoiSphere::locateVoronoiCell(grid, insideRimDirection));
        const auto outsideRimSample = crustalImpacts::evaluateImpactCraterCatalogAtDirection(
            grid, floodedCatalogState.impactCraters, floodedCatalogIndex, outsideRimDirection,
            world::voronoiSphere::locateVoronoiCell(grid, outsideRimDirection));
        requireSimulationNear(failures, "Full-catalog flooded crater stays continuous across rim boundary",
                              insideRimSample.elevationDeltaMeters, outsideRimSample.elevationDeltaMeters, 0.01, "m");
        if (burialMeters == 5.0) {
            fiveMeterFloodedState = std::move(floodedCatalogState);
        }
    }
    const auto floodedCatalogGeometry =
        crustalImpacts::prepareObliqueCraterGeometry(fiveMeterFloodedState.impactCraters.macroCraters[0U]);
    const double floodedCatalogGravity =
        std::clamp(fiveMeterFloodedState.impactCraters.referenceGravityMetersPerSecondSquared, 0.1, 100.0);
    fiveMeterFloodedState.impactCraters.cellImpactFluencePerSquareKilometer.assign(grid.totalCellCount, 0.002F);
    for (std::uint32_t cellIndex = 0U; cellIndex < grid.totalCellCount; ++cellIndex) {
        crustalImpacts::appendCellImpactHistoryKnot(
            fiveMeterFloodedState.impactCraters.cellImpactHistoryTracks[cellIndex], 0.002, 5.0, 0.0);
    }
    const auto postFloodIndex =
        crustalImpacts::buildImpactCraterSpatialIndex(grid, radiusMeters, fiveMeterFloodedState.impactCraters);
    double maximumPostFloodGardeningDelta = 0.0;
    for (int offsetIndex = -4; offsetIndex <= 4; ++offsetIndex) {
        const core::Vector3Double postFloodProbe = core::normalizeVector(core::addVectors(
            floodCraterCenter,
            core::addVectors(core::scaleVector(floodedCatalogGeometry.downrangeAxis,
                                               (4621.25 + static_cast<double>(offsetIndex) * 8.0) / radiusMeters),
                             core::scaleVector(floodedCatalogGeometry.crossrangeAxis, -209.86 / radiusMeters))));
        const auto postSample = crustalImpacts::evaluateImpactCraterCatalogAtDirection(
            grid, fiveMeterFloodedState.impactCraters, postFloodIndex, postFloodProbe, 0U);
        const auto macroControl = crustalImpacts::evaluatePreparedObliqueCraterAtDirection(
            fiveMeterFloodedState.impactCraters.macroCraters[0U], floodedCatalogGeometry, postFloodProbe, radiusMeters,
            nullptr, floodedCatalogGravity, true, 1.0, false);
        maximumPostFloodGardeningDelta =
            std::max(maximumPostFloodGardeningDelta,
                     std::abs(postSample.elevationDeltaMeters - macroControl.elevationDeltaMeters));
    }
    requireSimulationCondition(failures, maximumPostFloodGardeningDelta > 0.05,
                               "Post-flood impacts chronologically re-garden the top of a solidified flood basin");

    // Local R5 P1-1 + R6 P3 non-vacuous hardening: Stage-2 flooded degraded crater (degradationFraction = 0.98,
    // burialFill > effectiveExcavation while remaining in shallow burial so unflooded pre-flood mesoscale & regolith
    // depressions exceed 0.5 m) must suppress all sub-surface dips below 0.0 m across inner-wall/rim radii.
    {
        auto stageTwoState = *state;
        configureColdSolidPlanetColumns(stageTwoState, 20'000.0, 7'000.0, 275.0, 100'000.0);
        stageTwoState.impactCraters.referenceGravityMetersPerSecondSquared = gravity;
        stageTwoState.impactCraters.cellImpactFluencePerSquareKilometer.assign(grid.totalCellCount, 0.002F);
        stageTwoState.impactCraters.cellImpactBurialDepthMeters.assign(grid.totalCellCount, 0.0F);
        stageTwoState.impactCraters.cellImpactHistoryTracks.assign(grid.totalCellCount, {});
        auto degradedStageTwoCrater = floodCatalogCrater;
        degradedStageTwoCrater.degradationFraction = 0.98F;
        const double degradedFreshness = 1.0 - static_cast<double>(degradedStageTwoCrater.degradationFraction);
        const double degradedEffectiveExcavation =
            static_cast<double>(degradedStageTwoCrater.excavationDepthMeters) * degradedFreshness;
        const double degradedEffectiveRim =
            static_cast<double>(degradedStageTwoCrater.rimHeightMeters) * degradedFreshness;
        const double stageTwoBurialMeters = degradedEffectiveExcavation + 0.20 * degradedEffectiveRim;
        auto stageTwoControlState = stageTwoState;
        static_cast<void>(stageTwoState.impactCraters.macroCraters.append(degradedStageTwoCrater));
        const std::vector<float> stageTwoBurialVector(grid.totalCellCount, static_cast<float>(stageTwoBurialMeters));
        const columnImpacts::ColumnImpactSurfaceResurfacing stageTwoSurface{
            .cellStepResurfacingFraction = zeroResurfacing,
            .cellStepEruptiveBurialMeters = stageTwoBurialVector,
        };
        const auto stageTwoAdvect =
            columnImpacts::advectAndRelaxColumnImpactCatalog(stageTwoState, firstInterval, stageTwoSurface);
        const auto stageTwoControlAdvect =
            columnImpacts::advectAndRelaxColumnImpactCatalog(stageTwoControlState, firstInterval, stageTwoSurface);
        const auto stageTwoIndex =
            crustalImpacts::buildImpactCraterSpatialIndex(grid, radiusMeters, stageTwoState.impactCraters);
        const auto stageTwoControlIndex =
            crustalImpacts::buildImpactCraterSpatialIndex(grid, radiusMeters, stageTwoControlState.impactCraters);
        const auto stageTwoGeometry =
            crustalImpacts::prepareObliqueCraterGeometry(stageTwoState.impactCraters.macroCraters[0U]);
        double minimumUnfloodedPreFloodDeltaMeters = 0.0;
        double worstStageTwoDipMeters = 0.0;
        for (int radiusStep = 1; radiusStep <= 18; ++radiusStep) {
            const double normalizedRadius = 0.05 * static_cast<double>(radiusStep);
            const double probeOffsetMeters = normalizedRadius * stageTwoGeometry.semiMajorAxisMeters;
            for (int azimuthStep = 0; azimuthStep < 12; ++azimuthStep) {
                const double angleRadians = (2.0 * std::numbers::pi * static_cast<double>(azimuthStep)) / 12.0;
                const core::Vector3Double stageTwoProbe = core::normalizeVector(core::addVectors(
                    floodCraterCenter,
                    core::addVectors(core::scaleVector(stageTwoGeometry.downrangeAxis,
                                                       (probeOffsetMeters * std::cos(angleRadians)) / radiusMeters),
                                     core::scaleVector(stageTwoGeometry.crossrangeAxis,
                                                       (probeOffsetMeters * std::sin(angleRadians)) / radiusMeters))));
                const std::uint32_t probeCellIndex = world::voronoiSphere::locateVoronoiCell(grid, stageTwoProbe);
                const auto unfloodedControlSample = crustalImpacts::evaluateImpactCraterCatalogAtDirection(
                    grid, stageTwoControlState.impactCraters, stageTwoControlIndex, stageTwoProbe, probeCellIndex);
                const auto stageTwoSample = crustalImpacts::evaluateImpactCraterCatalogAtDirection(
                    grid, stageTwoState.impactCraters, stageTwoIndex, stageTwoProbe, probeCellIndex);
                minimumUnfloodedPreFloodDeltaMeters =
                    std::min(minimumUnfloodedPreFloodDeltaMeters, unfloodedControlSample.elevationDeltaMeters);
                worstStageTwoDipMeters = std::max(worstStageTwoDipMeters, -stageTwoSample.elevationDeltaMeters);
            }
        }
        requireSimulationCondition(
            failures,
            stageTwoAdvect.has_value() && stageTwoControlAdvect.has_value() &&
                stageTwoState.impactCraters.macroCraters.size() == 1U && minimumUnfloodedPreFloodDeltaMeters < -0.5 &&
                worstStageTwoDipMeters < 1.0e-3,
            "Stage-2 flooded crater suppresses genuinely active (< -0.5 m) pre-flood dips below 0.0 m");
    }

    // Local R5 P1-2: localized single-cell volcanic burial (cell 0 buried 5 m, neighbors 0 m) must not leak
    // unflooded regolith dips from non-erupting Delaunay neighbor corners into cell 0's flooded crater bowl.
    {
        auto localizedFloodState = *state;
        configureColdSolidPlanetColumns(localizedFloodState, 20'000.0, 7'000.0, 275.0, 100'000.0);
        localizedFloodState.impactCraters.referenceGravityMetersPerSecondSquared = gravity;
        localizedFloodState.impactCraters.cellImpactFluencePerSquareKilometer.assign(grid.totalCellCount, 0.001F);
        localizedFloodState.impactCraters.cellImpactBurialDepthMeters.assign(grid.totalCellCount, 0.0F);
        localizedFloodState.impactCraters.cellImpactHistoryTracks.assign(grid.totalCellCount, {});
        static_cast<void>(localizedFloodState.impactCraters.macroCraters.append(floodCatalogCrater));
        std::vector<float> singleCellBurial(grid.totalCellCount, 0.0F);
        singleCellBurial[0U] = 5.0F;
        const columnImpacts::ColumnImpactSurfaceResurfacing localizedSurface{
            .cellStepResurfacingFraction = zeroResurfacing,
            .cellStepEruptiveBurialMeters = singleCellBurial,
        };
        const auto localizedAdvect =
            columnImpacts::advectAndRelaxColumnImpactCatalog(localizedFloodState, firstInterval, localizedSurface);
        const auto localizedIndex =
            crustalImpacts::buildImpactCraterSpatialIndex(grid, radiusMeters, localizedFloodState.impactCraters);
        const auto localizedGeometry =
            crustalImpacts::prepareObliqueCraterGeometry(localizedFloodState.impactCraters.macroCraters[0U]);
        const double localizedFloodLevel =
            -static_cast<double>(localizedFloodState.impactCraters.macroCraters[0U].excavationDepthMeters) + 5.0;
        double worstLocalizedDipMeters = 0.0;
        for (int rowIndex = -24; rowIndex <= 24; ++rowIndex) {
            for (int columnIndex = -24; columnIndex <= 24; ++columnIndex) {
                const double alongOffsetMeters = static_cast<double>(rowIndex) * 200.0;
                const double crossOffsetMeters = static_cast<double>(columnIndex) * 200.0;
                if (alongOffsetMeters * alongOffsetMeters + crossOffsetMeters * crossOffsetMeters > 4800.0 * 4800.0) {
                    continue;
                }
                const core::Vector3Double localizedProbe = core::normalizeVector(core::addVectors(
                    floodCraterCenter,
                    core::addVectors(
                        core::scaleVector(localizedGeometry.downrangeAxis, alongOffsetMeters / radiusMeters),
                        core::scaleVector(localizedGeometry.crossrangeAxis, crossOffsetMeters / radiusMeters))));
                const auto localizedSample = crustalImpacts::evaluateImpactCraterCatalogAtDirection(
                    grid, localizedFloodState.impactCraters, localizedIndex, localizedProbe, 0U);
                worstLocalizedDipMeters =
                    std::max(worstLocalizedDipMeters, localizedFloodLevel - localizedSample.elevationDeltaMeters);
            }
        }
        requireSimulationCondition(failures, localizedAdvect.has_value() && worstLocalizedDipMeters < 1.0e-3,
                                   "Localized single-cell volcanic flood leaks zero regolith dips from dry neighbors");
    }

    // Local R5 P1-3: active remote plate motion (>90 deg away) must preserve motionless cells' cellMaterialOrigin
    // bitwise and produce zero regolith shift (< 1e-12 m) on stationary plates.
    {
        auto remoteMotionState = *state;
        configureColdSolidPlanetColumns(remoteMotionState, 20'000.0, 7'000.0, 275.0, 100'000.0);
        remoteMotionState.impactCraters.cellImpactFluencePerSquareKilometer.assign(grid.totalCellCount, 0.002F);
        remoteMotionState.impactCraters.cellImpactBurialDepthMeters.assign(grid.totalCellCount, 0.0F);
        remoteMotionState.impactCraters.cellImpactHistoryTracks.assign(grid.totalCellCount, {});
        for (std::uint32_t cellIndex = 0U; cellIndex < grid.totalCellCount; ++cellIndex) {
            const bool isStationaryProbeCell = (cellIndex == 0U || cellIndex == 332U || cellIndex == 567U);
            const double hemisphereDot =
                core::computeDotProduct(grid.cellDirections[cellIndex], grid.cellDirections[0U]);
            if (!isStationaryProbeCell && hemisphereDot < -0.1) {
                remoteMotionState.plateVelocityEastMetersPerSecond[cellIndex] = 0.05;
            } else {
                remoteMotionState.plateVelocityEastMetersPerSecond[cellIndex] = 0.0;
                remoteMotionState.plateVelocityNorthMetersPerSecond[cellIndex] = 0.0;
            }
        }
        const auto remoteMotionAdvect =
            columnImpacts::advectAndRelaxColumnImpactCatalog(remoteMotionState, firstInterval, zeroSurface);
        const auto afterRemoteMotionIndex =
            crustalImpacts::buildImpactCraterSpatialIndex(grid, radiusMeters, remoteMotionState.impactCraters);
        const auto afterRemoteMotionSample = crustalImpacts::evaluateImpactGardenedRegolithAtDirection(
            grid, remoteMotionState.impactCraters, afterRemoteMotionIndex, boulderWorldDirection, 0U);
        bool allStationaryOriginsBitExact = true;
        for (const std::uint32_t stationaryCell : {0U, 332U, 567U}) {
            if (stationaryCell < grid.totalCellCount) {
                const auto& worldDirection = grid.cellDirections[stationaryCell];
                if (remoteMotionState.impactCraters.cellMaterialOriginX[stationaryCell] !=
                        static_cast<float>(worldDirection.coordinateX) ||
                    remoteMotionState.impactCraters.cellMaterialOriginY[stationaryCell] !=
                        static_cast<float>(worldDirection.coordinateY) ||
                    remoteMotionState.impactCraters.cellMaterialOriginZ[stationaryCell] !=
                        static_cast<float>(worldDirection.coordinateZ)) {
                    allStationaryOriginsBitExact = false;
                }
            }
        }
        requireSimulationCondition(failures,
                                   remoteMotionAdvect.has_value() && afterRemoteMotionIndex.hasAnyMaterialOriginDrift &&
                                       allStationaryOriginsBitExact,
                                   "Active remote plate motion preserves motionless cellMaterialOrigin bitwise");
        requireSimulationNear(failures, "Active remote plate motion causes zero regolith shift on stationary plate",
                              afterRemoteMotionSample.elevationDeltaMeters, motionlessAfterSample.elevationDeltaMeters,
                              1.0e-12, "m");
    }

    // Codex R5 P1 + Local R6 P3 non-vacuous hardening: 8 inline flooded basins (0..7) shifted ~7.5 km away so the
    // probe sits on their dry inner walls (interiorFloodWeight > 0.5, floodHead < -20 m — occupying all 8 inline slots
    // without clamping negative pre-flood depressions) while the 9th basin (slot 8, overflow vector) carries the
    // active 10 m floor flood that lifts genuine pre-flood dips (< -0.15 m on the 8-basin control) back to the lake.
    {
        auto eightInlineState = *state;
        configureColdSolidPlanetColumns(eightInlineState, 20'000.0, 7'000.0, 275.0, 100'000.0);
        eightInlineState.impactCraters.referenceGravityMetersPerSecondSquared = gravity;
        eightInlineState.impactCraters.cellImpactFluencePerSquareKilometer.assign(grid.totalCellCount, 0.002F);
        eightInlineState.impactCraters.cellImpactBurialDepthMeters.assign(grid.totalCellCount, 10.0F);
        eightInlineState.impactCraters.cellImpactHistoryTracks.assign(grid.totalCellCount, {});
        for (std::uint32_t cellIndex = 0U; cellIndex < grid.totalCellCount; ++cellIndex) {
            crustalImpacts::appendCellImpactHistoryKnot(
                eightInlineState.impactCraters.cellImpactHistoryTracks[cellIndex], 0.002, 10.0, 0.0);
        }
        const core::Vector3Double eastAxis = grid.cellEastTangents[0U];
        const core::Vector3Double northAxis = grid.cellNorthTangents[0U];
        // Probe on the 9th basin's flat floor annulus (+3.5 km east, outside its central uplift peak) while all 8
        // inline basins sit ~7.5 km further east (+11.0 km from center) so the probe lies on their dry inner walls.
        const core::Vector3Double flatFloorAnchor = core::normalizeVector(
            core::addVectors(floodCraterCenter, core::scaleVector(eastAxis, 3'500.0 / radiusMeters)));
        for (std::uint32_t basinIndex = 0U; basinIndex < 8U; ++basinIndex) {
            auto dryWallBasin = floodCatalogCrater;
            const double centerOffsetMeters = 11'000.0 + 40.0 * static_cast<double>(basinIndex);
            const core::Vector3Double shiftedCenter = core::normalizeVector(
                core::addVectors(floodCraterCenter, core::scaleVector(eastAxis, centerOffsetMeters / radiusMeters)));
            dryWallBasin.centerDirectionX = static_cast<float>(shiftedCenter.coordinateX);
            dryWallBasin.centerDirectionY = static_cast<float>(shiftedCenter.coordinateY);
            dryWallBasin.centerDirectionZ = static_cast<float>(shiftedCenter.coordinateZ);
            dryWallBasin.burialFillMeters = 0.4F;
            dryWallBasin.impactAzimuthRadians = 0.73F + 0.17F * static_cast<float>(basinIndex);
            dryWallBasin.morphologySeed = crustalImpacts::advanceDeterministicImpactHash(
                floodCatalogCrater.morphologySeed ^
                (static_cast<std::uint64_t>(basinIndex + 1U) * 0x9E3779B97F4A7C15ULL));
            static_cast<void>(eightInlineState.impactCraters.macroCraters.append(dryWallBasin));
        }
        auto nineOverlapState = eightInlineState;
        auto overflowBasin = floodCatalogCrater;
        overflowBasin.burialFillMeters = 10.0F;
        overflowBasin.impactAzimuthRadians = 0.73F + 0.17F * 8.0F;
        overflowBasin.morphologySeed =
            crustalImpacts::advanceDeterministicImpactHash(floodCatalogCrater.morphologySeed ^ 0xA5A5A5A5A5A5A5A5ULL);
        static_cast<void>(nineOverlapState.impactCraters.macroCraters.append(overflowBasin));

        const auto eightInlineIndex =
            crustalImpacts::buildImpactCraterSpatialIndex(grid, radiusMeters, eightInlineState.impactCraters);
        const auto nineOverlapIndex =
            crustalImpacts::buildImpactCraterSpatialIndex(grid, radiusMeters, nineOverlapState.impactCraters);

        bool foundNonVacuousOverflowProbe = false;
        bool overflowClampHeldOnAllProbes = true;
        std::uint32_t validDryWallProbeCount = 0U;
        double deepestEightInlineDipMeters = 0.0;
        double worstNineOverlapDipMeters = 0.0;
        for (int eastStep = -4; eastStep <= 4; ++eastStep) {
            for (int northStep = -6; northStep <= 6; ++northStep) {
                const core::Vector3Double overlapProbe = core::normalizeVector(core::addVectors(
                    flatFloorAnchor,
                    core::addVectors(
                        core::scaleVector(eastAxis, (static_cast<double>(eastStep) * 150.0) / radiusMeters),
                        core::scaleVector(northAxis, (static_cast<double>(northStep) * 150.0) / radiusMeters))));
                double macroSumEight = 0.0;
                bool allEightInlineActiveDryWall = true;
                for (std::size_t basinIndex = 0U; basinIndex < 8U; ++basinIndex) {
                    const auto& basinRecord = nineOverlapState.impactCraters.macroCraters[basinIndex];
                    const auto basinGeometry = crustalImpacts::prepareObliqueCraterGeometry(basinRecord);
                    const auto basinEvaluation = crustalImpacts::evaluatePreparedObliqueCraterAtDirection(
                        basinRecord, basinGeometry, overlapProbe, radiusMeters, nullptr, gravity, true, 1.0, false);
                    macroSumEight += basinEvaluation.elevationDeltaMeters;
                    if (!(basinEvaluation.interiorFlood.interiorFloodWeight > 0.5 &&
                          basinEvaluation.interiorFlood.floodHeadAboveUnburiedMeters < -20.0)) {
                        allEightInlineActiveDryWall = false;
                    }
                }
                if (!allEightInlineActiveDryWall) {
                    continue;
                }
                const auto& ninthRecord = nineOverlapState.impactCraters.macroCraters[8U];
                const auto ninthGeometry = crustalImpacts::prepareObliqueCraterGeometry(ninthRecord);
                const auto ninthEvaluation = crustalImpacts::evaluatePreparedObliqueCraterAtDirection(
                    ninthRecord, ninthGeometry, overlapProbe, radiusMeters, nullptr, gravity, true, 1.0, false);
                if (!(ninthEvaluation.interiorFlood.interiorFloodWeight > 0.9 &&
                      ninthEvaluation.interiorFlood.floodHeadAboveUnburiedMeters > 5.0)) {
                    continue;
                }
                ++validDryWallProbeCount;
                const double macroSumNine = macroSumEight + ninthEvaluation.elevationDeltaMeters;
                const std::uint32_t probeCellIndex = world::voronoiSphere::locateVoronoiCell(grid, overlapProbe);
                const auto eightInlineFull = crustalImpacts::evaluateImpactCraterCatalogAtDirection(
                    grid, eightInlineState.impactCraters, eightInlineIndex, overlapProbe, probeCellIndex);
                deepestEightInlineDipMeters =
                    std::min(deepestEightInlineDipMeters, eightInlineFull.elevationDeltaMeters - macroSumEight);
                if (eightInlineFull.elevationDeltaMeters < macroSumEight - 0.15) {
                    foundNonVacuousOverflowProbe = true;
                    const auto nineOverlapFull = crustalImpacts::evaluateImpactCraterCatalogAtDirection(
                        grid, nineOverlapState.impactCraters, nineOverlapIndex, overlapProbe, probeCellIndex);
                    worstNineOverlapDipMeters =
                        std::min(worstNineOverlapDipMeters, nineOverlapFull.elevationDeltaMeters - macroSumNine);
                    if (nineOverlapFull.elevationDeltaMeters < macroSumNine - 1.0e-3) {
                        overflowClampHeldOnAllProbes = false;
                    }
                }
            }
        }
        char overflowDiagnostic[256];
        std::snprintf(overflowDiagnostic, sizeof(overflowDiagnostic),
                      "Ninth overflow basin clamp (validProbes=%u deepestEightDip=%.4f m worstNineDip=%.6f m)",
                      validDryWallProbeCount, deepestEightInlineDipMeters, worstNineOverlapDipMeters);
        requireSimulationCondition(failures, foundNonVacuousOverflowProbe && overflowClampHeldOnAllProbes,
                                   overflowDiagnostic);
    }

    // Local R5 P2-2 + R6 P3 non-vacuous hardening: binary-search per azimuth for the EXACT polygonally warped radius
    // where interiorFloodWeight transitions > 0 -> == 0 across all 72 azimuths, straddle by +/- 1 mm, confirm genuine
    // nonzero optical signal (> 0.05) and zero jump (< 0.01) across split-cohort rim transitions.
    {
        auto splitRimState = *state;
        configureColdSolidPlanetColumns(splitRimState, 20'000.0, 7'000.0, 275.0, 100'000.0);
        splitRimState.impactCraters.referenceGravityMetersPerSecondSquared = gravity;
        splitRimState.impactCraters.cellImpactFluencePerSquareKilometer.assign(grid.totalCellCount, 0.002F);
        splitRimState.impactCraters.cellImpactBurialDepthMeters.assign(grid.totalCellCount, 20.0F);
        splitRimState.impactCraters.cellImpactHistoryTracks.assign(grid.totalCellCount, {});
        for (std::uint32_t cellIndex = 0U; cellIndex < grid.totalCellCount; ++cellIndex) {
            auto& track = splitRimState.impactCraters.cellImpactHistoryTracks[cellIndex];
            crustalImpacts::appendCellImpactHistoryKnot(track, 0.0, 0.0, 0.0);
            crustalImpacts::appendCellImpactHistoryKnot(track, 0.002, 10.0, 0.0);
        }
        auto deepFloodedCrater = floodCatalogCrater;
        deepFloodedCrater.burialFillMeters = 20.0F;
        static_cast<void>(splitRimState.impactCraters.macroCraters.append(deepFloodedCrater));
        const auto splitRimIndex =
            crustalImpacts::buildImpactCraterSpatialIndex(grid, radiusMeters, splitRimState.impactCraters);
        const auto splitRimGeometry = crustalImpacts::prepareObliqueCraterGeometry(deepFloodedCrater);
        std::uint32_t verifiedTransitionCount = 0U;
        double maximumObservedRimOpticalSignal = 0.0;
        double maximumRimOpticalJump = 0.0;
        for (int azimuthStep = 0; azimuthStep < 72; ++azimuthStep) {
            const double angleRadians = (2.0 * std::numbers::pi * static_cast<double>(azimuthStep)) / 72.0;
            const double radiusAtAngle = std::hypot(splitRimGeometry.semiMajorAxisMeters * std::cos(angleRadians),
                                                    splitRimGeometry.semiMinorAxisMeters * std::sin(angleRadians));
            const core::Vector3Double radialDirection = core::normalizeVector(
                core::addVectors(core::scaleVector(splitRimGeometry.downrangeAxis, std::cos(angleRadians)),
                                 core::scaleVector(splitRimGeometry.crossrangeAxis, std::sin(angleRadians))));
            double lowerOffsetMeters = 0.75 * radiusAtAngle;
            double upperOffsetMeters = 1.25 * radiusAtAngle;
            for (int bisectionStep = 0; bisectionStep < 32; ++bisectionStep) {
                const double midpointOffsetMeters = 0.5 * (lowerOffsetMeters + upperOffsetMeters);
                const core::Vector3Double midpointDirection = core::normalizeVector(core::addVectors(
                    floodCraterCenter, core::scaleVector(radialDirection, midpointOffsetMeters / radiusMeters)));
                const auto midpointEvaluation = crustalImpacts::evaluatePreparedObliqueCraterAtDirection(
                    deepFloodedCrater, splitRimGeometry, midpointDirection, radiusMeters, nullptr, gravity, true, 1.0,
                    false);
                if (midpointEvaluation.interiorFlood.interiorFloodWeight > 0.0) {
                    lowerOffsetMeters = midpointOffsetMeters;
                } else {
                    upperOffsetMeters = midpointOffsetMeters;
                }
            }
            const double boundaryOffsetMeters = 0.5 * (lowerOffsetMeters + upperOffsetMeters);
            const core::Vector3Double innerEdgeDirection = core::normalizeVector(core::addVectors(
                floodCraterCenter, core::scaleVector(radialDirection, (boundaryOffsetMeters - 1.0e-3) / radiusMeters)));
            const core::Vector3Double outerEdgeDirection = core::normalizeVector(core::addVectors(
                floodCraterCenter, core::scaleVector(radialDirection, (boundaryOffsetMeters + 1.0e-3) / radiusMeters)));
            const auto innerMacroEvaluation = crustalImpacts::evaluatePreparedObliqueCraterAtDirection(
                deepFloodedCrater, splitRimGeometry, innerEdgeDirection, radiusMeters, nullptr, gravity, true, 1.0,
                false);
            const auto outerMacroEvaluation = crustalImpacts::evaluatePreparedObliqueCraterAtDirection(
                deepFloodedCrater, splitRimGeometry, outerEdgeDirection, radiusMeters, nullptr, gravity, true, 1.0,
                false);
            if (innerMacroEvaluation.interiorFlood.interiorFloodWeight > 0.0 &&
                outerMacroEvaluation.interiorFlood.interiorFloodWeight == 0.0) {
                ++verifiedTransitionCount;
            }
            const auto innerSample = crustalImpacts::evaluateImpactCraterCatalogAtDirection(
                grid, splitRimState.impactCraters, splitRimIndex, innerEdgeDirection,
                world::voronoiSphere::locateVoronoiCell(grid, innerEdgeDirection));
            const auto outerSample = crustalImpacts::evaluateImpactCraterCatalogAtDirection(
                grid, splitRimState.impactCraters, splitRimIndex, outerEdgeDirection,
                world::voronoiSphere::locateVoronoiCell(grid, outerEdgeDirection));
            maximumObservedRimOpticalSignal = std::max(
                {maximumObservedRimOpticalSignal, innerSample.boulderCoverage, outerSample.boulderCoverage,
                 innerSample.ejectaRayIntensity, outerSample.ejectaRayIntensity, innerSample.brecciaDamageBoost,
                 outerSample.brecciaDamageBoost, innerSample.wallTalusFraction, outerSample.wallTalusFraction});
            maximumRimOpticalJump =
                std::max({maximumRimOpticalJump, std::abs(innerSample.boulderCoverage - outerSample.boulderCoverage),
                          std::abs(innerSample.ejectaRayIntensity - outerSample.ejectaRayIntensity),
                          std::abs(innerSample.brecciaDamageBoost - outerSample.brecciaDamageBoost),
                          std::abs(innerSample.wallTalusFraction - outerSample.wallTalusFraction)});
        }
        char rimDiagnostic[256];
        std::snprintf(rimDiagnostic, sizeof(rimDiagnostic),
                      "Split-cohort rim transitions (verified=%u/72 maximumSignal=%.4f maximumJump=%.6f)",
                      verifiedTransitionCount, maximumObservedRimOpticalSignal, maximumRimOpticalJump);
        requireSimulationCondition(failures,
                                   verifiedTransitionCount == 72U && maximumObservedRimOpticalSignal > 0.05 &&
                                       maximumRimOpticalJump < 0.01,
                                   rimDiagnostic);
    }

    // 1000 m fresh volcanic burial must extinguish gardened regolith and boulders cleanly (no hardcoded 30% floor).
    auto buriedRegolithCatalog = state->impactCraters;
    std::fill(buriedRegolithCatalog.cellImpactBurialDepthMeters.begin(),
              buriedRegolithCatalog.cellImpactBurialDepthMeters.end(), 1000.0F);
    const auto buriedRegolithIndex =
        crustalImpacts::buildImpactCraterSpatialIndex(grid, radiusMeters, buriedRegolithCatalog);
    const auto buriedRegolithSample = crustalImpacts::evaluateImpactGardenedRegolithAtDirection(
        grid, buriedRegolithCatalog, buriedRegolithIndex, boulderWorldDirection, 0U);
    requireSimulationCondition(failures,
                               std::abs(buriedRegolithSample.elevationDeltaMeters) < 1.0e-6 &&
                                   buriedRegolithSample.boulderCoverage < 1.0e-6,
                               "1000 m fresh burial extinguishes gardened regolith and field boulders completely");

    // Verify C^0 seam continuity across the +X/+Y cube-sphere face seam (~6 mm separation across x == y).
    const core::Vector3Double leftOfSeam = core::normalizeVector({1.0, 1.0 - 1.0e-9, 0.23});
    const core::Vector3Double rightOfSeam = core::normalizeVector({1.0 - 1.0e-9, 1.0, 0.23});
    const std::uint32_t seamCell = world::voronoiSphere::locateVoronoiCell(grid, leftOfSeam);
    const auto seamSampleLeft = crustalImpacts::evaluateImpactGardenedRegolithAtDirection(
        grid, state->impactCraters, bombardedIndex, leftOfSeam, seamCell);
    const auto seamSampleRight = crustalImpacts::evaluateImpactGardenedRegolithAtDirection(
        grid, state->impactCraters, bombardedIndex, rightOfSeam, seamCell);
    requireSimulationNear(failures, "Gardened regolith is continuous across cube-sphere face seam",
                          seamSampleLeft.elevationDeltaMeters, seamSampleRight.elevationDeltaMeters, 1.0e-3, "m");
}

void checkWithheldCraterAftermathValidationAndSensitivity(int& failures) {
    // 1. Withheld post-2007 LROC NAC boulder validation (independent of Bart & Melosh 2007's 18-crater fit):
    //    - Censorinus Crater (D = 3,800 m, Krishna & Kumar 2016, Icarus 264, 274-299): observed max boulder ~78 m.
    //    - Cone Crater (D = 340 m, Watkins et al. 2019, JGR Planets 124, 2754-2771): observed boulders up to ~8 m
    //      concentrated predominantly within 2 crater radii of the rim.
    constexpr double lunarGravityMetersPerSecondSquared = 1.62;
    const auto computeModelMaximumBoulderDiameterMeters = [](double craterDiameterMeters) noexcept {
        const double rimRadiusMeters = 0.5 * craterDiameterMeters;
        return std::min(crustalImpacts::ejectedBoulderMaximumDiameterCoefficient *
                            std::pow(craterDiameterMeters, 2.0 / 3.0),
                        crustalImpacts::ejectedBoulderMaximumRimRadiusFraction * rimRadiusMeters);
    };
    const double censorinusPredictedBoulderMeters = computeModelMaximumBoulderDiameterMeters(3'800.0);
    const double conePredictedBoulderMeters = computeModelMaximumBoulderDiameterMeters(340.0);
    requireSimulationNear(
        failures,
        "Bart & Melosh (2007) Eq. 2 matches withheld LROC NAC Censorinus (D=3.8 km, observed ~78 m) within 15%",
        censorinusPredictedBoulderMeters, 78.0, 0.15 * 78.0, "m");
    requireSimulationCondition(
        failures, conePredictedBoulderMeters >= 6.0 && conePredictedBoulderMeters <= 16.0,
        "Bart & Melosh (2007) Eq. 2 stays within factor < 2 of withheld LROC NAC Cone Crater (D=340 m, observed ~8 m)");

    // Verify real aftermath morphology concentrates ejecta boulders within <= 2.0 R vs outer apron 2.3..3.0 R on BOTH
    // withheld LROC NAC crater scales (Cone 340 m & Censorinus 3,800 m) at lunar gravity.
    constexpr double lunarRadiusMeters = 1'737'400.0;
    const core::Vector3Double craterCenter{0.0, 1.0, 0.0};
    for (const double withheldDiameterMeters : {340.0, 3'800.0}) {
        const auto dimensions = crustalImpacts::computeVolumeConservingCraterDimensions(
            withheldDiameterMeters, lunarGravityMetersPerSecondSquared);
        const crustalImpacts::ImpactCraterRecord crater{
            .centerDirectionX = 0.0F,
            .centerDirectionY = 1.0F,
            .centerDirectionZ = 0.0F,
            .rimRadiusMeters = static_cast<float>(dimensions.rimRadiusMeters),
            .excavationDepthMeters = static_cast<float>(dimensions.excavationDepthMeters),
            .rimHeightMeters = static_cast<float>(dimensions.rimHeightMeters),
            .centralUpliftHeightMeters = static_cast<float>(dimensions.centralUpliftHeightMeters),
            .complexityBlend = static_cast<float>(dimensions.complexityBlend),
            .impactAngleRadians = static_cast<float>(0.5 * std::numbers::pi),
            .impactAzimuthRadians = 0.42F,
            .morphologySeed = crustalImpacts::computeImmutableBirthMorphologySeed(
                craterCenter, dimensions.rimRadiusMeters, 0.5 * std::numbers::pi, 0.42),
        };
        const auto geometry = crustalImpacts::prepareObliqueCraterGeometry(crater);
        double proximalBoulderSum = 0.0;
        double distalBoulderSum = 0.0;
        std::uint32_t proximalSampleCount = 0U;
        std::uint32_t distalSampleCount = 0U;
        for (int radiusStep = 0; radiusStep < 16; ++radiusStep) {
            const double normalizedRadius = 1.05 + 0.12 * static_cast<double>(radiusStep);
            const double offsetMeters = normalizedRadius * geometry.rimRadiusMeters;
            for (int azimuthStep = 0; azimuthStep < 256; ++azimuthStep) {
                const double angleRadians = (2.0 * std::numbers::pi * static_cast<double>(azimuthStep)) / 256.0;
                const core::Vector3Double probeDirection = core::normalizeVector(core::addVectors(
                    craterCenter,
                    core::addVectors(core::scaleVector(geometry.downrangeAxis,
                                                       (offsetMeters * std::cos(angleRadians)) / lunarRadiusMeters),
                                     core::scaleVector(geometry.crossrangeAxis,
                                                       (offsetMeters * std::sin(angleRadians)) / lunarRadiusMeters))));
                const auto evaluation = crustalImpacts::evaluatePreparedObliqueCraterAtDirection(
                    crater, geometry, probeDirection, lunarRadiusMeters, nullptr, lunarGravityMetersPerSecondSquared,
                    true, 1.0, false);
                if (normalizedRadius <= 1.95) {
                    proximalBoulderSum += evaluation.boulderCoverage;
                    ++proximalSampleCount;
                } else if (normalizedRadius >= 2.25) {
                    distalBoulderSum += evaluation.boulderCoverage;
                    ++distalSampleCount;
                }
            }
        }
        const double proximalMeanBoulder = proximalBoulderSum / static_cast<double>(proximalSampleCount);
        const double distalMeanBoulder = distalBoulderSum / static_cast<double>(distalSampleCount);
        char boulderDiagnostic[256];
        std::snprintf(boulderDiagnostic, sizeof(boulderDiagnostic),
                      "Withheld LROC crater boulder concentration (D=%.0f m proximal=%.5f distal=%.5f)",
                      withheldDiameterMeters, proximalMeanBoulder, distalMeanBoulder);
        requireSimulationCondition(
            failures, proximalMeanBoulder > 1.0e-3 && proximalMeanBoulder > 2.0 * distalMeanBoulder, boulderDiagnostic);
    }

    // 2. Withheld LROC lunar mare (~2-4 m) vs ancient highlands (~6-8 m) regolith contrast (Bart et al. 2011,
    //    Icarus 215(2), 485-490) AND reproducible 0.5x / 1.0x / 2.0x sensitivity sweep across all 3 uncalibrated
    //    continuum parameters: gardenedRegolithSaturationFluencePerSquareKilometer,
    //    gardenedRegolithBurialAttenuationDepthMeters, and ejectaOpticalBlanketingScaleMeters.
    planetColumns::PlanetParameters parameters{};
    parameters.seed = 42U;
    parameters.subdivisionLevel = 2U;
    parameters.mixingAmplitude = 0.0;
    parameters.uniformInsolationControl = true;
    parameters.enableAtmosphere = false;
    const auto state = planetEvolution::initializePlanetColumns(parameters);
    requireSimulationCondition(failures, state.has_value(), "Validation fixture initializes PlanetColumns");
    if (!state.has_value()) {
        return;
    }
    const auto& grid = *state->grid;
    const double planetRadiusMeters = state->parameters.referenceRadiusMeters;

    const auto measureRegolithPatch = [&](double fluencePerSquareKilometer, double burialDepthMeters,
                                          double& meanElevationOut, double& rootMeanSquareElevationOut) {
        auto catalog = state->impactCraters;
        catalog.cellImpactFluencePerSquareKilometer.assign(grid.totalCellCount,
                                                           static_cast<float>(fluencePerSquareKilometer));
        catalog.cellImpactBurialDepthMeters.assign(grid.totalCellCount, static_cast<float>(burialDepthMeters));
        catalog.cellImpactHistoryTracks.assign(grid.totalCellCount, {});
        const auto spatialIndex = crustalImpacts::buildImpactCraterSpatialIndex(grid, planetRadiusMeters, catalog);
        const core::Vector3Double patchCenter = grid.cellDirections[0U];
        const core::Vector3Double eastAxis = grid.cellEastTangents[0U];
        const core::Vector3Double northAxis = grid.cellNorthTangents[0U];
        double elevationSum = 0.0;
        double elevationSquaredSum = 0.0;
        constexpr int patchSide = 16;
        for (int rowIndex = 0; rowIndex < patchSide; ++rowIndex) {
            for (int columnIndex = 0; columnIndex < patchSide; ++columnIndex) {
                const double eastMeters = (static_cast<double>(columnIndex) - 7.5) * 19.0;
                const double northMeters = (static_cast<double>(rowIndex) - 7.5) * 19.0;
                const core::Vector3Double probeDirection = core::normalizeVector(core::addVectors(
                    patchCenter, core::addVectors(core::scaleVector(eastAxis, eastMeters / planetRadiusMeters),
                                                  core::scaleVector(northAxis, northMeters / planetRadiusMeters))));
                const auto sample = crustalImpacts::evaluateImpactGardenedRegolithAtDirection(
                    grid, catalog, spatialIndex, probeDirection, 0U);
                elevationSum += sample.elevationDeltaMeters;
                elevationSquaredSum += sample.elevationDeltaMeters * sample.elevationDeltaMeters;
            }
        }
        const double sampleCount = static_cast<double>(patchSide * patchSide);
        meanElevationOut = elevationSum / sampleCount;
        rootMeanSquareElevationOut = std::sqrt(elevationSquaredSum / sampleCount);
    };

    // 2a. Withheld mare (0.0006 km^-2 fluence, 8 m flood burial) vs highlands (0.010 km^-2, 0 m burial) contrast.
    double mareMeanElevationMeters = 0.0;
    double mareRootMeanSquareElevationMeters = 0.0;
    double highlandsMeanElevationMeters = 0.0;
    double highlandsRootMeanSquareElevationMeters = 0.0;
    measureRegolithPatch(0.0006, 8.0, mareMeanElevationMeters, mareRootMeanSquareElevationMeters);
    measureRegolithPatch(0.010, 0.0, highlandsMeanElevationMeters, highlandsRootMeanSquareElevationMeters);
    requireSimulationCondition(
        failures,
        mareRootMeanSquareElevationMeters > 0.05 &&
            highlandsRootMeanSquareElevationMeters > 1.8 * mareRootMeanSquareElevationMeters &&
            std::abs(mareMeanElevationMeters) < 0.25 * mareRootMeanSquareElevationMeters &&
            std::abs(highlandsMeanElevationMeters) < 0.25 * highlandsRootMeanSquareElevationMeters,
        "Gardened regolith reproduces Bart et al. (2011) mare < highlands maturity contrast with zero-mean balance");

    // 2b. Reproducible 0.5x / 1.0x / 2.0x sensitivity sweep for gardenedRegolithSaturationFluencePerSquareKilometer
    //     (scaling saturation fluence by k is algebraically identical to scaling input fluence by 1/k).
    std::array<double, 3U> saturationSweepRootMeanSquareMeters{};
    constexpr std::array<double, 3U> sensitivityFactors{0.5, 1.0, 2.0};
    for (std::size_t factorIndex = 0U; factorIndex < sensitivityFactors.size(); ++factorIndex) {
        double unusedMeanMeters = 0.0;
        measureRegolithPatch(0.0006 / sensitivityFactors[factorIndex], 0.0, unusedMeanMeters,
                             saturationSweepRootMeanSquareMeters[factorIndex]);
    }
    requireSimulationCondition(
        failures,
        saturationSweepRootMeanSquareMeters[0U] > saturationSweepRootMeanSquareMeters[1U] &&
            saturationSweepRootMeanSquareMeters[1U] > saturationSweepRootMeanSquareMeters[2U] &&
            saturationSweepRootMeanSquareMeters[2U] > 0.05 &&
            saturationSweepRootMeanSquareMeters[0U] < 3.0 * saturationSweepRootMeanSquareMeters[2U],
        "gardenedRegolithSaturationFluencePerSquareKilometer 0.5x/1.0x/2.0x sweep stays strictly monotonic & bounded");

    // 2c. Reproducible 0.5x / 1.0x / 2.0x sensitivity sweep for gardenedRegolithBurialAttenuationDepthMeters
    //     evaluated directly on a 10 m buried mare-like surface (0.001 km^-2) vs unburied highlands (0.010 km^-2).
    auto burialSensitivityCatalog = state->impactCraters;
    burialSensitivityCatalog.cellImpactFluencePerSquareKilometer.assign(grid.totalCellCount, 0.001F);
    burialSensitivityCatalog.cellImpactBurialDepthMeters.assign(grid.totalCellCount, 10.0F);
    burialSensitivityCatalog.cellImpactHistoryTracks.assign(grid.totalCellCount, {});
    burialSensitivityCatalog.cellImpactFluencePerSquareKilometer[1U] = 0.010F;
    burialSensitivityCatalog.cellImpactBurialDepthMeters[1U] = 0.0F;
    std::array<double, 3U> burialSweepMareStrength{};
    bool mareBelowHighlandsAcrossAllBurialScales = true;
    for (std::size_t factorIndex = 0U; factorIndex < sensitivityFactors.size(); ++factorIndex) {
        const double burialScaleMeters =
            crustalImpacts::gardenedRegolithBurialAttenuationDepthMeters * sensitivityFactors[factorIndex];
        burialSweepMareStrength[factorIndex] =
            crustalImpacts::detail::computeVertexGardenedRegolithStrengthForBurialScale(burialSensitivityCatalog, 0U,
                                                                                        burialScaleMeters);
        const double highlandsStrength = crustalImpacts::detail::computeVertexGardenedRegolithStrengthForBurialScale(
            burialSensitivityCatalog, 1U, burialScaleMeters);
        if (!(burialSweepMareStrength[factorIndex] < 0.75 * highlandsStrength)) {
            mareBelowHighlandsAcrossAllBurialScales = false;
        }
    }
    requireSimulationCondition(
        failures,
        burialSweepMareStrength[0U] > 0.10 && burialSweepMareStrength[0U] < burialSweepMareStrength[1U] &&
            burialSweepMareStrength[1U] < burialSweepMareStrength[2U] && burialSweepMareStrength[2U] < 0.90 &&
            mareBelowHighlandsAcrossAllBurialScales,
        "gardenedRegolithBurialAttenuationDepthMeters 0.5x/1.0x/2.0x sweep stays monotonic & preserves mare<highlands");

    // 2d. Reproducible 0.5x / 1.0x / 2.0x sensitivity sweep for ejectaOpticalBlanketingScaleMeters evaluated on the
    //     authoritative continuous ejecta thickness of a 200 m simple crater at 2.40 R (zero geometry/volume impact).
    const auto smallCraterDimensions = crustalImpacts::computeVolumeConservingCraterDimensions(
        200.0, crustalImpacts::earthReferenceSurfaceGravityMetersPerSecondSquared);
    const crustalImpacts::ImpactCraterRecord smallCrater{
        .centerDirectionX = 0.0F,
        .centerDirectionY = 1.0F,
        .centerDirectionZ = 0.0F,
        .rimRadiusMeters = static_cast<float>(smallCraterDimensions.rimRadiusMeters),
        .excavationDepthMeters = static_cast<float>(smallCraterDimensions.excavationDepthMeters),
        .rimHeightMeters = static_cast<float>(smallCraterDimensions.rimHeightMeters),
        .centralUpliftHeightMeters = static_cast<float>(smallCraterDimensions.centralUpliftHeightMeters),
        .complexityBlend = static_cast<float>(smallCraterDimensions.complexityBlend),
        .impactAngleRadians = static_cast<float>(0.5 * std::numbers::pi),
        .impactAzimuthRadians = 0.0F,
        .morphologySeed = crustalImpacts::computeImmutableBirthMorphologySeed(
            craterCenter, smallCraterDimensions.rimRadiusMeters, 0.5 * std::numbers::pi, 0.0),
    };
    const auto smallGeometry = crustalImpacts::prepareObliqueCraterGeometry(smallCrater);
    const core::Vector3Double ejectaProbeDirection = core::normalizeVector(
        core::addVectors(craterCenter, core::scaleVector(smallGeometry.downrangeAxis,
                                                         (2.40 * smallGeometry.rimRadiusMeters) / planetRadiusMeters)));
    const auto smallCraterSample = crustalImpacts::evaluatePreparedObliqueCraterAtDirection(
        smallCrater, smallGeometry, ejectaProbeDirection, planetRadiusMeters, nullptr,
        crustalImpacts::earthReferenceSurfaceGravityMetersPerSecondSquared, true, 1.0, false);
    std::array<double, 3U> opticalBlanketSweep{};
    for (std::size_t factorIndex = 0U; factorIndex < sensitivityFactors.size(); ++factorIndex) {
        const double blanketingScaleMeters =
            crustalImpacts::ejectaOpticalBlanketingScaleMeters * sensitivityFactors[factorIndex];
        opticalBlanketSweep[factorIndex] =
            -std::expm1(-std::min(smallCraterSample.ejectaThicknessMeters / blanketingScaleMeters, 24.0));
    }
    char blanketingDiagnostic[256];
    std::snprintf(blanketingDiagnostic, sizeof(blanketingDiagnostic),
                  "ejectaOpticalBlanketingScaleMeters 0.5x/1x/2x sweep (ejecta=%.4f m blankets=%.4f/%.4f/%.4f)",
                  smallCraterSample.ejectaThicknessMeters, opticalBlanketSweep[0U], opticalBlanketSweep[1U],
                  opticalBlanketSweep[2U]);
    requireSimulationCondition(failures,
                               smallCraterSample.ejectaThicknessMeters > 0.05 &&
                                   opticalBlanketSweep[0U] > opticalBlanketSweep[1U] &&
                                   opticalBlanketSweep[1U] > opticalBlanketSweep[2U] &&
                                   opticalBlanketSweep[2U] > 0.10 && opticalBlanketSweep[0U] < 0.999,
                               blanketingDiagnostic);
}

void checkRegionalImpactCraterSetExactParityAcrossShearedAndFloodedRegimes(int& failures) {
    planetColumns::PlanetParameters parameters{};
    parameters.seed = 42U;
    parameters.subdivisionLevel = 3U;
    parameters.mixingAmplitude = 0.0;
    parameters.uniformInsolationControl = true;
    parameters.enableAtmosphere = false;
    auto state = planetEvolution::initializePlanetColumns(parameters);
    requireSimulationCondition(failures, state.has_value(), "L3 initializes for regional crater hoisting parity");
    if (!state) {
        return;
    }

    const auto& grid = *state->grid;
    const double planetRadiusMeters = state->parameters.referenceRadiusMeters;
    const double gravityMetersPerSecondSquared = state->parameters.surfaceGravityMetersPerSecondSquared;
    const double cellSpacingMeters =
        planetRadiusMeters * std::sqrt((4.0 * std::numbers::pi) / static_cast<double>(grid.totalCellCount));

    auto makeLocalPatchDirections = [&](const core::Vector3Double& centerUnit, double halfWidthMeters,
                                        std::array<core::Vector3Double, 4U>& cornersOut,
                                        std::vector<core::Vector3Double>& interiorGridOut) {
        core::Vector3Double eastAxis{};
        core::Vector3Double northAxis{};
        core::computeLocalEastNorthTangents(centerUnit, eastAxis, northAxis);
        const auto pointAt = [&](double eastMeters, double northMeters) noexcept {
            return core::normalizeVector(core::addVectors(
                centerUnit, core::addVectors(core::scaleVector(eastAxis, eastMeters / planetRadiusMeters),
                                             core::scaleVector(northAxis, northMeters / planetRadiusMeters))));
        };
        cornersOut = {
            pointAt(-halfWidthMeters, -halfWidthMeters),
            pointAt(halfWidthMeters, -halfWidthMeters),
            pointAt(-halfWidthMeters, halfWidthMeters),
            pointAt(halfWidthMeters, halfWidthMeters),
        };
        interiorGridOut.clear();
        interiorGridOut.reserve(81U);
        for (int southIndex = -4; southIndex <= 4; ++southIndex) {
            for (int eastIndex = -4; eastIndex <= 4; ++eastIndex) {
                interiorGridOut.push_back(pointAt(0.25 * static_cast<double>(eastIndex) * halfWidthMeters,
                                                  0.25 * static_cast<double>(southIndex) * halfWidthMeters));
            }
        }
    };

    auto verifyPatchParity = [&](const char* caseLabel, const crustalImpacts::ImpactCraterCatalog& catalog,
                                 const crustalImpacts::ImpactCraterSpatialIndex& spatialIndex,
                                 const core::Vector3Double& centerUnit, double halfWidthMeters,
                                 bool expectValidHoisting, bool expectAllBandsHoisted) {
        std::array<core::Vector3Double, 4U> corners{};
        std::vector<core::Vector3Double> probeDirections;
        makeLocalPatchDirections(centerUnit, halfWidthMeters, corners, probeDirections);
        const std::uint32_t centerCell = world::voronoiSphere::locateVoronoiCell(grid, centerUnit);
        const double regionRadiusMeters = std::sqrt(2.0) * halfWidthMeters * 1.02;

        crustalImpacts::RegionalImpactCraterSet regionSet{};
        crustalImpacts::prepareRegionalImpactCraterSet(grid, catalog, spatialIndex, centerUnit, regionRadiusMeters,
                                                       corners, centerCell, regionSet);
        if (expectValidHoisting) {
            requireSimulationCondition(failures, regionSet.valid, caseLabel);
        }
        if (expectAllBandsHoisted) {
            requireSimulationCondition(failures, regionSet.hoistedEndBandIndex == crustalImpacts::mesoscaleBandCount,
                                       caseLabel);
        }

        double maximumElevationError = 0.0;
        double maximumOpticalError = 0.0;
        double maximumElevationOnlyError = 0.0;
        for (const auto& probeDirection : probeDirections) {
            const auto location = world::voronoiSphere::locateDelaunayBarycentric(grid, probeDirection);
            const auto referenceSample = crustalImpacts::evaluateImpactCraterCatalogAtDirection(
                grid, catalog, spatialIndex, probeDirection, location.nearestCellIndex, false, false,
                &location.vertexCellIndices, &location.barycentricWeights);
            const auto hoistedSample = crustalImpacts::evaluateRegionalImpactCraterSetAtDirection(
                grid, catalog, spatialIndex, regionSet, probeDirection, location.nearestCellIndex,
                &location.vertexCellIndices, &location.barycentricWeights, crustalImpacts::mesoscaleBandCount, true,
                false, false);
            const auto elevationOnlySample = crustalImpacts::evaluateRegionalImpactCraterSetAtDirection(
                grid, catalog, spatialIndex, regionSet, probeDirection, location.nearestCellIndex,
                &location.vertexCellIndices, &location.barycentricWeights, crustalImpacts::mesoscaleBandCount, true,
                false, true);

            maximumElevationError = std::max(maximumElevationError, std::abs(hoistedSample.elevationDeltaMeters -
                                                                             referenceSample.elevationDeltaMeters));
            maximumElevationOnlyError =
                std::max(maximumElevationOnlyError,
                         std::abs(elevationOnlySample.elevationDeltaMeters - referenceSample.elevationDeltaMeters));
            const double opticalDifference = std::max({
                std::abs(hoistedSample.excavationDepthMeters - referenceSample.excavationDepthMeters),
                std::abs(hoistedSample.exposedOpticalExcavationDepthMeters -
                         referenceSample.exposedOpticalExcavationDepthMeters),
                std::abs(hoistedSample.wallTalusFraction - referenceSample.wallTalusFraction),
                std::abs(hoistedSample.ejectaThicknessMeters - referenceSample.ejectaThicknessMeters),
                std::abs(hoistedSample.excavatedEjectaStrataDepthMeters -
                         referenceSample.excavatedEjectaStrataDepthMeters),
                std::abs(hoistedSample.ejectaRayIntensity - referenceSample.ejectaRayIntensity),
                std::abs(hoistedSample.boulderCoverage - referenceSample.boulderCoverage),
                std::abs(hoistedSample.brecciaDamageBoost - referenceSample.brecciaDamageBoost),
                std::abs(hoistedSample.regolithRoughnessVariation - referenceSample.regolithRoughnessVariation),
            });
            maximumOpticalError = std::max(maximumOpticalError, opticalDifference);
        }
        requireSimulationNear(failures, caseLabel, maximumElevationError, 0.0, 1.0e-12, "m");
        requireSimulationNear(failures, caseLabel, maximumOpticalError, 0.0, 1.0e-12, "optical");
        requireSimulationNear(failures, caseLabel, maximumElevationOnlyError, 0.0, 1.0e-12, "m");
    };

    auto makeBaseCatalog = [&]() {
        crustalImpacts::ImpactCraterCatalog catalog = state->impactCraters;
        catalog.bombardmentSeed = 0x517CC1B727220A95ULL;
        catalog.referenceGravityMetersPerSecondSquared = gravityMetersPerSecondSquared;
        catalog.cellImpactFluencePerSquareKilometer.assign(grid.totalCellCount, 0.008F);
        catalog.cellSurfaceGenerationId.assign(grid.totalCellCount, 1U);
        catalog.cellImpactBurialDepthMeters.assign(grid.totalCellCount, 0.0F);
        catalog.cellImpactDegradation.assign(grid.totalCellCount, 0.0F);
        catalog.cellImpactHistoryTracks.assign(grid.totalCellCount, {});
        catalog.cellMaterialOriginX.resize(grid.totalCellCount);
        catalog.cellMaterialOriginY.resize(grid.totalCellCount);
        catalog.cellMaterialOriginZ.resize(grid.totalCellCount);
        for (std::uint32_t cellIndex = 0U; cellIndex < grid.totalCellCount; ++cellIndex) {
            catalog.cellMaterialOriginX[cellIndex] = static_cast<float>(grid.cellDirections[cellIndex].coordinateX);
            catalog.cellMaterialOriginY[cellIndex] = static_cast<float>(grid.cellDirections[cellIndex].coordinateY);
            catalog.cellMaterialOriginZ[cellIndex] = static_cast<float>(grid.cellDirections[cellIndex].coordinateZ);
        }
        return catalog;
    };

    // Case A: Drifted & strongly sheared (~9x stretch) homogeneous triangle exercising 2D cube-face tile-box hoisting.
    {
        auto catalog = makeBaseCatalog();
        const auto& triangle = grid.triangles[0U];
        const std::uint32_t vertexZero = triangle.vertexIndices[0U];
        const std::uint32_t vertexOne = triangle.vertexIndices[1U];
        const std::uint32_t vertexTwo = triangle.vertexIndices[2U];
        const core::Vector3Double originAnchor = core::normalizeVector(core::Vector3Double{0.35, 0.86, 0.37});
        core::Vector3Double tangentEast{};
        core::Vector3Double tangentNorth{};
        core::computeLocalEastNorthTangents(originAnchor, tangentEast, tangentNorth);
        const core::Vector3Double interiorWorldCenter = core::normalizeVector(
            core::addVectors(core::scaleVector(grid.cellDirections[vertexZero], 0.50),
                             core::addVectors(core::scaleVector(grid.cellDirections[vertexOne], 0.25),
                                              core::scaleVector(grid.cellDirections[vertexTwo], 0.25))));
        const double triangleArcRadians = std::acos(std::clamp(
            core::computeDotProduct(grid.cellDirections[vertexZero], grid.cellDirections[vertexOne]), -1.0, 1.0));
        const core::Vector3Double shearedOriginZero = originAnchor;
        const core::Vector3Double shearedOriginOne = core::normalizeVector(
            core::addVectors(originAnchor, core::scaleVector(tangentEast, 9.0 * triangleArcRadians)));
        const core::Vector3Double shearedOriginTwo = core::normalizeVector(
            core::addVectors(originAnchor, core::scaleVector(tangentNorth, 4.0 * triangleArcRadians)));
        const auto writeOrigin = [&](std::uint32_t cellIndex, const core::Vector3Double& originUnit) {
            catalog.cellMaterialOriginX[cellIndex] = static_cast<float>(originUnit.coordinateX);
            catalog.cellMaterialOriginY[cellIndex] = static_cast<float>(originUnit.coordinateY);
            catalog.cellMaterialOriginZ[cellIndex] = static_cast<float>(originUnit.coordinateZ);
        };
        writeOrigin(vertexZero, shearedOriginZero);
        writeOrigin(vertexOne, shearedOriginOne);
        writeOrigin(vertexTwo, shearedOriginTwo);

        const auto macroDimensions =
            crustalImpacts::computeVolumeConservingCraterDimensions(18'000.0, gravityMetersPerSecondSquared);
        static_cast<void>(catalog.macroCraters.append(crustalImpacts::ImpactCraterRecord{
            .centerDirectionX = static_cast<float>(interiorWorldCenter.coordinateX),
            .centerDirectionY = static_cast<float>(interiorWorldCenter.coordinateY),
            .centerDirectionZ = static_cast<float>(interiorWorldCenter.coordinateZ),
            .rimRadiusMeters = static_cast<float>(macroDimensions.rimRadiusMeters),
            .excavationDepthMeters = static_cast<float>(macroDimensions.excavationDepthMeters),
            .rimHeightMeters = static_cast<float>(macroDimensions.rimHeightMeters),
            .centralUpliftHeightMeters = static_cast<float>(macroDimensions.centralUpliftHeightMeters),
            .complexityBlend = static_cast<float>(macroDimensions.complexityBlend),
            .impactAngleRadians = static_cast<float>(0.18),
            .impactAzimuthRadians = 0.75F,
            .hostCellIndex = vertexZero,
        }));
        const auto spatialIndex = crustalImpacts::buildImpactCraterSpatialIndex(grid, planetRadiusMeters, catalog);
        verifyPatchParity("Regional crater set exact parity on 9x sheared homogeneous triangle (2D tile-box hoisting)",
                          catalog, spatialIndex, interiorWorldCenter, 128.0, true, true);
    }

    // Case B: Mixed-generation remelt seam crossing inside a drifted region.
    {
        auto catalog = makeBaseCatalog();
        const auto& triangle = grid.triangles[0U];
        const std::uint32_t vertexZero = triangle.vertexIndices[0U];
        const std::uint32_t vertexOne = triangle.vertexIndices[1U];
        const std::uint32_t vertexTwo = triangle.vertexIndices[2U];
        catalog.cellSurfaceGenerationId[vertexTwo] = 2U;
        catalog.cellImpactFluencePerSquareKilometer[vertexTwo] = 0.005F;
        const core::Vector3Double seamCenter = core::normalizeVector(
            core::addVectors(core::scaleVector(grid.cellDirections[vertexZero], 0.40),
                             core::addVectors(core::scaleVector(grid.cellDirections[vertexOne], 0.25),
                                              core::scaleVector(grid.cellDirections[vertexTwo], 0.35))));
        for (std::uint32_t cellIndex = 0U; cellIndex < grid.totalCellCount; ++cellIndex) {
            const core::Vector3Double drifted = crustalImpacts::rotateDirectionMinimal(
                core::Vector3Double{0.0, 1.0, 0.0}, core::normalizeVector(core::Vector3Double{0.12, 0.99, 0.07}),
                grid.cellDirections[cellIndex]);
            catalog.cellMaterialOriginX[cellIndex] = static_cast<float>(drifted.coordinateX);
            catalog.cellMaterialOriginY[cellIndex] = static_cast<float>(drifted.coordinateY);
            catalog.cellMaterialOriginZ[cellIndex] = static_cast<float>(drifted.coordinateZ);
        }
        const auto spatialIndex = crustalImpacts::buildImpactCraterSpatialIndex(grid, planetRadiusMeters, catalog);
        verifyPatchParity("Regional crater set exact parity across mixed-generation remelt seam", catalog, spatialIndex,
                          seamCenter, 64.0, true, false);
    }

    // Case C: Cube-sphere face seam straddling +X/+Y boundary.
    {
        auto catalog = makeBaseCatalog();
        const core::Vector3Double cubeSeamCenter = core::normalizeVector(core::Vector3Double{1.0, 1.0, 0.15});
        const auto spatialIndex = crustalImpacts::buildImpactCraterSpatialIndex(grid, planetRadiusMeters, catalog);
        verifyPatchParity("Regional crater set exact parity across cube-sphere face seam", catalog, spatialIndex,
                          cubeSeamCenter, 128.0, true, false);
    }

    // Case D: Flooded macro basin with split pre-flood/post-flood mesoscale cohorts & chronological regolith.
    {
        auto catalog = makeBaseCatalog();
        const core::Vector3Double basinCenter = grid.cellDirections[0U];
        for (std::uint32_t cellIndex = 0U; cellIndex < grid.totalCellCount; ++cellIndex) {
            auto& track = catalog.cellImpactHistoryTracks[cellIndex];
            crustalImpacts::appendCellImpactHistoryKnot(track, 0.0, 0.0, 0.0);
            crustalImpacts::appendCellImpactHistoryKnot(track, 0.004, 450.0, 0.15);
            crustalImpacts::appendCellImpactHistoryKnot(track, 0.008, 450.0, 0.20);
            catalog.cellImpactBurialDepthMeters[cellIndex] = 450.0F;
        }
        const auto basinDimensions =
            crustalImpacts::computeVolumeConservingCraterDimensions(30'000.0, gravityMetersPerSecondSquared);
        static_cast<void>(catalog.macroCraters.append(crustalImpacts::ImpactCraterRecord{
            .centerDirectionX = static_cast<float>(basinCenter.coordinateX),
            .centerDirectionY = static_cast<float>(basinCenter.coordinateY),
            .centerDirectionZ = static_cast<float>(basinCenter.coordinateZ),
            .rimRadiusMeters = static_cast<float>(basinDimensions.rimRadiusMeters),
            .excavationDepthMeters = static_cast<float>(basinDimensions.excavationDepthMeters),
            .rimHeightMeters = static_cast<float>(basinDimensions.rimHeightMeters),
            .centralUpliftHeightMeters = static_cast<float>(basinDimensions.centralUpliftHeightMeters),
            .burialFillMeters = 450.0F,
            .complexityBlend = static_cast<float>(basinDimensions.complexityBlend),
            .impactAngleRadians = static_cast<float>(0.45 * std::numbers::pi),
            .impactAzimuthRadians = 0.25F,
            .hostCellIndex = 0U,
        }));
        const auto spatialIndex = crustalImpacts::buildImpactCraterSpatialIndex(grid, planetRadiusMeters, catalog);
        verifyPatchParity("Regional crater set exact parity inside flooded macro basin with split-cohort regolith",
                          catalog, spatialIndex, basinCenter, 128.0, true, false);

        // Case E: Oversized horizon region fallback + smaller endBandIndex fallback guard.
        std::array<core::Vector3Double, 4U> corners{};
        std::vector<core::Vector3Double> probes;
        makeLocalPatchDirections(basinCenter, 128.0, corners, probes);
        crustalImpacts::RegionalImpactCraterSet oversizedRegion{};
        crustalImpacts::prepareRegionalImpactCraterSet(grid, catalog, spatialIndex, basinCenter,
                                                       0.35 * cellSpacingMeters, corners, 0U, oversizedRegion);
        requireSimulationCondition(failures, !oversizedRegion.valid,
                                   "Regional crater set rejects oversized horizon regions cleanly");
        const auto oversizedSample = crustalImpacts::evaluateRegionalImpactCraterSetAtDirection(
            grid, catalog, spatialIndex, oversizedRegion, basinCenter, 0U);
        const auto directSample =
            crustalImpacts::evaluateImpactCraterCatalogAtDirection(grid, catalog, spatialIndex, basinCenter, 0U);
        requireSimulationNear(failures, "Oversized horizon region fallback parity",
                              oversizedSample.elevationDeltaMeters, directSample.elevationDeltaMeters, 1.0e-12, "m");

        crustalImpacts::RegionalImpactCraterSet fullBandRegion{};
        crustalImpacts::prepareRegionalImpactCraterSet(grid, catalog, spatialIndex, basinCenter, 200.0, corners, 0U,
                                                       fullBandRegion);
        const auto bandZeroViaRegional = crustalImpacts::evaluateRegionalImpactCraterSetAtDirection(
            grid, catalog, spatialIndex, fullBandRegion, basinCenter, 0U, nullptr, nullptr, 1U, false, false, false);
        const auto bandZeroDirect = crustalImpacts::evaluateImpactCraterBandsAtDirection(
            grid, catalog, spatialIndex, basinCenter, 0U, 1U, false, false, false);
        requireSimulationNear(failures, "Regional crater set endBandIndex < hoistedEndBandIndex fallback parity",
                              bandZeroViaRegional.elevationDeltaMeters, bandZeroDirect.elevationDeltaMeters, 1.0e-12,
                              "m");
    }

    // Case F (Codex P1 counterexample + T0a tectonic erasure): 8.5x stretched Band-4 crater is tectonically erased via
    // Cauchy-Green rigid coherence == 0.0 with exact direct==hoisted parity (unflooded & flooded), while a 1.18x mild
    // transitional stretch retains active topography inside the smooth [1.08, 1.40] material-chord envelope with
    // parity.
    {
        auto catalog = makeBaseCatalog();
        const std::uint32_t bandIndex = 4U;
        const std::uint32_t gridResolution =
            crustalImpacts::computeMesoscaleBandGridResolutions(planetRadiusMeters)[bandIndex];
        const auto metrics = crustalImpacts::computeMesoscaleBandTileMetrics(
            bandIndex, gridResolution, planetRadiusMeters, crustalImpacts::resolveMesoscaleChordPaddingFactor(true));
        const crustalImpacts::CubeSphereTileKey targetTile{0U, 4705U, 4752U};
        const std::uint64_t generationSeed = catalog.bombardmentSeed ^ (1ULL * 0xBF58476D1CE4E5B9ULL);
        const std::array<std::uint64_t, 1U> singleBin{0U};
        core::Vector3Double targetMaterialCenter{};
        double bestDiameterMeters = 0.0;
        const double stretchedBandFourFluence = 0.009 * metrics.saturationFluence;
        crustalImpacts::forEachActiveMesoscaleTileSlot(
            targetTile, generationSeed, bandIndex, std::span<const std::uint64_t>{singleBin}, metrics.saturationFluence,
            stretchedBandFourFluence,
            [&](std::uint64_t /*binIndex*/, double /*arrivalFluence*/, std::uint64_t hashFirst,
                std::uint64_t /*hashThird*/, double craterScaledU, double craterScaledV) {
                const double uniformDiameter =
                    std::clamp(crustalImpacts::hashToUnitOpenClosedDouble(hashFirst), 1.0e-12, 1.0 - 1.0e-12);
                const double inverseDiameterSquared =
                    metrics.inverseMinimumDiameterSquared + uniformDiameter * metrics.inverseDiameterSquaredSpan;
                const double diameterMeters = std::clamp(1.0 / std::sqrt(inverseDiameterSquared),
                                                         metrics.minimumDiameterMeters, metrics.maximumDiameterMeters);
                if (diameterMeters > bestDiameterMeters) {
                    bestDiameterMeters = diameterMeters;
                    const double centerU = -1.0 + 2.0 * craterScaledU * metrics.inverseResolution;
                    const double centerV = -1.0 + 2.0 * craterScaledV * metrics.inverseResolution;
                    targetMaterialCenter =
                        crustalImpacts::cubeSphereCoordinateToUnitDirection(targetTile.faceIndex, centerU, centerV);
                }
            });
        const bool foundTargetSlot = bestDiameterMeters > 40.0;
        requireSimulationCondition(failures, foundTargetSlot,
                                   "Found exact Band-4 ~43.1 m crater on tile (0, 4705, 4752) for stretch check");
        if (foundTargetSlot) {
            catalog.cellImpactFluencePerSquareKilometer.assign(grid.totalCellCount,
                                                               static_cast<float>(stretchedBandFourFluence));
            const auto& triangle = grid.triangles[0U];
            const std::uint32_t vertexZero = triangle.vertexIndices[0U];
            const std::uint32_t vertexOne = triangle.vertexIndices[1U];
            const std::uint32_t vertexTwo = triangle.vertexIndices[2U];
            const core::Vector3Double worldZero = grid.cellDirections[vertexZero];
            const core::Vector3Double worldOne = grid.cellDirections[vertexOne];
            const core::Vector3Double worldTwo = grid.cellDirections[vertexTwo];
            const core::Vector3Double worldCenter = core::normalizeVector(core::addVectors(
                core::scaleVector(worldZero, 0.50),
                core::addVectors(core::scaleVector(worldOne, 0.25), core::scaleVector(worldTwo, 0.25))));
            core::Vector3Double stretchEast{};
            core::Vector3Double stretchNorth{};
            core::computeLocalEastNorthTangents(worldCenter, stretchEast, stretchNorth);
            const auto buildStretchedCatalog = [&](double eastStretchFactor) {
                auto stretchedCatalog = catalog;
                const auto projectWorldToStretchedMaterial = [&](const core::Vector3Double& worldPoint) {
                    const double eastRadians = core::computeDotProduct(worldPoint, stretchEast);
                    const double northRadians = core::computeDotProduct(worldPoint, stretchNorth);
                    const core::Vector3Double localStretched = core::normalizeVector(core::addVectors(
                        worldCenter, core::addVectors(core::scaleVector(stretchEast, eastStretchFactor * eastRadians),
                                                      core::scaleVector(stretchNorth, northRadians))));
                    return crustalImpacts::rotateDirectionMinimal(worldCenter, targetMaterialCenter, localStretched);
                };
                for (std::uint32_t cellIndex = 0U; cellIndex < grid.totalCellCount; ++cellIndex) {
                    const core::Vector3Double originUnit =
                        projectWorldToStretchedMaterial(grid.cellDirections[cellIndex]);
                    stretchedCatalog.cellMaterialOriginX[cellIndex] = static_cast<float>(originUnit.coordinateX);
                    stretchedCatalog.cellMaterialOriginY[cellIndex] = static_cast<float>(originUnit.coordinateY);
                    stretchedCatalog.cellMaterialOriginZ[cellIndex] = static_cast<float>(originUnit.coordinateZ);
                }
                return stretchedCatalog;
            };

            const auto checkShearedRegime = [&](const char* regimeLabel, double eastStretchFactor, bool floodBasin,
                                                bool expectActiveTopography) {
                auto regimeCatalog = buildStretchedCatalog(eastStretchFactor);
                const core::Vector3Double exactCraterWorldCenter = crustalImpacts::mapMaterialDirectionToWorldDirection(
                    grid, regimeCatalog, targetMaterialCenter, 1U, vertexZero, true);
                if (floodBasin) {
                    for (std::uint32_t cellIndex = 0U; cellIndex < grid.totalCellCount; ++cellIndex) {
                        auto& track = regimeCatalog.cellImpactHistoryTracks[cellIndex];
                        crustalImpacts::appendCellImpactHistoryKnot(track, 0.0, 0.0, 0.0);
                        crustalImpacts::appendCellImpactHistoryKnot(track, 0.5 * stretchedBandFourFluence, 400.0, 0.10);
                        crustalImpacts::appendCellImpactHistoryKnot(track, stretchedBandFourFluence, 400.0, 0.15);
                        regimeCatalog.cellImpactBurialDepthMeters[cellIndex] = 400.0F;
                    }
                    const auto basinDimensions = crustalImpacts::computeVolumeConservingCraterDimensions(
                        30'000.0, gravityMetersPerSecondSquared);
                    static_cast<void>(regimeCatalog.macroCraters.append(crustalImpacts::ImpactCraterRecord{
                        .centerDirectionX = static_cast<float>(exactCraterWorldCenter.coordinateX),
                        .centerDirectionY = static_cast<float>(exactCraterWorldCenter.coordinateY),
                        .centerDirectionZ = static_cast<float>(exactCraterWorldCenter.coordinateZ),
                        .rimRadiusMeters = static_cast<float>(basinDimensions.rimRadiusMeters),
                        .excavationDepthMeters = static_cast<float>(basinDimensions.excavationDepthMeters),
                        .rimHeightMeters = static_cast<float>(basinDimensions.rimHeightMeters),
                        .centralUpliftHeightMeters = static_cast<float>(basinDimensions.centralUpliftHeightMeters),
                        .burialFillMeters = 400.0F,
                        .complexityBlend = static_cast<float>(basinDimensions.complexityBlend),
                        .impactAngleRadians = static_cast<float>(0.45 * std::numbers::pi),
                        .impactAzimuthRadians = 0.25F,
                        .hostCellIndex = vertexZero,
                    }));
                }
                const auto spatialIndex =
                    crustalImpacts::buildImpactCraterSpatialIndex(grid, planetRadiusMeters, regimeCatalog);
                verifyPatchParity(regimeLabel, regimeCatalog, spatialIndex, exactCraterWorldCenter, 32.0, true, true);

                std::array<core::Vector3Double, 4U> corners{};
                std::vector<core::Vector3Double> unusedGrid;
                makeLocalPatchDirections(exactCraterWorldCenter, 32.0, corners, unusedGrid);
                crustalImpacts::RegionalImpactCraterSet regionSet{};
                crustalImpacts::prepareRegionalImpactCraterSet(
                    grid, regimeCatalog, spatialIndex, exactCraterWorldCenter, std::sqrt(2.0) * 32.0 * 1.02, corners,
                    world::voronoiSphere::locateVoronoiCell(grid, exactCraterWorldCenter), regionSet);
                const core::Vector3Double twelveMeterStretchedProbe = core::normalizeVector(core::addVectors(
                    exactCraterWorldCenter, core::scaleVector(stretchEast, 12.0 / planetRadiusMeters)));
                const auto probeLocation =
                    world::voronoiSphere::locateDelaunayBarycentric(grid, twelveMeterStretchedProbe);
                const auto directAtTwelve = crustalImpacts::evaluateImpactCraterCatalogAtDirection(
                    grid, regimeCatalog, spatialIndex, twelveMeterStretchedProbe, probeLocation.nearestCellIndex, false,
                    false, &probeLocation.vertexCellIndices, &probeLocation.barycentricWeights);
                const auto hoistedAtTwelve = crustalImpacts::evaluateRegionalImpactCraterSetAtDirection(
                    grid, regimeCatalog, spatialIndex, regionSet, twelveMeterStretchedProbe,
                    probeLocation.nearestCellIndex, &probeLocation.vertexCellIndices, &probeLocation.barycentricWeights,
                    crustalImpacts::mesoscaleBandCount, true, false, false);
                requireSimulationNear(failures, regimeLabel, hoistedAtTwelve.elevationDeltaMeters,
                                      directAtTwelve.elevationDeltaMeters, 1.0e-12, "m");
                if (!floodBasin) {
                    const auto centerLocation =
                        world::voronoiSphere::locateDelaunayBarycentric(grid, exactCraterWorldCenter);
                    const auto centerSample = crustalImpacts::evaluateImpactCraterBandsAtDirection(
                        grid, regimeCatalog, spatialIndex, exactCraterWorldCenter, centerLocation.nearestCellIndex,
                        crustalImpacts::mesoscaleBandCount, false, false, false, &centerLocation.vertexCellIndices,
                        &centerLocation.barycentricWeights);
                    if (expectActiveTopography) {
                        requireSimulationCondition(failures, std::abs(centerSample.elevationDeltaMeters) > 0.1,
                                                   "1.16x mildly strained Band-4 crater preserves active topography");
                    } else {
                        requireSimulationNear(failures, "8.5x severely sheared Band-4 crater is tectonically erased",
                                              centerSample.elevationDeltaMeters, 0.0, 1.0e-12, "m");
                    }
                }
            };
            checkShearedRegime("8.5x sheared Band-4 tectonic erasure parity (unflooded)", 8.5, false, false);
            checkShearedRegime("8.5x sheared Band-4 tectonic erasure parity (flooded)", 8.5, true, false);
            checkShearedRegime("1.16x transitional Band-4 material-envelope parity (unflooded)", 1.16, false, true);
            checkShearedRegime("1.16x transitional Band-4 material-envelope parity (flooded)", 1.16, true, true);
        }
    }

    // Case G (Local P1-2): 2-hop remelt seam where centerCell (cellA) has all-Gen-1 1-ring while a patch corner crosses
    // into neighbor cellB whose 1-ring contains fresh Gen-2 cellC (2 hops from cellA).
    {
        auto catalog = makeBaseCatalog();
        const std::uint32_t cellA = 0U;
        const std::uint32_t cellB = grid.cellNeighborIndices[cellA][0U];
        std::uint32_t cellC = grid.totalCellCount;
        const std::uint8_t degreeA = std::min<std::uint8_t>(grid.cellPolygonVertexCounts[cellA], 6U);
        const std::uint8_t degreeB = std::min<std::uint8_t>(grid.cellPolygonVertexCounts[cellB], 6U);
        for (std::uint8_t slotB = 0U; slotB < degreeB; ++slotB) {
            const std::uint32_t candidate = grid.cellNeighborIndices[cellB][slotB];
            if (candidate == cellA || candidate >= grid.totalCellCount) {
                continue;
            }
            bool inOneRingA = false;
            for (std::uint8_t slotA = 0U; slotA < degreeA; ++slotA) {
                if (grid.cellNeighborIndices[cellA][slotA] == candidate) {
                    inOneRingA = true;
                    break;
                }
            }
            if (!inOneRingA) {
                cellC = candidate;
                break;
            }
        }
        requireSimulationCondition(failures, cellC < grid.totalCellCount, "Found 2-hop cellC for remelt seam check");
        if (cellC < grid.totalCellCount) {
            for (std::uint32_t cellIndex = 0U; cellIndex < grid.totalCellCount; ++cellIndex) {
                const core::Vector3Double drifted = crustalImpacts::rotateDirectionMinimal(
                    core::Vector3Double{0.0, 1.0, 0.0}, core::normalizeVector(core::Vector3Double{0.25, 0.96, 0.12}),
                    grid.cellDirections[cellIndex]);
                catalog.cellMaterialOriginX[cellIndex] = static_cast<float>(drifted.coordinateX);
                catalog.cellMaterialOriginY[cellIndex] = static_cast<float>(drifted.coordinateY);
                catalog.cellMaterialOriginZ[cellIndex] = static_cast<float>(drifted.coordinateZ);
            }
            catalog.cellSurfaceGenerationId[cellC] = 2U;
            catalog.cellImpactFluencePerSquareKilometer[cellC] = 0.008F;
            catalog.cellMaterialOriginX[cellC] = static_cast<float>(grid.cellDirections[cellC].coordinateX);
            catalog.cellMaterialOriginY[cellC] = static_cast<float>(grid.cellDirections[cellC].coordinateY);
            catalog.cellMaterialOriginZ[cellC] = static_cast<float>(grid.cellDirections[cellC].coordinateZ);

            // Center 10 m on the cellA side of the cellA|cellB Voronoi bisector with a 128 m half-width patch so
            // centerCell == cellA while corners fall cleanly inside cellB.
            const core::Vector3Double midpoint =
                core::normalizeVector(core::addVectors(grid.cellDirections[cellA], grid.cellDirections[cellB]));
            const core::Vector3Double towardA = core::normalizeVector(core::subtractVectors(
                grid.cellDirections[cellA],
                core::scaleVector(midpoint, core::computeDotProduct(grid.cellDirections[cellA], midpoint))));
            const core::Vector3Double biasedCenter = core::normalizeVector(
                core::addVectors(midpoint, core::scaleVector(towardA, 10.0 / planetRadiusMeters)));
            const auto spatialIndex = crustalImpacts::buildImpactCraterSpatialIndex(grid, planetRadiusMeters, catalog);
            verifyPatchParity("2-hop remelt seam exact parity across cellA|cellB boundary", catalog, spatialIndex,
                              biasedCenter, 128.0, true, false);
        }
    }

    // Case H (Local P1-3): 45-degree rotated quad straddling a Delaunay edge near a Band-3 tile midpoint (tx+0.499,
    // ty+0.499) so the multi-point 3x3 cross-face tile union captures diagonal neighbor (tx+1, ty+1).
    {
        auto catalog = makeBaseCatalog();
        const auto spatialIndex = crustalImpacts::buildImpactCraterSpatialIndex(grid, planetRadiusMeters, catalog);
        const std::uint32_t bandThreeResolution = spatialIndex.mesoscaleBandGridResolutions[3U];
        const auto& triangle = grid.triangles[0U];
        const core::Vector3Double edgeStart = grid.cellDirections[triangle.vertexIndices[0U]];
        const core::Vector3Double edgeEnd = grid.cellDirections[triangle.vertexIndices[1U]];
        const core::Vector3Double edgeMidpoint = core::normalizeVector(core::addVectors(edgeStart, edgeEnd));
        const auto midpointFaceCoordinate = crustalImpacts::projectUnitDirectionToCubeSphereFace(edgeMidpoint);
        const auto midpointTileCoordinate =
            crustalImpacts::quantizeCubeSphereFaceCoordinate(midpointFaceCoordinate, bandThreeResolution);
        const double targetScaledU = static_cast<double>(midpointTileCoordinate.tileX) + 0.499;
        const double targetScaledV = static_cast<double>(midpointTileCoordinate.tileY) + 0.499;
        const core::Vector3Double nearMidpointDirection = crustalImpacts::cubeSphereCoordinateToUnitDirection(
            midpointTileCoordinate.faceIndex, -1.0 + 2.0 * targetScaledU / static_cast<double>(bandThreeResolution),
            -1.0 + 2.0 * targetScaledV / static_cast<double>(bandThreeResolution));
        core::Vector3Double eastAxis{};
        core::Vector3Double northAxis{};
        core::computeLocalEastNorthTangents(nearMidpointDirection, eastAxis, northAxis);
        const double halfDiagonalMeters = 200.0;
        const double cosineFortyFiveDegrees = std::sqrt(0.5);
        const auto rotatedPoint = [&](double localX, double localY) noexcept {
            const double eastMeters = cosineFortyFiveDegrees * (localX - localY);
            const double northMeters = cosineFortyFiveDegrees * (localX + localY);
            return core::normalizeVector(
                core::addVectors(nearMidpointDirection,
                                 core::addVectors(core::scaleVector(eastAxis, eastMeters / planetRadiusMeters),
                                                  core::scaleVector(northAxis, northMeters / planetRadiusMeters))));
        };
        const std::array<core::Vector3Double, 4U> rotatedCorners{
            rotatedPoint(-halfDiagonalMeters, -halfDiagonalMeters),
            rotatedPoint(halfDiagonalMeters, -halfDiagonalMeters),
            rotatedPoint(-halfDiagonalMeters, halfDiagonalMeters),
            rotatedPoint(halfDiagonalMeters, halfDiagonalMeters),
        };
        crustalImpacts::RegionalImpactCraterSet rotatedRegion{};
        crustalImpacts::prepareRegionalImpactCraterSet(
            grid, catalog, spatialIndex, nearMidpointDirection, std::sqrt(2.0) * halfDiagonalMeters * 1.02,
            rotatedCorners, world::voronoiSphere::locateVoronoiCell(grid, nearMidpointDirection), rotatedRegion);
        requireSimulationCondition(failures, rotatedRegion.valid, "45-deg rotated tile-midpoint quad hoists validly");
        double maximumRotatedError = 0.0;
        for (int southIndex = -4; southIndex <= 4; ++southIndex) {
            for (int eastIndex = -4; eastIndex <= 4; ++eastIndex) {
                const core::Vector3Double probe =
                    rotatedPoint(0.25 * static_cast<double>(eastIndex) * halfDiagonalMeters,
                                 0.25 * static_cast<double>(southIndex) * halfDiagonalMeters);
                const auto location = world::voronoiSphere::locateDelaunayBarycentric(grid, probe);
                const auto direct = crustalImpacts::evaluateImpactCraterCatalogAtDirection(
                    grid, catalog, spatialIndex, probe, location.nearestCellIndex, false, false,
                    &location.vertexCellIndices, &location.barycentricWeights);
                const auto hoisted = crustalImpacts::evaluateRegionalImpactCraterSetAtDirection(
                    grid, catalog, spatialIndex, rotatedRegion, probe, location.nearestCellIndex,
                    &location.vertexCellIndices, &location.barycentricWeights, crustalImpacts::mesoscaleBandCount, true,
                    false, false);
                maximumRotatedError =
                    std::max(maximumRotatedError, std::abs(hoisted.elevationDeltaMeters - direct.elevationDeltaMeters));
            }
        }
        requireSimulationNear(failures, "45-deg rotated quad crossing (tx+0.499, ty+0.499) 3x3 union parity",
                              maximumRotatedError, 0.0, 1.0e-12, "m");
    }

    // Case I (Local P1-4B): Homogeneous single-cell 2-hop isolation AND adjacent-chunk shared-edge parity across a
    // heterogeneous Voronoi fluence/generation boundary.
    {
        auto catalog = makeBaseCatalog();
        const std::uint32_t cellA = 0U;
        const std::uint32_t cellB = grid.cellNeighborIndices[cellA][0U];
        std::uint32_t cellTwoHop = grid.totalCellCount;
        const std::uint8_t degreeA = std::min<std::uint8_t>(grid.cellPolygonVertexCounts[cellA], 6U);
        const std::uint8_t degreeB = std::min<std::uint8_t>(grid.cellPolygonVertexCounts[cellB], 6U);
        for (std::uint8_t slotB = 0U; slotB < degreeB; ++slotB) {
            const std::uint32_t candidate = grid.cellNeighborIndices[cellB][slotB];
            if (candidate == cellA || candidate >= grid.totalCellCount) {
                continue;
            }
            bool inOneRingA = false;
            for (std::uint8_t slotA = 0U; slotA < degreeA; ++slotA) {
                if (grid.cellNeighborIndices[cellA][slotA] == candidate) {
                    inOneRingA = true;
                    break;
                }
            }
            if (!inOneRingA) {
                cellTwoHop = candidate;
                break;
            }
        }
        if (cellTwoHop < grid.totalCellCount) {
            // Give 2-hop neighbor a 50x higher fluence and distinct generation: a chunk strictly inside cellA must
            // NEVER leak cellTwoHop's bins/generation through cellA's Delaunay triangle vertex cellB.
            catalog.cellImpactFluencePerSquareKilometer[cellTwoHop] = 0.40F;
            catalog.cellSurfaceGenerationId[cellTwoHop] = 3U;
            const auto spatialIndex = crustalImpacts::buildImpactCraterSpatialIndex(grid, planetRadiusMeters, catalog);
            const core::Vector3Double strictInteriorCenter =
                core::normalizeVector(core::addVectors(core::scaleVector(grid.cellDirections[cellA], 0.90),
                                                       core::scaleVector(grid.cellDirections[cellB], 0.10)));
            verifyPatchParity("Homogeneous single-cell chunk isolates 2-hop high-fluence/generation neighbor", catalog,
                              spatialIndex, strictInteriorCenter, 64.0, true, true);

            // Two adjacent chunks meeting right on the heterogeneous cellA|cellB Voronoi boundary must agree with each
            // other and with direct evaluation to <= 1e-12 m along their entire shared edge.
            const core::Vector3Double boundaryMidpoint =
                core::normalizeVector(core::addVectors(grid.cellDirections[cellA], grid.cellDirections[cellB]));
            const core::Vector3Double axisAcross = core::normalizeVector(core::subtractVectors(
                grid.cellDirections[cellB],
                core::scaleVector(boundaryMidpoint,
                                  core::computeDotProduct(grid.cellDirections[cellB], boundaryMidpoint))));
            const core::Vector3Double axisAlong =
                core::normalizeVector(core::computeCrossProduct(boundaryMidpoint, axisAcross));
            const auto buildChunkAtOffset = [&](double acrossCenterMeters) {
                const auto point = [&](double acrossMeters, double alongMeters) noexcept {
                    return core::normalizeVector(core::addVectors(
                        boundaryMidpoint,
                        core::addVectors(core::scaleVector(axisAcross, acrossMeters / planetRadiusMeters),
                                         core::scaleVector(axisAlong, alongMeters / planetRadiusMeters))));
                };
                const core::Vector3Double chunkCenter = point(acrossCenterMeters, 0.0);
                const std::array<core::Vector3Double, 4U> corners{
                    point(acrossCenterMeters - 64.0, -64.0),
                    point(acrossCenterMeters + 64.0, -64.0),
                    point(acrossCenterMeters - 64.0, 64.0),
                    point(acrossCenterMeters + 64.0, 64.0),
                };
                crustalImpacts::RegionalImpactCraterSet region{};
                crustalImpacts::prepareRegionalImpactCraterSet(
                    grid, catalog, spatialIndex, chunkCenter, std::sqrt(2.0) * 64.0 * 1.02, corners,
                    world::voronoiSphere::locateVoronoiCell(grid, chunkCenter), region);
                return region;
            };
            const auto leftChunkRegion = buildChunkAtOffset(-64.0);
            const auto rightChunkRegion = buildChunkAtOffset(64.0);
            double maximumSharedEdgeMismatch = 0.0;
            for (int stepIndex = -8; stepIndex <= 8; ++stepIndex) {
                const double alongMeters = 8.0 * static_cast<double>(stepIndex);
                const core::Vector3Double edgePoint = core::normalizeVector(
                    core::addVectors(boundaryMidpoint, core::scaleVector(axisAlong, alongMeters / planetRadiusMeters)));
                const auto location = world::voronoiSphere::locateDelaunayBarycentric(grid, edgePoint);
                const auto leftSample = crustalImpacts::evaluateRegionalImpactCraterSetAtDirection(
                    grid, catalog, spatialIndex, leftChunkRegion, edgePoint, location.nearestCellIndex,
                    &location.vertexCellIndices, &location.barycentricWeights);
                const auto rightSample = crustalImpacts::evaluateRegionalImpactCraterSetAtDirection(
                    grid, catalog, spatialIndex, rightChunkRegion, edgePoint, location.nearestCellIndex,
                    &location.vertexCellIndices, &location.barycentricWeights);
                const auto directSample = crustalImpacts::evaluateImpactCraterCatalogAtDirection(
                    grid, catalog, spatialIndex, edgePoint, location.nearestCellIndex, false, false,
                    &location.vertexCellIndices, &location.barycentricWeights);
                maximumSharedEdgeMismatch = std::max(
                    maximumSharedEdgeMismatch,
                    std::max({std::abs(leftSample.elevationDeltaMeters - rightSample.elevationDeltaMeters),
                              std::abs(leftSample.elevationDeltaMeters - directSample.elevationDeltaMeters),
                              std::abs(rightSample.elevationDeltaMeters - directSample.elevationDeltaMeters)}));
            }
            requireSimulationNear(failures, "Adjacent chunks across heterogeneous Voronoi boundary share exact edge",
                                  maximumSharedEdgeMismatch, 0.0, 1.0e-12, "m");
        }
    }

    // Case J (Codex R2 P1 #1 counterexample): Edge-discovery neighbor order on Cell 0 must never fabricate phantom
    // Delaunay triangle (0, 14, 22); standalone, prelocated direct, regional, and elevation-only paths must all match
    // and retain the active ~52.87 m Band-4 crater (~ -8.01 m).
    {
        constexpr double codexRadiusMeters = 6'371'000.0;
        const std::uint32_t bandFourResolution =
            crustalImpacts::computeMesoscaleBandGridResolutions(codexRadiusMeters)[4U];
        const float halfBandFourSaturationFluence = static_cast<float>(
            0.5 * crustalImpacts::computeMesoscaleBandTileMetrics(4U, bandFourResolution, codexRadiusMeters, 1.02)
                      .saturationFluence);
        auto catalog = makeBaseCatalog();
        catalog.bombardmentSeed = 0xbf58476d1ce4e5bbULL;
        catalog.referenceGravityMetersPerSecondSquared = 9.81;
        catalog.cellSurfaceGenerationId.assign(grid.totalCellCount, 0U);
        catalog.cellImpactFluencePerSquareKilometer.assign(grid.totalCellCount, halfBandFourSaturationFluence);
        const core::Vector3Double shiftedCellFourteenOrigin =
            core::normalizeVector(core::Vector3Double{-0.5889837145805359, -0.6794232130050659, -0.43758684396743774});
        catalog.cellMaterialOriginX[14U] = static_cast<float>(shiftedCellFourteenOrigin.coordinateX);
        catalog.cellMaterialOriginY[14U] = static_cast<float>(shiftedCellFourteenOrigin.coordinateY);
        catalog.cellMaterialOriginZ[14U] = static_cast<float>(shiftedCellFourteenOrigin.coordinateZ);

        const core::Vector3Double patchCenter =
            core::normalizeVector(core::Vector3Double{-0.64138871932506, -0.5654713250750607, -0.5185197115254294});
        const auto spatialIndex = crustalImpacts::buildImpactCraterSpatialIndex(grid, codexRadiusMeters, catalog);
        core::Vector3Double eastAxis{};
        core::Vector3Double northAxis{};
        core::computeLocalEastNorthTangents(patchCenter, eastAxis, northAxis);
        const auto pointAt = [&](double eastMeters, double northMeters) noexcept {
            return core::normalizeVector(core::addVectors(
                patchCenter, core::addVectors(core::scaleVector(eastAxis, eastMeters / codexRadiusMeters),
                                              core::scaleVector(northAxis, northMeters / codexRadiusMeters))));
        };
        const std::array<core::Vector3Double, 4U> corners{
            pointAt(-8.0, -8.0),
            pointAt(8.0, -8.0),
            pointAt(-8.0, 8.0),
            pointAt(8.0, 8.0),
        };
        crustalImpacts::RegionalImpactCraterSet regionSet{};
        crustalImpacts::prepareRegionalImpactCraterSet(
            grid, catalog, spatialIndex, patchCenter, std::sqrt(2.0) * 8.0 * 1.02, corners,
            world::voronoiSphere::locateVoronoiCell(grid, patchCenter), regionSet);
        requireSimulationCondition(
            failures, regionSet.valid && regionSet.hoistedEndBandIndex == crustalImpacts::mesoscaleBandCount,
            "Codex R2 P1 #1 hoists all mesoscale bands on authoritative Delaunay triangle");
        double maximumError = 0.0;
        for (int southIndex = -4; southIndex <= 4; ++southIndex) {
            for (int eastIndex = -4; eastIndex <= 4; ++eastIndex) {
                const core::Vector3Double probe =
                    pointAt(2.0 * static_cast<double>(eastIndex), 2.0 * static_cast<double>(southIndex));
                const auto location = world::voronoiSphere::locateDelaunayBarycentric(grid, probe);
                const auto direct = crustalImpacts::evaluateImpactCraterCatalogAtDirection(
                    grid, catalog, spatialIndex, probe, location.nearestCellIndex, false, false,
                    &location.vertexCellIndices, &location.barycentricWeights);
                const auto standalone = crustalImpacts::evaluateImpactCraterCatalogAtDirection(
                    grid, catalog, spatialIndex, probe, location.nearestCellIndex, false, false, nullptr, nullptr);
                const auto regional = crustalImpacts::evaluateRegionalImpactCraterSetAtDirection(
                    grid, catalog, spatialIndex, regionSet, probe, location.nearestCellIndex,
                    &location.vertexCellIndices, &location.barycentricWeights, crustalImpacts::mesoscaleBandCount, true,
                    false, false);
                const auto elevationOnly = crustalImpacts::evaluateRegionalImpactCraterSetAtDirection(
                    grid, catalog, spatialIndex, regionSet, probe, location.nearestCellIndex,
                    &location.vertexCellIndices, &location.barycentricWeights, crustalImpacts::mesoscaleBandCount, true,
                    false, true);
                maximumError =
                    std::max(maximumError,
                             std::max({std::abs(standalone.elevationDeltaMeters - direct.elevationDeltaMeters),
                                       std::abs(regional.elevationDeltaMeters - direct.elevationDeltaMeters),
                                       std::abs(elevationOnly.elevationDeltaMeters - direct.elevationDeltaMeters)}));
            }
        }
        requireSimulationNear(failures, "Codex R2 P1 #1 non-CCW neighbor order authoritative Delaunay parity",
                              maximumError, 0.0, 1.0e-12, "m");
        const auto centerLocation = world::voronoiSphere::locateDelaunayBarycentric(grid, patchCenter);
        const auto prelocatedDirect = crustalImpacts::evaluateImpactCraterCatalogAtDirection(
            grid, catalog, spatialIndex, patchCenter, centerLocation.nearestCellIndex, false, false,
            &centerLocation.vertexCellIndices, &centerLocation.barycentricWeights);
        requireSimulationCondition(failures, prelocatedDirect.elevationDeltaMeters < -5.0,
                                   "Codex R2 P1 #1 retains active Band-4 crater (~ -8.01 m) at patch center");
    }

    // Case K (Codex R2 P1 #2 counterexample): Disconnected same-generation cells (14 & 33 on gen 0 separated by gen-1
    // cell 0) across a Voronoi bisector must preserve exact inverse-map seed semantics between direct, regional, and
    // elevation-only evaluation and retain the active ~122.59 m Band-4 crater (~ -18.56 m).
    {
        constexpr double codexRadiusMeters = 6'371'000.0;
        const std::uint32_t bandFourResolution =
            crustalImpacts::computeMesoscaleBandGridResolutions(codexRadiusMeters)[4U];
        const float halfBandFourSaturationFluence = static_cast<float>(
            0.5 * crustalImpacts::computeMesoscaleBandTileMetrics(4U, bandFourResolution, codexRadiusMeters, 1.02)
                      .saturationFluence);
        auto catalog = makeBaseCatalog();
        catalog.bombardmentSeed = 0xbf58476d1ce4e6cdULL;
        catalog.referenceGravityMetersPerSecondSquared = 9.81;
        catalog.cellSurfaceGenerationId.assign(grid.totalCellCount, 1U);
        catalog.cellImpactFluencePerSquareKilometer.assign(grid.totalCellCount, 0.0F);
        catalog.cellSurfaceGenerationId[14U] = 0U;
        catalog.cellImpactFluencePerSquareKilometer[14U] = halfBandFourSaturationFluence;
        catalog.cellSurfaceGenerationId[33U] = 0U;
        catalog.cellImpactFluencePerSquareKilometer[33U] = halfBandFourSaturationFluence;
        const core::Vector3Double shiftedCellThirtyThreeOrigin =
            core::normalizeVector(core::Vector3Double{-0.7526981830596924, -0.4777087867259979, -0.4530339241027832});
        catalog.cellMaterialOriginX[33U] = static_cast<float>(shiftedCellThirtyThreeOrigin.coordinateX);
        catalog.cellMaterialOriginY[33U] = static_cast<float>(shiftedCellThirtyThreeOrigin.coordinateY);
        catalog.cellMaterialOriginZ[33U] = static_cast<float>(shiftedCellThirtyThreeOrigin.coordinateZ);

        const core::Vector3Double bisectorMidpoint =
            core::normalizeVector(core::addVectors(grid.cellDirections[0U], grid.cellDirections[14U]));
        const core::Vector3Double towardZero = core::normalizeVector(core::subtractVectors(
            grid.cellDirections[0U],
            core::scaleVector(bisectorMidpoint, core::computeDotProduct(grid.cellDirections[0U], bisectorMidpoint))));
        const core::Vector3Double patchCenter = core::normalizeVector(
            core::addVectors(bisectorMidpoint, core::scaleVector(towardZero, 8.0 / codexRadiusMeters)));
        const core::Vector3Double queryTowardFourteen = core::normalizeVector(
            core::addVectors(bisectorMidpoint, core::scaleVector(towardZero, -8.0 / codexRadiusMeters)));

        const auto spatialIndex = crustalImpacts::buildImpactCraterSpatialIndex(grid, codexRadiusMeters, catalog);
        core::Vector3Double eastAxis{};
        core::Vector3Double northAxis{};
        core::computeLocalEastNorthTangents(patchCenter, eastAxis, northAxis);
        const auto pointAt = [&](double eastMeters, double northMeters) noexcept {
            return core::normalizeVector(core::addVectors(
                patchCenter, core::addVectors(core::scaleVector(eastAxis, eastMeters / codexRadiusMeters),
                                              core::scaleVector(northAxis, northMeters / codexRadiusMeters))));
        };
        const std::array<core::Vector3Double, 4U> corners{
            pointAt(-32.0, -32.0),
            pointAt(32.0, -32.0),
            pointAt(-32.0, 32.0),
            pointAt(32.0, 32.0),
        };
        crustalImpacts::RegionalImpactCraterSet regionSet{};
        crustalImpacts::prepareRegionalImpactCraterSet(
            grid, catalog, spatialIndex, patchCenter, std::sqrt(2.0) * 32.0 * 1.02, corners,
            world::voronoiSphere::locateVoronoiCell(grid, patchCenter), regionSet);
        const auto queryLocation = world::voronoiSphere::locateDelaunayBarycentric(grid, queryTowardFourteen);
        const auto prelocatedDirect = crustalImpacts::evaluateImpactCraterCatalogAtDirection(
            grid, catalog, spatialIndex, queryTowardFourteen, queryLocation.nearestCellIndex, false, false,
            &queryLocation.vertexCellIndices, &queryLocation.barycentricWeights);
        const auto standaloneDirect = crustalImpacts::evaluateImpactCraterCatalogAtDirection(
            grid, catalog, spatialIndex, queryTowardFourteen, queryLocation.nearestCellIndex, false, false, nullptr,
            nullptr);
        const auto regionalSample = crustalImpacts::evaluateRegionalImpactCraterSetAtDirection(
            grid, catalog, spatialIndex, regionSet, queryTowardFourteen, queryLocation.nearestCellIndex,
            &queryLocation.vertexCellIndices, &queryLocation.barycentricWeights, crustalImpacts::mesoscaleBandCount,
            true, false, false);
        const auto regionalElevationOnly = crustalImpacts::evaluateRegionalImpactCraterSetAtDirection(
            grid, catalog, spatialIndex, regionSet, queryTowardFourteen, queryLocation.nearestCellIndex,
            &queryLocation.vertexCellIndices, &queryLocation.barycentricWeights, crustalImpacts::mesoscaleBandCount,
            true, false, true);
        requireSimulationCondition(failures, prelocatedDirect.elevationDeltaMeters < -10.0,
                                   "Codex R2 P1 #2 retains active Band-4 crater (~ -18.56 m) at cell-14 query");
        requireSimulationNear(failures, "Codex R2 P1 #2 standalone vs prelocated direct parity",
                              standaloneDirect.elevationDeltaMeters, prelocatedDirect.elevationDeltaMeters, 1.0e-12,
                              "m");
        requireSimulationNear(failures, "Codex R2 P1 #2 regional vs direct parity", regionalSample.elevationDeltaMeters,
                              prelocatedDirect.elevationDeltaMeters, 1.0e-12, "m");
        requireSimulationNear(failures, "Codex R2 P1 #2 elevation-only regional vs direct parity",
                              regionalElevationOnly.elevationDeltaMeters, prelocatedDirect.elevationDeltaMeters,
                              1.0e-12, "m");
    }

    // Case L (Codex R3 P1 counterexample): Shared Delaunay edge (0, 41) bounded by homogeneous gen-0 triangle and
    // mixed-generation triangle (0, 41, 43) must be strictly invariant to incoming Delaunay hint, opposite-side
    // approaches, and unhinted lookup across direct, regional, and elevation-only sampling.
    {
        constexpr double codexRadiusMeters = 6'371'000.0;
        const std::uint32_t bandFourResolution =
            crustalImpacts::computeMesoscaleBandGridResolutions(codexRadiusMeters)[4U];
        const float halfBandFourSaturationFluence = static_cast<float>(
            0.5 * crustalImpacts::computeMesoscaleBandTileMetrics(4U, bandFourResolution, codexRadiusMeters, 1.02)
                      .saturationFluence);
        const auto l4Grid =
            world::voronoiSphere::acquireSharedVoronoiSphereGridForSubdivisionLevel(4U, codexRadiusMeters, 16U);
        const auto& gridL4 = *l4Grid;
        crustalImpacts::ImpactCraterCatalog catalog{};
        catalog.bombardmentSeed = 0x88ULL;
        catalog.referenceGravityMetersPerSecondSquared = 9.81;
        catalog.cellSurfaceGenerationId.assign(gridL4.totalCellCount, 0U);
        catalog.cellSurfaceGenerationId[43U] = 1U;
        catalog.cellImpactFluencePerSquareKilometer.assign(gridL4.totalCellCount, halfBandFourSaturationFluence);
        catalog.cellImpactBurialDepthMeters.assign(gridL4.totalCellCount, 0.0F);
        catalog.cellImpactDegradation.assign(gridL4.totalCellCount, 0.0F);
        catalog.cellImpactHistoryTracks.assign(gridL4.totalCellCount, {});
        catalog.cellMaterialOriginX.resize(gridL4.totalCellCount);
        catalog.cellMaterialOriginY.resize(gridL4.totalCellCount);
        catalog.cellMaterialOriginZ.resize(gridL4.totalCellCount);
        for (std::uint32_t cellIndex = 0U; cellIndex < gridL4.totalCellCount; ++cellIndex) {
            catalog.cellMaterialOriginX[cellIndex] = static_cast<float>(gridL4.cellDirections[cellIndex].coordinateX);
            catalog.cellMaterialOriginY[cellIndex] = static_cast<float>(gridL4.cellDirections[cellIndex].coordinateY);
            catalog.cellMaterialOriginZ[cellIndex] = static_cast<float>(gridL4.cellDirections[cellIndex].coordinateZ);
        }
        const core::Vector3Double directionA = gridL4.cellDirections[0U];
        const core::Vector3Double directionB = gridL4.cellDirections[41U];
        const core::Vector3Double shiftAxis = core::normalizeVector(core::subtractVectors(directionB, directionA));
        const core::Vector3Double shiftedOriginFortyOne = core::normalizeVector(
            core::addVectors(directionB, core::scaleVector(shiftAxis, 2'000.0 / codexRadiusMeters)));
        catalog.cellMaterialOriginX[41U] = static_cast<float>(shiftedOriginFortyOne.coordinateX);
        catalog.cellMaterialOriginY[41U] = static_cast<float>(shiftedOriginFortyOne.coordinateY);
        catalog.cellMaterialOriginZ[41U] = static_cast<float>(shiftedOriginFortyOne.coordinateZ);

        const core::Vector3Double edgeQuery = core::normalizeVector(
            core::addVectors(core::scaleVector(directionA, 0.7), core::scaleVector(directionB, 0.3)));
        const core::Vector3Double edgeNormal = core::normalizeVector(core::computeCrossProduct(directionA, directionB));
        const core::Vector3Double sidePositive = core::normalizeVector(
            core::addVectors(edgeQuery, core::scaleVector(edgeNormal, 0.125 / codexRadiusMeters)));
        const core::Vector3Double sideNegative = core::normalizeVector(
            core::addVectors(edgeQuery, core::scaleVector(edgeNormal, -0.125 / codexRadiusMeters)));

        std::uint32_t hintPositive =
            world::voronoiSphere::locateDelaunayBarycentric(gridL4, sidePositive).triangleIndex;
        std::uint32_t hintNegative =
            world::voronoiSphere::locateDelaunayBarycentric(gridL4, sideNegative).triangleIndex;
        const auto locationPositive =
            world::voronoiSphere::locateDelaunayBarycentricWithHint(gridL4, edgeQuery, hintPositive);
        const auto locationNegative =
            world::voronoiSphere::locateDelaunayBarycentricWithHint(gridL4, edgeQuery, hintNegative);
        const auto locationUnhinted = world::voronoiSphere::locateDelaunayBarycentric(gridL4, edgeQuery);
        requireSimulationCondition(failures, locationPositive.triangleIndex != locationNegative.triangleIndex,
                                   "Codex R3 P1 opposite-side hints land on distinct triangles sharing edge (0, 41)");

        const auto spatialIndex = crustalImpacts::buildImpactCraterSpatialIndex(gridL4, codexRadiusMeters, catalog);
        core::Vector3Double eastAxis{};
        core::Vector3Double northAxis{};
        core::computeLocalEastNorthTangents(edgeQuery, eastAxis, northAxis);
        const auto patchCorner = [&](double eastMeters, double northMeters) noexcept {
            return core::normalizeVector(core::addVectors(
                edgeQuery, core::addVectors(core::scaleVector(eastAxis, eastMeters / codexRadiusMeters),
                                            core::scaleVector(northAxis, northMeters / codexRadiusMeters))));
        };
        const std::array<core::Vector3Double, 4U> corners{
            patchCorner(-32.0, -32.0),
            patchCorner(32.0, -32.0),
            patchCorner(-32.0, 32.0),
            patchCorner(32.0, 32.0),
        };
        crustalImpacts::RegionalImpactCraterSet regionSet{};
        crustalImpacts::prepareRegionalImpactCraterSet(gridL4, catalog, spatialIndex, edgeQuery,
                                                       std::sqrt(2.0) * 32.0 * 1.02, corners,
                                                       locationUnhinted.nearestCellIndex, regionSet);

        const auto directPositive = crustalImpacts::evaluateImpactCraterCatalogAtDirection(
            gridL4, catalog, spatialIndex, edgeQuery, locationPositive.nearestCellIndex, false, false,
            &locationPositive.vertexCellIndices, &locationPositive.barycentricWeights);
        const auto directNegative = crustalImpacts::evaluateImpactCraterCatalogAtDirection(
            gridL4, catalog, spatialIndex, edgeQuery, locationNegative.nearestCellIndex, false, false,
            &locationNegative.vertexCellIndices, &locationNegative.barycentricWeights);
        const auto directUnhinted = crustalImpacts::evaluateImpactCraterCatalogAtDirection(
            gridL4, catalog, spatialIndex, edgeQuery, locationUnhinted.nearestCellIndex, false, false, nullptr,
            nullptr);
        const auto regionalPositive = crustalImpacts::evaluateRegionalImpactCraterSetAtDirection(
            gridL4, catalog, spatialIndex, regionSet, edgeQuery, locationPositive.nearestCellIndex,
            &locationPositive.vertexCellIndices, &locationPositive.barycentricWeights,
            crustalImpacts::mesoscaleBandCount, true, false, false);
        const auto regionalNegative = crustalImpacts::evaluateRegionalImpactCraterSetAtDirection(
            gridL4, catalog, spatialIndex, regionSet, edgeQuery, locationNegative.nearestCellIndex,
            &locationNegative.vertexCellIndices, &locationNegative.barycentricWeights,
            crustalImpacts::mesoscaleBandCount, true, false, false);
        const auto elevationOnlyPositive = crustalImpacts::evaluateRegionalImpactCraterSetAtDirection(
            gridL4, catalog, spatialIndex, regionSet, edgeQuery, locationPositive.nearestCellIndex,
            &locationPositive.vertexCellIndices, &locationPositive.barycentricWeights,
            crustalImpacts::mesoscaleBandCount, true, false, true);
        const auto elevationOnlyNegative = crustalImpacts::evaluateRegionalImpactCraterSetAtDirection(
            gridL4, catalog, spatialIndex, regionSet, edgeQuery, locationNegative.nearestCellIndex,
            &locationNegative.vertexCellIndices, &locationNegative.barycentricWeights,
            crustalImpacts::mesoscaleBandCount, true, false, true);

        const double maximumHintElevationDrift = std::max({
            std::abs(directPositive.elevationDeltaMeters - directNegative.elevationDeltaMeters),
            std::abs(directPositive.elevationDeltaMeters - directUnhinted.elevationDeltaMeters),
            std::abs(regionalPositive.elevationDeltaMeters - directPositive.elevationDeltaMeters),
            std::abs(regionalNegative.elevationDeltaMeters - directPositive.elevationDeltaMeters),
            std::abs(elevationOnlyPositive.elevationDeltaMeters - directPositive.elevationDeltaMeters),
            std::abs(elevationOnlyNegative.elevationDeltaMeters - directPositive.elevationDeltaMeters),
        });
        const double maximumHintOpticalDrift = std::max({
            std::abs(directPositive.ejectaThicknessMeters - directNegative.ejectaThicknessMeters),
            std::abs(directPositive.excavationDepthMeters - directNegative.excavationDepthMeters),
            std::abs(directPositive.boulderCoverage - directNegative.boulderCoverage),
            std::abs(directPositive.brecciaDamageBoost - directNegative.brecciaDamageBoost),
            std::abs(regionalPositive.ejectaThicknessMeters - regionalNegative.ejectaThicknessMeters),
            std::abs(regionalPositive.boulderCoverage - regionalNegative.boulderCoverage),
        });
        requireSimulationNear(failures, "Codex R3 P1 shared Delaunay edge hint-invariance elevation parity",
                              maximumHintElevationDrift, 0.0, 1.0e-12, "m");
        requireSimulationNear(failures, "Codex R3 P1 shared Delaunay edge hint-invariance optical parity",
                              maximumHintOpticalDrift, 0.0, 1.0e-12, "optical");
    }
}

void checkGardenedRegolithThreadLocalRadiusShiftParity(int& failures) {
    // Codex P2 / Local P1-1 regression: two planets with R_A = 6,371,000 m and R_B = 6,371,001 m quantize to the
    // exact same regolith gridResolution (149366), so thread-local feature caches must key on actualCellWidthMeters
    // and layer parameters rather than serving stale micro-crater depths across radius changes.
    planetColumns::PlanetParameters parametersA{};
    parametersA.seed = 42U;
    parametersA.subdivisionLevel = 3U;
    parametersA.mixingAmplitude = 0.0;
    parametersA.referenceRadiusMeters = 6'371'000.0;
    auto stateA = planetEvolution::initializePlanetColumns(parametersA);
    requireSimulationCondition(failures, stateA.has_value(), "State A initializes for regolith radius-shift parity");
    if (!stateA) {
        return;
    }

    const auto& grid = *stateA->grid;
    crustalImpacts::ImpactCraterCatalog catalog = stateA->impactCraters;
    catalog.bombardmentSeed = 42U;
    catalog.cellImpactFluencePerSquareKilometer.assign(grid.totalCellCount, 12.0F);
    catalog.cellSurfaceGenerationId.assign(grid.totalCellCount, 0U);
    catalog.cellImpactBurialDepthMeters.assign(grid.totalCellCount, 0.0F);
    catalog.cellImpactDegradation.assign(grid.totalCellCount, 0.0F);
    catalog.cellImpactHistoryTracks.assign(grid.totalCellCount, {});
    const auto indexA = crustalImpacts::buildImpactCraterSpatialIndex(grid, 6'371'000.0, catalog);
    const auto indexB = crustalImpacts::buildImpactCraterSpatialIndex(grid, 6'371'001.0, catalog);
    requireSimulationCondition(failures,
                               indexA.broadRegolithGridResolution == indexB.broadRegolithGridResolution &&
                                   indexA.broadRegolithCellWidthMeters != indexB.broadRegolithCellWidthMeters,
                               "6,371,000 m and 6,371,001 m share identical quantized broad regolith gridResolution");

    // Locate a probe direction inside an occupied regolith micro-crater cell where R_A and R_B genuinely differ.
    core::Vector3Double activeProbeDirection{};
    std::uint32_t activeProbeCell = 0U;
    bool foundDifferingProbe = false;
    const core::Vector3Double baseAxis = grid.cellDirections[0U];
    core::Vector3Double eastAxis{};
    core::Vector3Double northAxis{};
    core::computeLocalEastNorthTangents(baseAxis, eastAxis, northAxis);
    for (int sampleIndex = 0; sampleIndex < 256 && !foundDifferingProbe; ++sampleIndex) {
        const double eastMeters = 3.7 * static_cast<double>(sampleIndex % 16);
        const double northMeters = 3.7 * static_cast<double>(sampleIndex / 16);
        const core::Vector3Double candidate = core::normalizeVector(
            core::addVectors(baseAxis, core::addVectors(core::scaleVector(eastAxis, eastMeters / 6'371'000.0),
                                                        core::scaleVector(northAxis, northMeters / 6'371'000.0))));
        const std::uint32_t cell = world::voronoiSphere::locateVoronoiCell(grid, candidate);
        const auto sampleA =
            crustalImpacts::evaluateImpactGardenedRegolithAtDirection(grid, catalog, indexA, candidate, cell);
        const auto sampleB =
            crustalImpacts::evaluateImpactGardenedRegolithAtDirection(grid, catalog, indexB, candidate, cell);
        if (std::abs(sampleA.elevationDeltaMeters - sampleB.elevationDeltaMeters) > 1.0e-9) {
            activeProbeDirection = candidate;
            activeProbeCell = cell;
            foundDifferingProbe = true;
        }
    }
    requireSimulationCondition(failures, foundDifferingProbe,
                               "Located active regolith cell whose depth shifts across 6,371,000 m -> 6,371,001 m");
    if (!foundDifferingProbe) {
        return;
    }

    // Warm thread_local cache on indexA, then immediately evaluate indexB on the SAME thread, and compare bit-for-bit
    // against a cold evaluation of indexB on a fresh thread.
    static_cast<void>(crustalImpacts::evaluateImpactGardenedRegolithAtDirection(grid, catalog, indexA,
                                                                                activeProbeDirection, activeProbeCell));
    const auto warmResultB = crustalImpacts::evaluateImpactGardenedRegolithAtDirection(
        grid, catalog, indexB, activeProbeDirection, activeProbeCell);
    crustalImpacts::GardenedRegolithEvaluation coldResultB{};
    std::thread coldThread([&]() {
        coldResultB = crustalImpacts::evaluateImpactGardenedRegolithAtDirection(grid, catalog, indexB,
                                                                                activeProbeDirection, activeProbeCell);
    });
    coldThread.join();

    requireSimulationCondition(failures,
                               warmResultB.elevationDeltaMeters == coldResultB.elevationDeltaMeters &&
                                   warmResultB.boulderCoverage == coldResultB.boulderCoverage &&
                                   warmResultB.ejectaRayIntensity == coldResultB.ejectaRayIntensity &&
                                   warmResultB.brecciaDamageBoost == coldResultB.brecciaDamageBoost &&
                                   warmResultB.roughnessVariation == coldResultB.roughnessVariation,
                               "Gardened regolith thread_local cache produces bit-exact output across radius shift");
}

void checkBatchCImpactsEnergyVolatileBasinsPerBandAdvectionAndRheology(int& failures) {
    const auto speciesCatalog = crustalImpacts::resolveBolideSpeciesCatalog(thermodynamics::defaultComponentLaws());

    // 1. P1-I1 & P1-T5: 100% non-escaping KE thermalization (ground impact heats >= airburst minus escaped KE) and
    //    enthalpy-datum-consistent volatile H2O accretion without artificial refrigeration.
    {
        planetColumns::PlanetParameters parameters{};
        parameters.seed = 42U;
        parameters.subdivisionLevel = 2U;
        parameters.mixingAmplitude = 0.0;
        parameters.uniformInsolationControl = true;
        parameters.enableAtmosphere = true;
        parameters.enableBolideBombardment = false;
        auto basePlanet = planetEvolution::initializePlanetColumns(parameters);
        requireSimulationCondition(failures, basePlanet.has_value(), "L2 atmospheric planet initializes for Batch C");
        if (basePlanet) {
            configureColdSolidPlanetColumns(*basePlanet, 20'000.0, 7'000.0, 288.0, 80'000.0);
            const double radiusMeters = basePlanet->parameters.referenceRadiusMeters;
            const double gravity = basePlanet->parameters.surfaceGravityMetersPerSecondSquared;
            const double escapeVelocity = std::sqrt(2.0 * gravity * radiusMeters);
            const double surfaceArea = 4.0 * std::numbers::pi * radiusMeters * radiusMeters;
            const double cellSpacing =
                radiusMeters * std::sqrt((4.0 * std::numbers::pi) / static_cast<double>(basePlanet->columnCount()));
            const double oneBarNitrogenMass = (101'325.0 * surfaceArea) / gravity;
            basePlanet->atmosphere.atmosphericWaterVaporMassKilograms = 0.0;
            basePlanet->atmosphere.atmosphericCarbonDioxideMassKilograms = 0.0;
            basePlanet->atmosphere.atmosphericNitrogenMassKilograms = oneBarNitrogenMass;
            basePlanet->atmosphere.atmosphericSilicateVaporMassKilograms = 0.0;
            basePlanet->atmosphere.condensedSurfaceWaterMassKilograms = 0.0;
            basePlanet->atmosphere.crustCarbonateCarbonDioxideMassKilograms = 0.0;
            basePlanet->atmosphere.mantleWaterMassKilograms = 0.0;
            basePlanet->atmosphere.mantleCarbonDioxideMassKilograms = 0.0;
            basePlanet->atmosphere.mantleNitrogenMassKilograms = 0.0;
            basePlanet->atmosphere.volatileAndAtmosphereInternalEnergyJoules =
                oneBarNitrogenMass * columnAtmosphere::nitrogenGasSpecificHeatJoulesPerKilogramKelvin * 288.0;
            columnAtmosphere::refreshDerivedAtmosphereState(basePlanet->atmosphere, gravity, surfaceArea, 288.0);

            // Equal-KE 50 m stony airburst vs 50 m iron ground impact on 1-bar Earth (both ~15 km/s, 45 deg,
            // v < 1.4*v_esc so escaped rock KE is negligible, proving ground impact thermalizes 100% of retained KE).
            const double stonyVolume = (std::numbers::pi / 6.0) * 50.0 * 50.0 * 50.0;
            const double stonyMass = speciesCatalog.silicateChondriticDensityKilogramsPerCubicMeter * stonyVolume;
            const double sharedKineticEnergyJoules = 0.5 * stonyMass * 15'000.0 * 15'000.0;
            const double ironVolume = (std::numbers::pi / 6.0) * 50.0 * 50.0 * 50.0;
            const double ironMass = speciesCatalog.metallicIronDensityKilogramsPerCubicMeter * ironVolume;
            const double equalEnergyIronSpeed = std::sqrt((2.0 * sharedKineticEnergyJoules) / ironMass);

            crustalImpacts::PhysicalBolideImpactEvent airburstBolide{
                .impactTimeSeconds = 100.0,
                .impactDirectionUnit = basePlanet->grid->cellDirections[0U],
                .projectileMassKilograms = stonyMass,
                .projectileDensityKilogramsPerCubicMeter =
                    speciesCatalog.silicateChondriticDensityKilogramsPerCubicMeter,
                .projectileSpeciesKey = speciesCatalog.silicateChondriticSpeciesKey,
                .impactSpeedMetersPerSecond = 15'000.0,
                .impactAngleRadians = 0.25 * std::numbers::pi,
                .impactAzimuthRadians = 0.0,
                .kineticEnergyJoules = sharedKineticEnergyJoules,
            };
            crustalImpacts::PhysicalBolideImpactEvent groundBolide{
                .impactTimeSeconds = 100.0,
                .impactDirectionUnit = basePlanet->grid->cellDirections[0U],
                .projectileMassKilograms = ironMass,
                .projectileDensityKilogramsPerCubicMeter = speciesCatalog.metallicIronDensityKilogramsPerCubicMeter,
                .projectileSpeciesKey = speciesCatalog.metallicIronSpeciesKey,
                .impactSpeedMetersPerSecond = equalEnergyIronSpeed,
                .impactAngleRadians = 0.25 * std::numbers::pi,
                .impactAzimuthRadians = 0.0,
                .kineticEnergyJoules = sharedKineticEnergyJoules,
            };

            auto airburstState = *basePlanet;
            auto groundState = *basePlanet;
            columnImpacts::ColumnImpactApplicationWorkspace workspace{};
            columnImpacts::ColumnImpactStepSummary airburstSummary{};
            columnImpacts::ColumnImpactStepSummary groundSummary{};
            const auto airburstApplied = columnImpacts::applyBolideImpactToColumns(
                airburstState, airburstBolide, speciesCatalog, escapeVelocity, cellSpacing, workspace, airburstSummary);
            const auto groundApplied = columnImpacts::applyBolideImpactToColumns(
                groundState, groundBolide, speciesCatalog, escapeVelocity, cellSpacing, workspace, groundSummary);
            if (airburstApplied) {
                commitSummaryLedgers(airburstState, airburstSummary);
            }
            if (groundApplied) {
                commitSummaryLedgers(groundState, groundSummary);
            }
            const auto airburstVerified = planetColumns::verifyPlanetColumnStep(*basePlanet, airburstState);
            const auto groundVerified = planetColumns::verifyPlanetColumnStep(*basePlanet, groundState);
            // Measure kinetic heating directly from crust + mantle + core + atmosphere + mechanical energy deltas
            // rather than subtracting ~1.6e31 J total planet energy (whose IEEE-754 double ULP is 2.25e15 J).
            const auto baseBalance = planetColumns::computePlanetColumnBalance(*basePlanet);
            const auto computeLocalTotalEnergyDelta = [&](const planetColumns::PlanetColumns& afterState) noexcept {
                const auto afterBalance = planetColumns::computePlanetColumnBalance(afterState);
                const double mechanicalDelta =
                    planetColumns::computeCompensatedScalarDelta(
                        baseBalance.lithosphericGravitationalPotentialEnergyJoules,
                        baseBalance.lithosphericGravitationalPotentialEnergyCompensationJoules,
                        afterBalance.lithosphericGravitationalPotentialEnergyJoules,
                        afterBalance.lithosphericGravitationalPotentialEnergyCompensationJoules) +
                    (afterBalance.lithosphericKineticEnergyJoules - baseBalance.lithosphericKineticEnergyJoules) +
                    (afterBalance.mantleKineticEnergyJoules - baseBalance.mantleKineticEnergyJoules);
                double crustDelta = 0.0;
                double mantleDelta = 0.0;
                for (std::uint32_t cell = 0U; cell < afterState.columnCount(); ++cell) {
                    crustDelta +=
                        afterState.crustInternalEnergyJoules[cell] - basePlanet->crustInternalEnergyJoules[cell];
                    mantleDelta +=
                        afterState.mantleInternalEnergyJoules[cell] - basePlanet->mantleInternalEnergyJoules[cell];
                }
                const double coreDelta = afterState.core.internalEnergyJoules - basePlanet->core.internalEnergyJoules;
                const double atmosphereDelta = afterState.atmosphere.volatileAndAtmosphereInternalEnergyJoules -
                                               basePlanet->atmosphere.volatileAndAtmosphereInternalEnergyJoules;
                const double remainderDelta = afterState.mantleMechanicalDissipationRemainderJoules -
                                              basePlanet->mantleMechanicalDissipationRemainderJoules;
                return crustDelta + mantleDelta + remainderDelta + coreDelta + atmosphereDelta + mechanicalDelta;
            };
            const double airburstKineticHeating =
                computeLocalTotalEnergyDelta(airburstState) - airburstSummary.incomingEnthalpyJoules;
            const double groundKineticHeating = computeLocalTotalEnergyDelta(groundState) -
                                                groundSummary.incomingEnthalpyJoules +
                                                (groundState.atmosphere.cumulativeEscapedAtmosphericEnergyJoules -
                                                 basePlanet->atmosphere.cumulativeEscapedAtmosphericEnergyJoules);
            const double expectedGroundKineticHeating = sharedKineticEnergyJoules -
                                                        groundSummary.escapedEjectaKineticEnergyJoules -
                                                        groundSummary.atmosphericEscapeKineticEnergyJoules;
            requireSimulationCondition(
                failures,
                airburstApplied.has_value() && groundApplied.has_value() && airburstVerified.has_value() &&
                    groundVerified.has_value() && airburstSummary.airburstBolideCount == 1U &&
                    groundSummary.solidCrustImpactCount == 1U &&
                    groundSummary.shockThermalEnergyJoules + groundSummary.seismicRadiatedEnergyJoules +
                            groundSummary.ejectaAndExcavationEnergyJoules >
                        0.0 &&
                    groundKineticHeating >= 0.99 * expectedGroundKineticHeating &&
                    groundKineticHeating >= 0.95 * airburstKineticHeating,
                "Ground impact thermalizes 100% of non-escaping KE (matches equal-KE airburst minus escaped KE)");
            // Exact within single-cell crustInternalEnergyJoules IEEE-754 double ULP (~1.7e10 J at ~5e25 J).
            requireSimulationNear(failures, "Ground impact kinetic heating matches exact non-escaping KE",
                                  groundKineticHeating, expectedGroundKineticHeating,
                                  1.0e-6 * std::max(sharedKineticEnergyJoules, 1.0), "J");

            // Verify P1-T5 volatile H2O incoming enthalpy uses PlanetAtmosphereState's exact condensed water datum
            // (eliminating the -1.0..-6.1 MJ/kg artificial refrigeration from bare rocky c_p * 255 K).
            const double expectedSolidEnthalpy =
                (airburstSummary.accretedIronMassKilograms + airburstSummary.accretedSilicateMassKilograms) *
                speciesCatalog.silicateChondriticSpecificHeatJoulesPerKilogramKelvin *
                columnImpacts::incomingBolideEquilibriumTemperatureKelvin;
            const double expectedVolatileEnthalpy =
                airburstState.atmosphere.cumulativeBolideDeliveredWaterMassKilograms *
                    columnAtmosphere::computeCondensedWaterSpecificEnthalpyJoulesPerKilogram(
                        columnImpacts::incomingBolideEquilibriumTemperatureKelvin) +
                airburstState.atmosphere.cumulativeBolideDeliveredCarbonDioxideMassKilograms *
                    columnAtmosphere::carbonDioxideGasSpecificHeatJoulesPerKilogramKelvin *
                    columnImpacts::incomingBolideEquilibriumTemperatureKelvin +
                airburstState.atmosphere.cumulativeBolideDeliveredNitrogenMassKilograms *
                    columnAtmosphere::nitrogenGasSpecificHeatJoulesPerKilogramKelvin *
                    columnImpacts::incomingBolideEquilibriumTemperatureKelvin;
            requireSimulationCondition(
                failures,
                airburstSummary.accretedVolatileMassKilograms > 0.0 &&
                    expectedVolatileEnthalpy >
                        3.0 * airburstSummary.accretedVolatileMassKilograms *
                            speciesCatalog.silicateChondriticSpecificHeatJoulesPerKilogramKelvin *
                            columnImpacts::incomingBolideEquilibriumTemperatureKelvin,
                "Chondritic bolide H2O accretion uses condensed water enthalpy datum (~1.35 MJ/kg, no refrigeration)");
            requireSimulationNear(
                failures, "Bolide incoming enthalpy equals solid + datum-consistent volatile enthalpy",
                airburstSummary.incomingEnthalpyJoules, expectedSolidEnthalpy + expectedVolatileEnthalpy,
                1.0e-12 * (expectedSolidEnthalpy + expectedVolatileEnthalpy), "J");

            // Verify Shuvalov impact atmospheric erosion receives true projectileMassKilograms (denser iron removes
            // strictly more atmosphere than equal-radius chondrite).
            const double equalRadiusVolume = (4.0 / 3.0) * std::numbers::pi * std::pow(10'000.0, 3);
            crustalImpacts::PhysicalBolideImpactEvent rockyErosionBolide{
                .impactTimeSeconds = 200.0,
                .impactDirectionUnit = basePlanet->grid->cellDirections[1U],
                .projectileMassKilograms =
                    equalRadiusVolume * speciesCatalog.silicateChondriticDensityKilogramsPerCubicMeter,
                .projectileDensityKilogramsPerCubicMeter =
                    speciesCatalog.silicateChondriticDensityKilogramsPerCubicMeter,
                .projectileSpeciesKey = speciesCatalog.silicateChondriticSpeciesKey,
                .impactSpeedMetersPerSecond = 22'000.0,
                .impactAngleRadians = 0.25 * std::numbers::pi,
                .impactAzimuthRadians = 0.0,
                .kineticEnergyJoules = 0.5 * equalRadiusVolume *
                                       speciesCatalog.silicateChondriticDensityKilogramsPerCubicMeter * 22'000.0 *
                                       22'000.0,
            };
            crustalImpacts::PhysicalBolideImpactEvent ironErosionBolide = rockyErosionBolide;
            ironErosionBolide.projectileMassKilograms =
                equalRadiusVolume * speciesCatalog.metallicIronDensityKilogramsPerCubicMeter;
            ironErosionBolide.projectileDensityKilogramsPerCubicMeter =
                speciesCatalog.metallicIronDensityKilogramsPerCubicMeter;
            ironErosionBolide.projectileSpeciesKey = speciesCatalog.metallicIronSpeciesKey;
            ironErosionBolide.kineticEnergyJoules =
                0.5 * ironErosionBolide.projectileMassKilograms * 22'000.0 * 22'000.0;
            auto rockyErosionState = *basePlanet;
            auto ironErosionState = *basePlanet;
            columnImpacts::ColumnImpactStepSummary rockyErosionSummary{};
            columnImpacts::ColumnImpactStepSummary ironErosionSummary{};
            const auto rockyErosionApplied =
                columnImpacts::applyBolideImpactToColumns(rockyErosionState, rockyErosionBolide, speciesCatalog,
                                                          escapeVelocity, cellSpacing, workspace, rockyErosionSummary);
            const auto ironErosionApplied =
                columnImpacts::applyBolideImpactToColumns(ironErosionState, ironErosionBolide, speciesCatalog,
                                                          escapeVelocity, cellSpacing, workspace, ironErosionSummary);
            requireSimulationCondition(
                failures,
                rockyErosionApplied.has_value() && ironErosionApplied.has_value() &&
                    rockyErosionSummary.atmosphericEscapeMassKilograms > 0.0 &&
                    ironErosionSummary.atmosphericEscapeMassKilograms >
                        1.5 * rockyErosionSummary.atmosphericEscapeMassKilograms,
                "Shuvalov impact atmospheric erosion uses true projectileMassKilograms (iron erodes > 1.5x chondrite)");
        }
    }

    // 2. P1-I2 & P2: L5 resolved basin (D >= 450 km > 2*h = 446 km) excavates directly and overprints prior craters.
    {
        planetColumns::PlanetParameters parameters{};
        parameters.seed = 42U;
        parameters.subdivisionLevel = 5U;
        parameters.mixingAmplitude = 0.0;
        parameters.uniformInsolationControl = true;
        parameters.enableAtmosphere = false;
        parameters.enableBiosphere = false;
        parameters.enableBolideBombardment = false;
        auto state = planetEvolution::initializePlanetColumns(parameters);
        requireSimulationCondition(failures, state.has_value(),
                                   "L5 planet initializes for resolved basin overprinting");
        if (state) {
            configureColdSolidPlanetColumns(*state, 30'000.0, 7'000.0, 280.0, 100'000.0);
            const auto& grid = *state->grid;
            const double radiusMeters = state->parameters.referenceRadiusMeters;
            const double gravity = state->parameters.surfaceGravityMetersPerSecondSquared;
            const double escapeVelocity = std::sqrt(2.0 * gravity * radiusMeters);
            const double cellSpacing =
                radiusMeters * std::sqrt((4.0 * std::numbers::pi) / static_cast<double>(state->columnCount()));

            const core::Vector3Double basinCenter = grid.cellDirections[0U];
            core::Vector3Double eastAxis{};
            core::Vector3Double northAxis{};
            core::computeLocalEastNorthTangents(basinCenter, eastAxis, northAxis);
            const auto directionAtOffsetMeters = [&](double eastMeters, double northMeters) noexcept {
                return core::normalizeVector(core::addVectors(
                    basinCenter, core::addVectors(core::scaleVector(eastAxis, eastMeters / radiusMeters),
                                                  core::scaleVector(northAxis, northMeters / radiusMeters))));
            };
            const auto makePriorMacroCrater = [&](const core::Vector3Double& centerDirection, double diameterMeters) {
                const auto dimensions =
                    crustalImpacts::computeVolumeConservingCraterDimensions(diameterMeters, gravity);
                return crustalImpacts::ImpactCraterRecord{
                    .centerDirectionX = static_cast<float>(centerDirection.coordinateX),
                    .centerDirectionY = static_cast<float>(centerDirection.coordinateY),
                    .centerDirectionZ = static_cast<float>(centerDirection.coordinateZ),
                    .rimRadiusMeters = static_cast<float>(dimensions.rimRadiusMeters),
                    .excavationDepthMeters = static_cast<float>(dimensions.excavationDepthMeters),
                    .rimHeightMeters = static_cast<float>(dimensions.rimHeightMeters),
                    .centralUpliftHeightMeters = static_cast<float>(dimensions.centralUpliftHeightMeters),
                    .burialFillMeters = 0.0F,
                    .degradationFraction = 0.0F,
                    .complexityBlend = static_cast<float>(dimensions.complexityBlend),
                    .impactAngleRadians = static_cast<float>(0.35 * std::numbers::pi),
                    .impactAzimuthRadians = 0.0F,
                    .hostCellIndex = world::voronoiSphere::locateVoronoiCell(grid, centerDirection),
                };
            };

            // Pre-existing macro craters: one inside the 500+ km bowl, one on the ejecta blanket (~340 km), one remote.
            const core::Vector3Double insideBowlDirection = directionAtOffsetMeters(80'000.0, 0.0);
            const core::Vector3Double ejectaBlanketDirection = directionAtOffsetMeters(340'000.0, 0.0);
            const core::Vector3Double remoteAntipodalDirection = core::scaleVector(basinCenter, -1.0);
            static_cast<void>(
                state->impactCraters.macroCraters.append(makePriorMacroCrater(insideBowlDirection, 40'000.0)));
            static_cast<void>(
                state->impactCraters.macroCraters.append(makePriorMacroCrater(ejectaBlanketDirection, 80'000.0)));
            static_cast<void>(
                state->impactCraters.macroCraters.append(makePriorMacroCrater(remoteAntipodalDirection, 50'000.0)));
            state->impactCraters.cellImpactFluencePerSquareKilometer.assign(grid.totalCellCount, 0.01F);
            state->impactCraters.cellMesoscaleBandReferenceFluencePerSquareKilometer.assign(grid.totalCellCount, 0.01F);
            for (auto& cellBands : state->impactCraters.cellMesoscaleBandFluencePerSquareKilometer) {
                cellBands.fill(0.01F);
            }
            const std::uint32_t generationBeforeAtZero = state->impactCraters.cellSurfaceGenerationId[0U];

            // 28 km metallic iron impactor @ 25 km/s -> D_raw ~ 500+ km >= 2 * 223 km (resolved on L5!).
            const double giantMass = speciesCatalog.metallicIronDensityKilogramsPerCubicMeter *
                                     (std::numbers::pi / 6.0) * std::pow(28'000.0, 3);
            const crustalImpacts::PhysicalBolideImpactEvent giantBasinBolide{
                .impactTimeSeconds = 1.0e14,
                .impactDirectionUnit = basinCenter,
                .projectileMassKilograms = giantMass,
                .projectileDensityKilogramsPerCubicMeter = speciesCatalog.metallicIronDensityKilogramsPerCubicMeter,
                .projectileSpeciesKey = speciesCatalog.metallicIronSpeciesKey,
                .impactSpeedMetersPerSecond = 25'000.0,
                .impactAngleRadians = 0.42 * std::numbers::pi,
                .impactAzimuthRadians = 0.0,
                .kineticEnergyJoules = 0.5 * giantMass * 25'000.0 * 25'000.0,
            };
            const auto beforeBasinState = *state;
            columnImpacts::ColumnImpactApplicationWorkspace workspace{};
            columnImpacts::ColumnImpactStepSummary summary{};
            const auto applied = columnImpacts::applyBolideImpactToColumns(
                *state, giantBasinBolide, speciesCatalog, escapeVelocity, cellSpacing, workspace, summary);
            if (applied) {
                commitSummaryLedgers(*state, summary);
            }
            const auto basinVerified = planetColumns::verifyPlanetColumnStep(beforeBasinState, *state);
            bool foundInsideBowlSurvivor = false;
            bool foundBuriedEjectaCrater = false;
            bool foundUnmodifiedRemoteCrater = false;
            for (std::size_t index = 0U; index < state->impactCraters.macroCraters.size(); ++index) {
                const auto& record = state->impactCraters.macroCraters[index];
                const core::Vector3Double direction{record.centerDirectionX, record.centerDirectionY,
                                                    record.centerDirectionZ};
                if (core::computeDotProduct(direction, insideBowlDirection) > 0.9999) {
                    foundInsideBowlSurvivor = true;
                } else if (core::computeDotProduct(direction, ejectaBlanketDirection) > 0.9999) {
                    foundBuriedEjectaCrater = (record.burialFillMeters > 0.0F && record.degradationFraction > 0.0F);
                } else if (core::computeDotProduct(direction, remoteAntipodalDirection) > 0.9999) {
                    foundUnmodifiedRemoteCrater =
                        (record.burialFillMeters == 0.0F && record.degradationFraction == 0.0F);
                }
            }
            const std::uint32_t ejectaCell = world::voronoiSphere::locateVoronoiCell(grid, ejectaBlanketDirection);
            requireSimulationCondition(
                failures,
                applied.has_value() && basinVerified.has_value() && summary.resolvedBasinCount == 1U &&
                    summary.maximumCraterDiameterMeters >= 450'000.0 && !foundInsideBowlSurvivor &&
                    foundBuriedEjectaCrater && foundUnmodifiedRemoteCrater &&
                    state->impactCraters.cellImpactFluencePerSquareKilometer[0U] == 0.0F &&
                    state->impactCraters.cellSurfaceGenerationId[0U] == generationBeforeAtZero + 2U &&
                    state->impactCraters.cellImpactBurialDepthMeters[ejectaCell] > 0.0F,
                "L5 resolved basin (D >= 450 km) excavates on grid, erases bowl craters, buries ejecta craters, and "
                "resets bowl mesoscale fluence");
        }
    }

    // 3. P1-I4 & P2: Per-band atmospheric screening (1-bar Earth & 90-bar Venus), exact Neukum D^-2 normalization,
    //    band-scaled aeolian abrasion (~R_band^-2), and large-band viscoelastic relaxation.
    {
        const auto vacuumTransmissions =
            crustalImpacts::computeAtmosphericMesoscaleBandFluenceTransmissions(0.0, 8'400.0, 11'186.0, 9.81);
        const auto earthTransmissions =
            crustalImpacts::computeAtmosphericMesoscaleBandFluenceTransmissions(1.225, 8'400.0, 11'186.0, 9.81);
        const auto venusTransmissions =
            crustalImpacts::computeAtmosphericMesoscaleBandFluenceTransmissions(65.0, 15'900.0, 10'360.0, 8.87);
        requireSimulationCondition(
            failures,
            vacuumTransmissions[0U] == 1.0 && vacuumTransmissions[4U] == 1.0 && earthTransmissions[4U] == 0.0 &&
                earthTransmissions[3U] == 0.0 && earthTransmissions[0U] > 0.85 &&
                earthTransmissions[0U] > earthTransmissions[1U] && earthTransmissions[1U] > earthTransmissions[2U] &&
                venusTransmissions[4U] == 0.0 && venusTransmissions[3U] == 0.0 && venusTransmissions[2U] == 0.0 &&
                venusTransmissions[1U] == 0.0 && venusTransmissions[0U] > 0.0 &&
                venusTransmissions[0U] < earthTransmissions[0U],
            "Per-band atmospheric transmission screens 40-130 m craters 100% on Earth & Venus while preserving 4-30 km "
            "craters on 1-bar Earth monotonically across bands");

        // Verify exact Neukum D^-2 cumulative normalization across all 5 bands.
        constexpr double testRadiusMeters = 6'371'000.0;
        const auto resolutions = crustalImpacts::computeMesoscaleBandGridResolutions(testRadiusMeters);
        for (std::uint32_t bandIndex = 0U; bandIndex < crustalImpacts::mesoscaleBandCount; ++bandIndex) {
            const auto metrics = crustalImpacts::computeMesoscaleBandTileMetrics(bandIndex, resolutions[bandIndex],
                                                                                 testRadiusMeters, 1.02);
            const double meanTileAreaSquareKilometers = (4.0 * std::numbers::pi * testRadiusMeters * testRadiusMeters) /
                                                        (6.0 * static_cast<double>(resolutions[bandIndex]) *
                                                         static_cast<double>(resolutions[bandIndex]) * 1.0e6);
            const double generatedDensityPerUnitFluence =
                static_cast<double>(crustalImpacts::mesoscaleBandSlotsPerFluenceBin[bandIndex]) /
                (meanTileAreaSquareKilometers * metrics.saturationFluence);
            const double expectedNeukumDensityPerUnitFluence =
                (1000.0 * 1000.0) * (1.0 / (crustalImpacts::mesoscaleBandMinimumDiameterMeters[bandIndex] *
                                            crustalImpacts::mesoscaleBandMinimumDiameterMeters[bandIndex]) -
                                     1.0 / (crustalImpacts::mesoscaleBandMaximumDiameterMeters[bandIndex] *
                                            crustalImpacts::mesoscaleBandMaximumDiameterMeters[bandIndex]));
            requireSimulationNear(failures, "Mesoscale band bin width matches exact Neukum D^-2 SFD integral",
                                  generatedDensityPerUnitFluence, expectedNeukumDensityPerUnitFluence,
                                  1.0e-11 * expectedNeukumDensityPerUnitFluence, "km^-2");
        }

        // Verify band-scaled aeolian abrasion (Band 4 degrades > 100x faster than Band 0) and Band 0/1 relaxation.
        planetColumns::PlanetParameters parameters{};
        parameters.seed = 42U;
        parameters.subdivisionLevel = 2U;
        parameters.mixingAmplitude = 0.0;
        parameters.uniformInsolationControl = true;
        parameters.enableAtmosphere = false;
        parameters.enableBolideBombardment = true;
        auto aeolianPlanet = planetEvolution::initializePlanetColumns(parameters);
        if (aeolianPlanet) {
            configureColdSolidPlanetColumns(*aeolianPlanet, 30'000.0, 5'000.0, 280.0, 100'000.0);
            const columnImpacts::ColumnImpactSurfaceResurfacing windyResurfacing{
                .aeolianCraterDiffusivitySquareMetersPerSecond = 1.0e-9,
            };
            const time::PhysicalInterval stepInterval{
                .beginSeconds = time::ExactSeconds{0},
                .durationSeconds =
                    time::ExactSeconds{static_cast<std::int64_t>(1.0e6 * chronology::secondsPerJulianYear)},
            };
            const auto advected =
                columnImpacts::advectAndRelaxColumnImpactCatalog(*aeolianPlanet, stepInterval, windyResurfacing);
            const auto& bandZeroTrack = aeolianPlanet->impactCraters.cellMesoscaleBandHistoryTracks[0U][0U];
            const auto& bandFourTrack = aeolianPlanet->impactCraters.cellMesoscaleBandHistoryTracks[0U][4U];
            const double bandZeroOptical =
                bandZeroTrack.knotCount > 0U
                    ? static_cast<double>(
                          bandZeroTrack.knots[bandZeroTrack.knotCount - 1U].cumulativeDegradationOpticalDepth)
                    : 0.0;
            const double bandFourOptical =
                bandFourTrack.knotCount > 0U
                    ? static_cast<double>(
                          bandFourTrack.knots[bandFourTrack.knotCount - 1U].cumulativeDegradationOpticalDepth)
                    : 0.0;
            requireSimulationCondition(
                failures, advected.has_value() && bandZeroOptical > 0.0 && bandFourOptical > 100.0 * bandZeroOptical,
                "Mesoscale aeolian abrasion scales with physical R_band^-2 (Band 4 degrades > 100x faster than Band "
                "0)");

            // Hot thin Hadean felsic crust (T_skin = 750 K, T_crust = 1000 K, H_crust = 10 km) relaxes Band 0
            // (4-30 km) viscously while cold crust preserves Band 0.
            auto hotFelsicPlanet = planetEvolution::initializePlanetColumns(parameters);
            if (hotFelsicPlanet) {
                configureColdSolidPlanetColumns(*hotFelsicPlanet, 10'000.0, 0.0, 750.0, 15'000.0);
                const auto hotAdvected = columnImpacts::advectAndRelaxColumnImpactCatalog(
                    *hotFelsicPlanet, stepInterval, columnImpacts::ColumnImpactSurfaceResurfacing{});
                const auto& hotBandZeroTrack = hotFelsicPlanet->impactCraters.cellMesoscaleBandHistoryTracks[0U][0U];
                const double hotBandZeroOptical =
                    hotBandZeroTrack.knotCount > 0U
                        ? static_cast<double>(
                              hotBandZeroTrack.knots[hotBandZeroTrack.knotCount - 1U].cumulativeDegradationOpticalDepth)
                        : 0.0;
                requireSimulationCondition(
                    failures, hotAdvected.has_value() && hotBandZeroOptical > 0.01,
                    "Large mesoscale Band 0 (4-30 km) undergoes Solomon viscoelastic relaxation on hot felsic crust");
            }
        }
    }

    // 4. P1-I6: L6 fast-advected macro crater (> 12 Voronoi cells in 1 step) persists cleanly in spatial index.
    {
        planetColumns::PlanetParameters parameters{};
        parameters.seed = 42U;
        parameters.subdivisionLevel = 6U; // ~112 km cell spacing
        parameters.mixingAmplitude = 0.0;
        parameters.uniformInsolationControl = true;
        parameters.enableAtmosphere = false;
        parameters.enableBiosphere = false;
        parameters.enableBolideBombardment = false;
        auto state = planetEvolution::initializePlanetColumns(parameters);
        requireSimulationCondition(failures, state.has_value(),
                                   "L6 planet initializes for fast macro-crater advection");
        if (state) {
            configureColdSolidPlanetColumns(*state, 20'000.0, 7'000.0, 280.0, 100'000.0);
            const auto& grid = *state->grid;
            const double radiusMeters = state->parameters.referenceRadiusMeters;
            const double gravity = state->parameters.surfaceGravityMetersPerSecondSquared;
            // Rigid rotation around Y-axis moving equatorial cells by ~1,800 km (~16 Voronoi cells on L6) in 1 step.
            constexpr double targetArcMeters = 1'800'000.0;
            const double durationSeconds = 10.0e6 * chronology::secondsPerJulianYear;
            const double angularSpeedRadiansPerSecond = (targetArcMeters / radiusMeters) / durationSeconds;
            std::uint32_t equatorialCell = 0U;
            double smallestAbsoluteLatitude = 2.0;
            for (std::uint32_t cellIndex = 0U; cellIndex < grid.totalCellCount; ++cellIndex) {
                const auto& direction = grid.cellDirections[cellIndex];
                const double absoluteLatitude = std::abs(direction.coordinateY);
                if (absoluteLatitude < smallestAbsoluteLatitude) {
                    smallestAbsoluteLatitude = absoluteLatitude;
                    equatorialCell = cellIndex;
                }
                const core::Vector3Double omegaCrossDirection{
                    angularSpeedRadiansPerSecond * direction.coordinateZ,
                    0.0,
                    -angularSpeedRadiansPerSecond * direction.coordinateX,
                };
                const core::Vector3Double tangentVelocity = core::scaleVector(omegaCrossDirection, radiusMeters);
                state->plateVelocityEastMetersPerSecond[cellIndex] =
                    core::computeDotProduct(tangentVelocity, grid.cellEastTangents[cellIndex]);
                state->plateVelocityNorthMetersPerSecond[cellIndex] =
                    core::computeDotProduct(tangentVelocity, grid.cellNorthTangents[cellIndex]);
            }
            const auto dimensions = crustalImpacts::computeVolumeConservingCraterDimensions(60'000.0, gravity);
            const core::Vector3Double initialDirection = grid.cellDirections[equatorialCell];
            static_cast<void>(state->impactCraters.macroCraters.append(crustalImpacts::ImpactCraterRecord{
                .centerDirectionX = static_cast<float>(initialDirection.coordinateX),
                .centerDirectionY = static_cast<float>(initialDirection.coordinateY),
                .centerDirectionZ = static_cast<float>(initialDirection.coordinateZ),
                .rimRadiusMeters = static_cast<float>(dimensions.rimRadiusMeters),
                .excavationDepthMeters = static_cast<float>(dimensions.excavationDepthMeters),
                .rimHeightMeters = static_cast<float>(dimensions.rimHeightMeters),
                .centralUpliftHeightMeters = static_cast<float>(dimensions.centralUpliftHeightMeters),
                .burialFillMeters = 0.0F,
                .degradationFraction = 0.0F,
                .complexityBlend = static_cast<float>(dimensions.complexityBlend),
                .impactAngleRadians = static_cast<float>(0.35 * std::numbers::pi),
                .impactAzimuthRadians = 0.0F,
                .hostCellIndex = equatorialCell,
            }));
            const auto advected = columnImpacts::advectAndRelaxColumnImpactCatalog(
                *state, time::PhysicalInterval{
                            .beginSeconds = time::ExactSeconds{0},
                            .durationSeconds = time::ExactSeconds{static_cast<std::int64_t>(durationSeconds)},
                        });
            requireSimulationCondition(failures, advected.has_value() && state->impactCraters.macroCraters.size() == 1U,
                                       "L6 fast-advected macro crater survives 16-cell single-step drift");
            if (advected && state->impactCraters.macroCraters.size() == 1U) {
                const auto& moved = state->impactCraters.macroCraters[0U];
                const core::Vector3Double movedDirection =
                    core::normalizeVector({moved.centerDirectionX, moved.centerDirectionY, moved.centerDirectionZ});
                const std::uint32_t authoritativeNearestCell =
                    world::voronoiSphere::locateVoronoiCell(grid, movedDirection);
                const auto spatialIndex =
                    crustalImpacts::buildImpactCraterSpatialIndex(grid, radiusMeters, state->impactCraters);
                const auto sampleAtCenter = crustalImpacts::evaluateMacroImpactCratersAtDirection(
                    state->impactCraters, spatialIndex, movedDirection, authoritativeNearestCell);
                // Complex 60 km crater has central uplift at r = 0 (~-426 m); verify negative crater basin depression
                // at center (< -300 m) and exact Delaunay hostCellIndex update after 16-cell single-step drift.
                requireSimulationCondition(
                    failures,
                    moved.hostCellIndex == authoritativeNearestCell && moved.hostCellIndex != equatorialCell &&
                        sampleAtCenter.elevationDeltaMeters < -300.0,
                    "L6 fast-advected macro crater updates exact Delaunay hostCellIndex and stays visible in spatial "
                    "index");
            }
        }
    }

    // 5. P2 physics checks: iron-rich felsic Solomon viscosity, smooth z_b = 0 Mars entry, Safronov gravitational
    //    focusing, and physical d_tc / H_lith plate-cracking gate.
    {
        // 85% felsic + 15% metallic iron has bulk density ~2995 kg/m^3 (> basalt 2950 kg/m^3), yet must retain
        // felsic-regime relaxation viscosity rather than jumping 69,000x into dry basalt.
        constexpr double testPressurePascals = 2.0e8;
        constexpr double testTemperatureKelvin = 850.0;
        const double pureFelsicViscosity = crustalImpacts::computeCrustalRelaxationViscosityPascalSeconds(
            1.0, 0.0, testPressurePascals, testTemperatureKelvin, 1120.0, 1320.0, 0.0);
        const double ironRichFelsicViscosity = crustalImpacts::computeCrustalRelaxationViscosityPascalSeconds(
            0.85, 0.15, testPressurePascals, testTemperatureKelvin, 1120.0, 1320.0, 0.0);
        const double pureBasaltViscosity = crustalImpacts::computeCrustalRelaxationViscosityPascalSeconds(
            0.0, 0.0, testPressurePascals, testTemperatureKelvin, 1320.0, 1520.0, 0.0);
        requireSimulationCondition(
            failures,
            ironRichFelsicViscosity < 5.0 * pureFelsicViscosity &&
                pureBasaltViscosity > 100.0 * ironRichFelsicViscosity,
            "Iron-rich felsic crust (85% felsic + 15% iron) keeps felsic Solomon viscosity instead of dry basalt");

        // Smooth z_b = 0 airburst-to-ground transition on Mars (rho_0 = 0.015 kg/m^3, H = 11.1 km): no 0 -> 63.5%
        // cliff.
        constexpr double marsAirDensity = 0.015;
        constexpr double marsScaleHeight = 11'100.0;
        auto evaluateMarsStonyAtDiameter = [&](double diameterMeters) noexcept {
            const double mass = 3300.0 * (std::numbers::pi / 6.0) * diameterMeters * diameterMeters * diameterMeters;
            crustalImpacts::PhysicalBolideImpactEvent probe{};
            probe.projectileMassKilograms = mass;
            probe.projectileDensityKilogramsPerCubicMeter = 3300.0;
            probe.impactSpeedMetersPerSecond = 15'000.0;
            probe.impactAngleRadians = 0.25 * std::numbers::pi;
            probe.kineticEnergyJoules = 0.5 * mass * 15'000.0 * 15'000.0;
            return crustalImpacts::evaluateBolideAtmosphericEntry(probe, marsAirDensity, marsScaleHeight);
        };
        double lowDiameter = 1.0;
        double highDiameter = 20.0;
        for (int iteration = 0; iteration < 48; ++iteration) {
            const double midpoint = 0.5 * (lowDiameter + highDiameter);
            if (evaluateMarsStonyAtDiameter(midpoint).airburstAltitudeMeters > 0.0) {
                lowDiameter = midpoint;
            } else {
                highDiameter = midpoint;
            }
        }
        const double crossingDiameter = 0.5 * (lowDiameter + highDiameter);
        const auto justAboveBurst = evaluateMarsStonyAtDiameter(crossingDiameter * 0.999);
        const auto justBelowBurst = evaluateMarsStonyAtDiameter(crossingDiameter * 1.001);
        const double aboveKineticEnergyFraction =
            justAboveBurst.surfaceDeliveredKineticEnergyJoules /
            std::max(justAboveBurst.surfaceDeliveredKineticEnergyJoules + justAboveBurst.atmosphericHeatingEnergyJoules,
                     1.0);
        const double belowKineticEnergyFraction =
            justBelowBurst.surfaceDeliveredKineticEnergyJoules /
            std::max(justBelowBurst.surfaceDeliveredKineticEnergyJoules + justBelowBurst.atmosphericHeatingEnergyJoules,
                     1.0);
        requireSimulationCondition(
            failures,
            justAboveBurst.airburstAltitudeMeters > 0.0 && justBelowBurst.airburstAltitudeMeters < 0.0 &&
                !justAboveBurst.airburstOccurred &&
                std::abs(belowKineticEnergyFraction - aboveKineticEnergyFraction) < 0.02,
            "Mars grazing airburst transitions smoothly across z_b == 0 without a discontinuous KE cliff");

        // Safronov gravitational focusing relative to Earth: exact 1.0 at Earth, Moon < Mars < Earth < Super-Earth.
        const double moonFocus = crustalImpacts::computeGravitationalFocusingFactorRelativeToEarth(2'380.0);
        const double marsFocus = crustalImpacts::computeGravitationalFocusingFactorRelativeToEarth(5'027.0);
        const double earthFocus = crustalImpacts::computeGravitationalFocusingFactorRelativeToEarth(
            crustalImpacts::earthReferenceEscapeVelocityMetersPerSecond);
        const double superEarthFocus = crustalImpacts::computeGravitationalFocusingFactorRelativeToEarth(16'000.0);
        requireSimulationNear(failures, "Safronov gravitational focusing equals exact 1.0 on Earth", earthFocus, 1.0,
                              1.0e-15, "");
        requireSimulationCondition(
            failures, moonFocus > 0.50 && moonFocus < marsFocus && marsFocus < earthFocus && superEarthFocus > 1.40,
            "Safronov gravitational focusing scales monotonically across Moon < Mars < Earth < Super-Earth");

        // Physical d_tc / H_lith plate-cracking gate: thin 12 km Hadean lithosphere cracks for an 8 km impactor
        // (D < 380 km), whereas a thick 150 km cratonic keel resists a 15 km impactor.
        auto makeSilicateBolide = [&](double diameterMeters) noexcept {
            const double mass = 3300.0 * (std::numbers::pi / 6.0) * diameterMeters * diameterMeters * diameterMeters;
            crustalImpacts::PhysicalBolideImpactEvent event{};
            event.projectileMassKilograms = mass;
            event.projectileDensityKilogramsPerCubicMeter = 3300.0;
            event.projectileSpeciesKey = speciesCatalog.silicateChondriticSpeciesKey;
            event.impactSpeedMetersPerSecond = 20'000.0;
            event.impactAngleRadians = 0.35 * std::numbers::pi;
            event.kineticEnergyJoules = 0.5 * mass * 20'000.0 * 20'000.0;
            return event;
        };
        crustalImpacts::LocalImpactTargetProperties thinHadeanTarget{};
        thinHadeanTarget.lithosphereThicknessMeters = 12'000.0;
        crustalImpacts::LocalImpactTargetProperties thickCratonTarget{};
        thickCratonTarget.lithosphereThicknessMeters = 150'000.0;
        const auto thinResponse =
            crustalImpacts::computeBolideImpactResponse(makeSilicateBolide(8'000.0), thinHadeanTarget);
        const auto thickResponse =
            crustalImpacts::computeBolideImpactResponse(makeSilicateBolide(15'000.0), thickCratonTarget);
        const double thinCrackDamage = crustalImpacts::evaluateGiantImpactCookieCrackDamage(
            0.5 * thinResponse.rawFinalRimDiameterMeters, 0.0, 0.5 * thinResponse.rawFinalRimDiameterMeters,
            thinResponse.projectileDiameterMeters, thinResponse.peakShockPressurePascals, 50.0e6, 42ULL,
            thinResponse.lithosphericPenetrationRatio, thinResponse.solidCrustCompetenceFactor);
        requireSimulationCondition(
            failures,
            thinResponse.rawFinalRimDiameterMeters < 380'000.0 && thinResponse.triggersLithosphericPlateCracking &&
                thinCrackDamage > 0.1 && !thickResponse.triggersLithosphericPlateCracking,
            "Physical d_tc / H_lith gate cracks thin 12 km Hadean lithosphere (< 380 km basin) while 150 km craton "
            "resists");
    }

    // 6. Wave-2 review regression suite:
    //    (a) Per-band atmospheric transmission vs 1,000-bin discrete quadrature on Mars, near-vacuum, & Hadean steam;
    //    (b) Closed-form Cathles/Solomon two-layer viscosity continuity across flowDepth == H_crust & r >> 1 check;
    //    (c) Deferred compaction & firstNewMacroCraterIndex alignment + oblique grazing (10 deg) resolved basin;
    //    (d) Direct vs region-hoisted parity with synchronized divergent per-band fluences & history tracks;
    //    (e) 1T == 4T bitwise parity for fast-advected L6 macro craters + Dunavant 3-point quadratic exactness;
    //    (f) Heavy atmospheric blowoff with erosion mechanical work > shock thermal energy & exact step conservation.
    {
        // 6a. Per-band atmospheric transmission vs 1,000-bin discrete quadrature.
        const auto computeDiscreteSpeciesTransmission =
            [](double surfaceAirDensity, double scaleHeight, double nominalSpeed, double entryAngleRadians,
               double projectileDensity, double minimumDiameterMeters, double maximumDiameterMeters,
               double minimumCraterDiameterMeters, double surfaceGravity, double targetDensity) noexcept -> double {
            const double totalSpan =
                crustalImpacts::evaluateModernEarthNormalizedCumulativeRate(minimumDiameterMeters) -
                crustalImpacts::evaluateModernEarthNormalizedCumulativeRate(maximumDiameterMeters);
            if (!(totalSpan > 0.0)) {
                return 0.0;
            }
            constexpr std::uint32_t quadratureBinCount = 1000U;
            const double lowerLogarithm = std::log(minimumDiameterMeters);
            const double upperLogarithm = std::log(maximumDiameterMeters);
            const double binStepLogarithm = (upperLogarithm - lowerLogarithm) / static_cast<double>(quadratureBinCount);
            const double sineAngle = std::sin(entryAngleRadians);
            double survivingWeight = 0.0;
            for (std::uint32_t binIndex = 0U; binIndex < quadratureBinCount; ++binIndex) {
                const double binLowLogarithm = lowerLogarithm + static_cast<double>(binIndex) * binStepLogarithm;
                const double binHighLogarithm = lowerLogarithm + static_cast<double>(binIndex + 1U) * binStepLogarithm;
                const double binLowerDiameter = std::exp(binLowLogarithm);
                const double binUpperDiameter = std::exp(binHighLogarithm);
                const double binMidpointDiameter = std::exp(0.5 * (binLowLogarithm + binHighLogarithm));
                const double binWeight = crustalImpacts::evaluateModernEarthNormalizedCumulativeRate(binLowerDiameter) -
                                         crustalImpacts::evaluateModernEarthNormalizedCumulativeRate(binUpperDiameter);
                const double projectileMass = projectileDensity * (std::numbers::pi / 6.0) * binMidpointDiameter *
                                              binMidpointDiameter * binMidpointDiameter;
                crustalImpacts::PhysicalBolideImpactEvent probe{};
                probe.projectileMassKilograms = projectileMass;
                probe.projectileDensityKilogramsPerCubicMeter = projectileDensity;
                probe.impactSpeedMetersPerSecond = nominalSpeed;
                probe.impactAngleRadians = entryAngleRadians;
                probe.kineticEnergyJoules = 0.5 * projectileMass * nominalSpeed * nominalSpeed;
                const auto entry =
                    crustalImpacts::evaluateBolideAtmosphericEntry(probe, surfaceAirDensity, scaleHeight);
                if (entry.airburstOccurred || entry.surfaceImpactSpeedMetersPerSecond <
                                                  crustalImpacts::minimumCrateringSurfaceSpeedMetersPerSecond) {
                    continue;
                }
                const double finalCraterDiameter = crustalImpacts::computeVacuumCraterFinalDiameterMeters(
                    binMidpointDiameter, projectileDensity, targetDensity, surfaceGravity,
                    entry.surfaceImpactSpeedMetersPerSecond, sineAngle);
                if (finalCraterDiameter >= minimumCraterDiameterMeters) {
                    survivingWeight += binWeight;
                }
            }
            return std::clamp(survivingWeight / totalSpan, 0.0, 1.0);
        };

        constexpr double medianEntryAngle = 0.25 * std::numbers::pi;
        const double medianSineAngle = std::sin(medianEntryAngle);
        constexpr double referenceTargetDensity = 2950.0;
        constexpr double silicateDensity = 3300.0;
        constexpr double metallicDensity = 7874.0;

        // Present-day Mars (rho_0 = 0.015, H = 11.1 km, g = 3.72, v_esc = 5,027 m/s).
        constexpr double marsAirDensity = 0.015;
        constexpr double marsScaleHeight = 11'100.0;
        constexpr double marsGravity = 3.72;
        constexpr double marsEscapeSpeed = 5'027.0;
        const double marsNominalSpeed = std::sqrt(marsEscapeSpeed * marsEscapeSpeed +
                                                  crustalImpacts::referenceBolideApproachSpeedMetersPerSecond *
                                                      crustalImpacts::referenceBolideApproachSpeedMetersPerSecond);
        const auto marsAnalyticalBands = crustalImpacts::computeAtmosphericMesoscaleBandFluenceTransmissions(
            marsAirDensity, marsScaleHeight, marsEscapeSpeed, marsGravity, referenceTargetDensity, silicateDensity,
            metallicDensity);
        double marsMaximumBandDiscrepancy = 0.0;
        double marsBandThreeIronAnalytical = 0.0;
        double marsBandThreeIronDiscrete = 0.0;
        for (std::uint32_t bandIndex = 0U; bandIndex < crustalImpacts::mesoscaleBandCount; ++bandIndex) {
            const double minimumCrater = crustalImpacts::mesoscaleBandMinimumDiameterMeters[bandIndex];
            const double maximumCrater = crustalImpacts::mesoscaleBandMaximumDiameterMeters[bandIndex];
            const double silicateMinimumDiameter = crustalImpacts::solveProjectileDiameterForCraterDiameterMeters(
                minimumCrater, silicateDensity, referenceTargetDensity, marsGravity, marsNominalSpeed, medianSineAngle);
            const double silicateMaximumDiameter = crustalImpacts::solveProjectileDiameterForCraterDiameterMeters(
                maximumCrater, silicateDensity, referenceTargetDensity, marsGravity, marsNominalSpeed, medianSineAngle);
            const double ironMinimumDiameter = crustalImpacts::solveProjectileDiameterForCraterDiameterMeters(
                minimumCrater, metallicDensity, referenceTargetDensity, marsGravity, marsNominalSpeed, medianSineAngle);
            const double ironMaximumDiameter = crustalImpacts::solveProjectileDiameterForCraterDiameterMeters(
                maximumCrater, metallicDensity, referenceTargetDensity, marsGravity, marsNominalSpeed, medianSineAngle);
            const double discreteSilicate = computeDiscreteSpeciesTransmission(
                marsAirDensity, marsScaleHeight, marsNominalSpeed, medianEntryAngle, silicateDensity,
                silicateMinimumDiameter, silicateMaximumDiameter, minimumCrater, marsGravity, referenceTargetDensity);
            const double discreteIron = computeDiscreteSpeciesTransmission(
                marsAirDensity, marsScaleHeight, marsNominalSpeed, medianEntryAngle, metallicDensity,
                ironMinimumDiameter, ironMaximumDiameter, minimumCrater, marsGravity, referenceTargetDensity);
            const double discreteBlended = (1.0 - crustalImpacts::metallicBolidePopulationFraction) * discreteSilicate +
                                           crustalImpacts::metallicBolidePopulationFraction * discreteIron;
            marsMaximumBandDiscrepancy =
                std::max(marsMaximumBandDiscrepancy, std::abs(marsAnalyticalBands[bandIndex] - discreteBlended));
            if (bandIndex == 3U) {
                marsBandThreeIronAnalytical = crustalImpacts::computeSpeciesAtmosphericTransmissionOnProjectileRange(
                    marsAirDensity, marsScaleHeight, marsNominalSpeed, medianEntryAngle, metallicDensity,
                    ironMinimumDiameter, ironMaximumDiameter, minimumCrater, marsGravity, referenceTargetDensity);
                marsBandThreeIronDiscrete = discreteIron;
            }
        }
        requireSimulationCondition(
            failures,
            marsMaximumBandDiscrepancy < 0.01 && marsBandThreeIronAnalytical > 0.95 &&
                std::abs(marsBandThreeIronAnalytical - marsBandThreeIronDiscrete) < 0.01,
            "Mars per-band atmospheric transmission & Band-3 intact iron match 1,000-bin quadrature within < 0.01");

        // Near-vacuum continuity (rho_0 = 1e-6 kg/m^3 -> > 0.999 across all 5 bands, zero vacuum cliff).
        const auto earthNearVacuumBands = crustalImpacts::computeAtmosphericMesoscaleBandFluenceTransmissions(
            1.0e-6, 8'400.0, crustalImpacts::earthReferenceEscapeVelocityMetersPerSecond,
            crustalImpacts::earthReferenceSurfaceGravityMetersPerSecondSquared);
        const auto marsNearVacuumBands = crustalImpacts::computeAtmosphericMesoscaleBandFluenceTransmissions(
            1.0e-6, marsScaleHeight, marsEscapeSpeed, marsGravity);
        bool allNearVacuumContinuous = true;
        for (std::uint32_t bandIndex = 0U; bandIndex < crustalImpacts::mesoscaleBandCount; ++bandIndex) {
            if (!(earthNearVacuumBands[bandIndex] > 0.999 && earthNearVacuumBands[bandIndex] <= 1.0 &&
                  marsNearVacuumBands[bandIndex] > 0.999 && marsNearVacuumBands[bandIndex] <= 1.0)) {
                allNearVacuumContinuous = false;
            }
        }
        requireSimulationCondition(
            failures, allNearVacuumContinuous,
            "Near-vacuum per-band atmospheric transmission (rho_0 = 1e-6) stays > 0.999 across all 5 bands");

        // Hadean steam (rho_0 = 0.5 & 0.45 kg/m^3, H = 150 km): verify Band-1/2 iron intact boundary & unimodal island.
        const double earthNominalSpeed = std::sqrt(crustalImpacts::earthReferenceEscapeVelocityMetersPerSecond *
                                                       crustalImpacts::earthReferenceEscapeVelocityMetersPerSecond +
                                                   crustalImpacts::referenceBolideApproachSpeedMetersPerSecond *
                                                       crustalImpacts::referenceBolideApproachSpeedMetersPerSecond);
        constexpr double hadeanScaleHeight = 150'000.0;
        const auto verifyHadeanSteamCase = [&](double steamAirDensity, bool requireBandOnePositive) {
            const auto analyticalBands = crustalImpacts::computeAtmosphericMesoscaleBandFluenceTransmissions(
                steamAirDensity, hadeanScaleHeight, crustalImpacts::earthReferenceEscapeVelocityMetersPerSecond,
                crustalImpacts::earthReferenceSurfaceGravityMetersPerSecondSquared, referenceTargetDensity,
                silicateDensity, metallicDensity);
            double maximumBandDiscrepancy = 0.0;
            double bandOneIronDiscrepancy = 0.0;
            double bandTwoIronDiscrepancy = 0.0;
            double bandOneIronAnalytical = 0.0;
            double bandTwoIronAnalytical = 0.0;
            for (std::uint32_t bandIndex = 0U; bandIndex < crustalImpacts::mesoscaleBandCount; ++bandIndex) {
                const double minimumCrater = crustalImpacts::mesoscaleBandMinimumDiameterMeters[bandIndex];
                const double maximumCrater = crustalImpacts::mesoscaleBandMaximumDiameterMeters[bandIndex];
                const double silicateMinimumDiameter = crustalImpacts::solveProjectileDiameterForCraterDiameterMeters(
                    minimumCrater, silicateDensity, referenceTargetDensity,
                    crustalImpacts::earthReferenceSurfaceGravityMetersPerSecondSquared, earthNominalSpeed,
                    medianSineAngle);
                const double silicateMaximumDiameter = crustalImpacts::solveProjectileDiameterForCraterDiameterMeters(
                    maximumCrater, silicateDensity, referenceTargetDensity,
                    crustalImpacts::earthReferenceSurfaceGravityMetersPerSecondSquared, earthNominalSpeed,
                    medianSineAngle);
                const double ironMinimumDiameter = crustalImpacts::solveProjectileDiameterForCraterDiameterMeters(
                    minimumCrater, metallicDensity, referenceTargetDensity,
                    crustalImpacts::earthReferenceSurfaceGravityMetersPerSecondSquared, earthNominalSpeed,
                    medianSineAngle);
                const double ironMaximumDiameter = crustalImpacts::solveProjectileDiameterForCraterDiameterMeters(
                    maximumCrater, metallicDensity, referenceTargetDensity,
                    crustalImpacts::earthReferenceSurfaceGravityMetersPerSecondSquared, earthNominalSpeed,
                    medianSineAngle);
                const double discreteSilicate = computeDiscreteSpeciesTransmission(
                    steamAirDensity, hadeanScaleHeight, earthNominalSpeed, medianEntryAngle, silicateDensity,
                    silicateMinimumDiameter, silicateMaximumDiameter, minimumCrater,
                    crustalImpacts::earthReferenceSurfaceGravityMetersPerSecondSquared, referenceTargetDensity);
                const double discreteIron = computeDiscreteSpeciesTransmission(
                    steamAirDensity, hadeanScaleHeight, earthNominalSpeed, medianEntryAngle, metallicDensity,
                    ironMinimumDiameter, ironMaximumDiameter, minimumCrater,
                    crustalImpacts::earthReferenceSurfaceGravityMetersPerSecondSquared, referenceTargetDensity);
                const double discreteBlended =
                    (1.0 - crustalImpacts::metallicBolidePopulationFraction) * discreteSilicate +
                    crustalImpacts::metallicBolidePopulationFraction * discreteIron;
                maximumBandDiscrepancy =
                    std::max(maximumBandDiscrepancy, std::abs(analyticalBands[bandIndex] - discreteBlended));
                if (bandIndex == 1U || bandIndex == 2U) {
                    const double analyticalIron =
                        crustalImpacts::computeSpeciesAtmosphericTransmissionOnProjectileRange(
                            steamAirDensity, hadeanScaleHeight, earthNominalSpeed, medianEntryAngle, metallicDensity,
                            ironMinimumDiameter, ironMaximumDiameter, minimumCrater,
                            crustalImpacts::earthReferenceSurfaceGravityMetersPerSecondSquared, referenceTargetDensity);
                    if (bandIndex == 1U) {
                        bandOneIronAnalytical = analyticalIron;
                        bandOneIronDiscrepancy = std::abs(analyticalIron - discreteIron);
                    } else {
                        bandTwoIronAnalytical = analyticalIron;
                        bandTwoIronDiscrepancy = std::abs(analyticalIron - discreteIron);
                    }
                }
            }
            requireSimulationCondition(
                failures,
                maximumBandDiscrepancy < 0.01 && bandOneIronDiscrepancy < 0.01 && bandTwoIronDiscrepancy < 0.01 &&
                    bandTwoIronAnalytical > 0.05 && (!requireBandOnePositive || bandOneIronAnalytical > 0.05),
                "Hadean steam per-band transmission & Band-1/2 iron match 1,000-bin quadrature within < 0.01");
        };
        verifyHadeanSteamCase(0.5, false);
        verifyHadeanSteamCase(0.30, true);
        verifyHadeanSteamCase(0.25, true);

        // 6b. Closed-form Cathles/Solomon two-layer relaxation viscosity continuity across flowDepth == H_crust
        //     and weak-crust-over-stiff-mantle Stokes channel-flow check (r = eta_m / eta_c >> 1).
        {
            planetColumns::PlanetParameters parameters{};
            parameters.seed = 42U;
            parameters.subdivisionLevel = 2U;
            parameters.mixingAmplitude = 0.0;
            parameters.uniformInsolationControl = true;
            parameters.enableAtmosphere = false;
            parameters.enableBolideBombardment = false;
            auto continuityPlanet = planetEvolution::initializePlanetColumns(parameters);
            requireSimulationCondition(failures, continuityPlanet.has_value(),
                                       "L2 planet initializes for Solomon two-layer continuity check");
            if (continuityPlanet) {
                configureColdSolidPlanetColumns(*continuityPlanet, 0.0, 20'000.0, 300.0, 22'000.0);
                continuityPlanet->crustTemperatureKelvin[0U] = 700.0;
                continuityPlanet->mantleTemperatureKelvin[0U] = 1650.0;
                const double gravity = continuityPlanet->parameters.surfaceGravityMetersPerSecondSquared;
                const double crossingDiameterMeters =
                    20'000.0 / crustalImpacts::craterViscousRelaxationDepthToDiameterRatio;
                const double rateBelow = columnImpacts::computeColumnCraterViscousRelaxationRatePerSecond(
                    *continuityPlanet, 0U, 0.9999 * crossingDiameterMeters, gravity);
                const double rateAbove = columnImpacts::computeColumnCraterViscousRelaxationRatePerSecond(
                    *continuityPlanet, 0U, 1.0001 * crossingDiameterMeters, gravity);
                const double jumpRatio = (rateBelow > 0.0 && rateAbove > 0.0)
                                             ? (std::max(rateBelow, rateAbove) / std::min(rateBelow, rateAbove))
                                             : 1.0e9;
                requireSimulationCondition(failures, rateBelow > 0.0 && rateAbove > 0.0 && jumpRatio < 1.02,
                                           "Solomon two-layer relaxation rate stays continuous (< 1.02x across "
                                           "+/-0.01% of flowDepth == H_crust)");

                // Weak felsic crust (H_c = 35 km) over stiff cold forsterite Moho (r = eta_m / eta_c >> 1).
                configureColdSolidPlanetColumns(*continuityPlanet, 35'000.0, 0.0, 450.0, 100'000.0);
                continuityPlanet->crustTemperatureKelvin[0U] = 750.0;
                continuityPlanet->mantleTemperatureKelvin[0U] = 1600.0;
                continuityPlanet->surfaceLiquidFraction[0U] = 0.0;
                constexpr double basinDiameterMeters = 200'000.0;
                const double actualRate = columnImpacts::computeColumnCraterViscousRelaxationRatePerSecond(
                    *continuityPlanet, 0U, basinDiameterMeters, gravity);
                const auto bulk = planetColumns::computeColumnCrustBulkProperties(*continuityPlanet, 0U);
                const auto phase =
                    planetColumns::computeCrustPhaseProperties(bulk.felsicMassFraction, bulk.ironMassFraction);
                const double mohoTemperatureKelvin = 2.0 * 750.0 - 450.0;
                const double mohoPressurePascals =
                    bulk.bulkDensityKilogramsPerCubicMeter * gravity * bulk.totalThicknessMeters;
                const double crustViscosity = crustalImpacts::computeCrustalRelaxationViscosityPascalSeconds(
                    bulk.felsicMassFraction, bulk.ironMassFraction, mohoPressurePascals, mohoTemperatureKelvin,
                    phase.solidusTemperatureKelvin, phase.liquidusTemperatureKelvin,
                    rheology::smoothMeltMobilityFactor(0.0));
                const auto [mantleSolidus, mantleLiquidus] = thermodynamics::solidusAndLiquidusTemperaturesKelvin(
                    thermodynamics::forsteriteEquationOfState, mohoPressurePascals);
                const double mantleLiquidFraction = std::clamp(
                    (mohoTemperatureKelvin - mantleSolidus) / std::max(mantleLiquidus - mantleSolidus, 50.0), 0.0, 1.0);
                const double mantleViscosity = rheology::computeEffectiveShearViscosityFromEquationOfState(
                    thermodynamics::forsteriteEquationOfState, mohoPressurePascals, mohoTemperatureKelvin,
                    mantleLiquidFraction);
                const double viscosityContrast = mantleViscosity / std::max(crustViscosity, 1.0e-30);
                const double wavenumberThickness =
                    (2.0 * std::numbers::pi * bulk.totalThicknessMeters) / basinDiameterMeters;
                const double hyperbolicSine = std::sinh(wavenumberThickness);
                const double hyperbolicCosine = std::cosh(wavenumberThickness);
                const double expectedNumerator =
                    viscosityContrast * viscosityContrast *
                        (hyperbolicCosine * hyperbolicCosine + wavenumberThickness * wavenumberThickness) +
                    2.0 * viscosityContrast * hyperbolicSine * hyperbolicCosine +
                    (hyperbolicSine * hyperbolicSine - wavenumberThickness * wavenumberThickness);
                const double expectedDenominator =
                    viscosityContrast * viscosityContrast * (hyperbolicSine * hyperbolicCosine - wavenumberThickness) +
                    viscosityContrast * (hyperbolicCosine * hyperbolicCosine + hyperbolicSine * hyperbolicSine) +
                    (hyperbolicSine * hyperbolicCosine + wavenumberThickness);
                const double expectedEffectiveRatio = expectedNumerator / expectedDenominator;
                const double actualEffectiveViscosity =
                    actualRate > 0.0 ? ((bulk.bulkDensityKilogramsPerCubicMeter * gravity * basinDiameterMeters) /
                                        (4.0 * std::numbers::pi * actualRate))
                                     : 0.0;
                const double actualEffectiveRatio = actualEffectiveViscosity / std::max(crustViscosity, 1.0e-30);
                requireSimulationCondition(
                    failures, viscosityContrast > 1000.0 && actualRate > 0.0 && actualEffectiveRatio < 20.0,
                    "Weak felsic crust over stiff mantle enters Stokes channel-flow regime (r > 1000, eta_eff/eta_c < "
                    "20)");
                requireSimulationNear(
                    failures, "Weak-crust-over-stiff-mantle eta_eff/eta_c matches analytical Cathles/Solomon within 1%",
                    actualEffectiveRatio, expectedEffectiveRatio, 0.01 * expectedEffectiveRatio, "");
            }
        }

        // 6c. Deferred compaction + firstNewMacroCraterIndex alignment AND oblique grazing (10 deg) resolved basin.
        {
            planetColumns::PlanetParameters parameters{};
            parameters.seed = 42U;
            parameters.subdivisionLevel = 5U;
            parameters.mixingAmplitude = 0.0;
            parameters.uniformInsolationControl = true;
            parameters.enableAtmosphere = false;
            parameters.enableBolideBombardment = true;
            auto deferredState = planetEvolution::initializePlanetColumns(parameters);
            requireSimulationCondition(failures, deferredState.has_value(),
                                       "L5 planet initializes for deferred compaction and oblique basin checks");
            if (deferredState) {
                configureColdSolidPlanetColumns(*deferredState, 30'000.0, 7'000.0, 280.0, 100'000.0);
                const auto& grid = *deferredState->grid;
                const double radiusMeters = deferredState->parameters.referenceRadiusMeters;
                const double gravity = deferredState->parameters.surfaceGravityMetersPerSecondSquared;
                const double escapeVelocity = std::sqrt(2.0 * gravity * radiusMeters);
                const double cellSpacing = radiusMeters * std::sqrt((4.0 * std::numbers::pi) /
                                                                    static_cast<double>(deferredState->columnCount()));
                const core::Vector3Double basinCenter = grid.cellDirections[0U];
                core::Vector3Double eastAxis{};
                core::Vector3Double northAxis{};
                core::computeLocalEastNorthTangents(basinCenter, eastAxis, northAxis);
                const auto directionAlongTangent = [&](const core::Vector3Double& tangentUnit,
                                                       double arcMeters) noexcept {
                    const double angleRadians = arcMeters / radiusMeters;
                    return core::normalizeVector(
                        core::addVectors(core::scaleVector(basinCenter, std::cos(angleRadians)),
                                         core::scaleVector(tangentUnit, std::sin(angleRadians))));
                };
                const auto makeMacroRecord = [&](const core::Vector3Double& centerDirection, double diameterMeters) {
                    const auto dimensions =
                        crustalImpacts::computeVolumeConservingCraterDimensions(diameterMeters, gravity);
                    return crustalImpacts::ImpactCraterRecord{
                        .centerDirectionX = static_cast<float>(centerDirection.coordinateX),
                        .centerDirectionY = static_cast<float>(centerDirection.coordinateY),
                        .centerDirectionZ = static_cast<float>(centerDirection.coordinateZ),
                        .rimRadiusMeters = static_cast<float>(dimensions.rimRadiusMeters),
                        .excavationDepthMeters = static_cast<float>(dimensions.excavationDepthMeters),
                        .rimHeightMeters = static_cast<float>(dimensions.rimHeightMeters),
                        .centralUpliftHeightMeters = static_cast<float>(dimensions.centralUpliftHeightMeters),
                        .burialFillMeters = 0.0F,
                        .degradationFraction = 0.0F,
                        .complexityBlend = static_cast<float>(dimensions.complexityBlend),
                        .impactAngleRadians = static_cast<float>(0.35 * std::numbers::pi),
                        .impactAzimuthRadians = 0.0F,
                        .hostCellIndex = world::voronoiSphere::locateVoronoiCell(grid, centerDirection),
                    };
                };

                // Part 1: deferred compaction + firstNewMacroCraterIndex alignment across resolved basin.
                const core::Vector3Double remoteAntipode = core::scaleVector(basinCenter, -1.0);
                const core::Vector3Double earlyNewDirection = directionAlongTangent(northAxis, 1'800'000.0);
                const core::Vector3Double lateNewDirection =
                    directionAlongTangent(core::scaleVector(northAxis, -1.0), 1'800'000.0);
                static_cast<void>(
                    deferredState->impactCraters.macroCraters.append(makeMacroRecord(basinCenter, 40'000.0)));
                static_cast<void>(
                    deferredState->impactCraters.macroCraters.append(makeMacroRecord(remoteAntipode, 50'000.0)));

                const double stepDurationSeconds = 1.0e6 * chronology::secondsPerJulianYear;
                const double subResolutionMass = speciesCatalog.silicateChondriticDensityKilogramsPerCubicMeter *
                                                 (std::numbers::pi / 6.0) * std::pow(4'000.0, 3);
                const double giantIronMass = speciesCatalog.metallicIronDensityKilogramsPerCubicMeter *
                                             (std::numbers::pi / 6.0) * std::pow(28'000.0, 3);
                const std::array<crustalImpacts::PhysicalBolideImpactEvent, 3U> orderedEvents{
                    crustalImpacts::PhysicalBolideImpactEvent{
                        .impactTimeSeconds = 0.1 * stepDurationSeconds,
                        .impactDirectionUnit = earlyNewDirection,
                        .projectileMassKilograms = subResolutionMass,
                        .projectileDensityKilogramsPerCubicMeter =
                            speciesCatalog.silicateChondriticDensityKilogramsPerCubicMeter,
                        .projectileSpeciesKey = speciesCatalog.silicateChondriticSpeciesKey,
                        .impactSpeedMetersPerSecond = 20'000.0,
                        .impactAngleRadians = 0.35 * std::numbers::pi,
                        .impactAzimuthRadians = 0.0,
                        .kineticEnergyJoules = 0.5 * subResolutionMass * 20'000.0 * 20'000.0,
                    },
                    crustalImpacts::PhysicalBolideImpactEvent{
                        .impactTimeSeconds = 0.5 * stepDurationSeconds,
                        .impactDirectionUnit = basinCenter,
                        .projectileMassKilograms = giantIronMass,
                        .projectileDensityKilogramsPerCubicMeter =
                            speciesCatalog.metallicIronDensityKilogramsPerCubicMeter,
                        .projectileSpeciesKey = speciesCatalog.metallicIronSpeciesKey,
                        .impactSpeedMetersPerSecond = 25'000.0,
                        .impactAngleRadians = 0.42 * std::numbers::pi,
                        .impactAzimuthRadians = 0.0,
                        .kineticEnergyJoules = 0.5 * giantIronMass * 25'000.0 * 25'000.0,
                    },
                    crustalImpacts::PhysicalBolideImpactEvent{
                        .impactTimeSeconds = 0.9 * stepDurationSeconds,
                        .impactDirectionUnit = lateNewDirection,
                        .projectileMassKilograms = subResolutionMass,
                        .projectileDensityKilogramsPerCubicMeter =
                            speciesCatalog.silicateChondriticDensityKilogramsPerCubicMeter,
                        .projectileSpeciesKey = speciesCatalog.silicateChondriticSpeciesKey,
                        .impactSpeedMetersPerSecond = 20'000.0,
                        .impactAngleRadians = 0.35 * std::numbers::pi,
                        .impactAzimuthRadians = 0.0,
                        .kineticEnergyJoules = 0.5 * subResolutionMass * 20'000.0 * 20'000.0,
                    },
                };
                columnImpacts::NewlyCreatedMacroCraters newlyCreated{};
                const auto batchApplied =
                    columnImpacts::applyBolideImpactEventsToCandidate(*deferredState, orderedEvents, &newlyCreated);
                const bool deferredLayoutIntact =
                    batchApplied.has_value() && batchApplied->resolvedBasinCount == 1U &&
                    batchApplied->subResolutionCraterCount == 2U && newlyCreated.firstNewMacroCraterIndex == 2U &&
                    newlyCreated.arrivalTimesSeconds.size() == 2U &&
                    deferredState->impactCraters.macroCraters.size() == 4U &&
                    deferredState->impactCraters.macroCraters[0U].degradationFraction >= 1.0F;
                const time::PhysicalInterval stepInterval{
                    .beginSeconds = time::ExactSeconds{0},
                    .durationSeconds = time::ExactSeconds{static_cast<std::int64_t>(stepDurationSeconds)},
                };
                const auto relaxed = columnImpacts::advectAndRelaxColumnImpactCatalog(
                    *deferredState, stepInterval,
                    columnImpacts::ColumnImpactSurfaceResurfacing{
                        .aeolianCraterDiffusivitySquareMetersPerSecond = 1.0e-6,
                    },
                    &newlyCreated);
                float earlyDegradation = -1.0F;
                float lateDegradation = -1.0F;
                bool obliteratedStillPresent = false;
                for (std::size_t index = 0U; index < deferredState->impactCraters.macroCraters.size(); ++index) {
                    const auto& record = deferredState->impactCraters.macroCraters[index];
                    const core::Vector3Double direction{record.centerDirectionX, record.centerDirectionY,
                                                        record.centerDirectionZ};
                    if (core::computeDotProduct(direction, basinCenter) > 0.9999) {
                        obliteratedStillPresent = true;
                    } else if (core::computeDotProduct(direction, earlyNewDirection) > 0.9999) {
                        earlyDegradation = record.degradationFraction;
                    } else if (core::computeDotProduct(direction, lateNewDirection) > 0.9999) {
                        lateDegradation = record.degradationFraction;
                    }
                }
                requireSimulationCondition(
                    failures,
                    deferredLayoutIntact && relaxed.has_value() && !obliteratedStillPresent &&
                        deferredState->impactCraters.macroCraters.size() == 3U && earlyDegradation > 0.0F &&
                        lateDegradation > 0.0F && earlyDegradation > 3.0F * lateDegradation,
                    "Deferred resolved-basin compaction preserves firstNewMacroCraterIndex alignment through "
                    "advectAndRelaxColumnImpactCatalog");

                // Part 2: oblique grazing resolved basin (theta = 10 deg).
                auto grazingState = planetEvolution::initializePlanetColumns(parameters);
                if (grazingState) {
                    grazingState->parameters.enableBolideBombardment = false;
                    configureColdSolidPlanetColumns(*grazingState, 30'000.0, 7'000.0, 280.0, 100'000.0);
                    const double grazingMass = speciesCatalog.metallicIronDensityKilogramsPerCubicMeter *
                                               (std::numbers::pi / 6.0) * std::pow(55'000.0, 3);
                    const crustalImpacts::PhysicalBolideImpactEvent grazingBasinBolide{
                        .impactTimeSeconds = 1.0e14,
                        .impactDirectionUnit = basinCenter,
                        .projectileMassKilograms = grazingMass,
                        .projectileDensityKilogramsPerCubicMeter =
                            speciesCatalog.metallicIronDensityKilogramsPerCubicMeter,
                        .projectileSpeciesKey = speciesCatalog.metallicIronSpeciesKey,
                        .impactSpeedMetersPerSecond = 25'000.0,
                        .impactAngleRadians = (10.0 / 180.0) * std::numbers::pi,
                        .impactAzimuthRadians = 0.0,
                        .kineticEnergyJoules = 0.5 * grazingMass * 25'000.0 * 25'000.0,
                    };
                    const auto grazingTarget =
                        columnImpacts::sampleColumnImpactTargetProperties(*grazingState, 0U, escapeVelocity);
                    const auto grazingResponse =
                        crustalImpacts::computeBolideImpactResponse(grazingBasinBolide, grazingTarget);
                    const double resolvedBasinDiameter =
                        std::clamp(grazingResponse.rawFinalRimDiameterMeters, 0.0,
                                   crustalImpacts::maximumPlanetaryBasinDiameterRadiusFraction * radiusMeters);
                    const auto resolvedDimensions =
                        crustalImpacts::computeVolumeConservingCraterDimensions(resolvedBasinDiameter, gravity);
                    crustalImpacts::ImpactCraterRecord previewBasin{};
                    previewBasin.centerDirectionX = static_cast<float>(basinCenter.coordinateX);
                    previewBasin.centerDirectionY = static_cast<float>(basinCenter.coordinateY);
                    previewBasin.centerDirectionZ = static_cast<float>(basinCenter.coordinateZ);
                    previewBasin.rimRadiusMeters = static_cast<float>(resolvedDimensions.rimRadiusMeters);
                    previewBasin.excavationDepthMeters = static_cast<float>(resolvedDimensions.excavationDepthMeters);
                    previewBasin.rimHeightMeters = static_cast<float>(resolvedDimensions.rimHeightMeters);
                    previewBasin.centralUpliftHeightMeters =
                        static_cast<float>(resolvedDimensions.centralUpliftHeightMeters);
                    previewBasin.complexityBlend = static_cast<float>(resolvedDimensions.complexityBlend);
                    previewBasin.impactAngleRadians = static_cast<float>(grazingBasinBolide.impactAngleRadians);
                    previewBasin.impactAzimuthRadians = static_cast<float>(grazingBasinBolide.impactAzimuthRadians);
                    const auto preparedGrazingGeometry =
                        crustalImpacts::prepareObliqueCraterGeometry(previewBasin, gravity);

                    // Downrange crater strictly in (R_rim, a); crossrange crater strictly in (b, R_rim).
                    const double downrangeDistanceMeters =
                        0.5 * (preparedGrazingGeometry.rimRadiusMeters + preparedGrazingGeometry.semiMajorAxisMeters);
                    const double crossrangeDistanceMeters =
                        0.5 * (preparedGrazingGeometry.semiMinorAxisMeters + preparedGrazingGeometry.rimRadiusMeters);
                    const core::Vector3Double downrangeBowlDirection =
                        directionAlongTangent(preparedGrazingGeometry.downrangeAxis, downrangeDistanceMeters);
                    const core::Vector3Double crossrangeRimDirection =
                        directionAlongTangent(preparedGrazingGeometry.crossrangeAxis, crossrangeDistanceMeters);
                    static_cast<void>(grazingState->impactCraters.macroCraters.append(
                        makeMacroRecord(downrangeBowlDirection, 40'000.0)));
                    static_cast<void>(grazingState->impactCraters.macroCraters.append(
                        makeMacroRecord(crossrangeRimDirection, 150'000.0)));

                    columnImpacts::ColumnImpactApplicationWorkspace workspace{};
                    columnImpacts::ColumnImpactStepSummary grazingSummary{};
                    const auto grazingApplied = columnImpacts::applyBolideImpactToColumns(
                        *grazingState, grazingBasinBolide, speciesCatalog, escapeVelocity, cellSpacing, workspace,
                        grazingSummary);
                    bool foundDownrangeBowlSurvivor = false;
                    bool foundBuriedCrossrangeRimCrater = false;
                    for (std::size_t index = 0U; index < grazingState->impactCraters.macroCraters.size(); ++index) {
                        const auto& record = grazingState->impactCraters.macroCraters[index];
                        const core::Vector3Double direction{record.centerDirectionX, record.centerDirectionY,
                                                            record.centerDirectionZ};
                        if (core::computeDotProduct(direction, downrangeBowlDirection) > 0.9999) {
                            foundDownrangeBowlSurvivor = true;
                        } else if (core::computeDotProduct(direction, crossrangeRimDirection) > 0.9999) {
                            foundBuriedCrossrangeRimCrater =
                                (record.burialFillMeters > 0.0F && record.degradationFraction > 0.0F &&
                                 record.degradationFraction < 1.0F);
                        }
                    }
                    requireSimulationCondition(
                        failures,
                        preparedGrazingGeometry.isElliptical &&
                            downrangeDistanceMeters > preparedGrazingGeometry.rimRadiusMeters &&
                            downrangeDistanceMeters < preparedGrazingGeometry.semiMajorAxisMeters &&
                            crossrangeDistanceMeters > preparedGrazingGeometry.semiMinorAxisMeters &&
                            crossrangeDistanceMeters < preparedGrazingGeometry.rimRadiusMeters &&
                            grazingApplied.has_value() && grazingSummary.resolvedBasinCount == 1U &&
                            !foundDownrangeBowlSurvivor && foundBuriedCrossrangeRimCrater,
                        "Oblique grazing (10 deg) resolved basin erases downrange bowl (R_rim < r < a) and buries "
                        "crossrange rim (b < r < R_rim)");
                }
            }
        }

        // 6d. Direct vs region-hoisted evaluator parity with synchronized divergent per-band fluences & history tracks.
        {
            planetColumns::PlanetParameters parameters{};
            parameters.seed = 42U;
            parameters.subdivisionLevel = 3U;
            parameters.mixingAmplitude = 0.0;
            parameters.uniformInsolationControl = true;
            parameters.enableAtmosphere = false;
            auto parityState = planetEvolution::initializePlanetColumns(parameters);
            requireSimulationCondition(failures, parityState.has_value(),
                                       "L3 planet initializes for divergent per-band hoisted parity check");
            if (parityState) {
                configureColdSolidPlanetColumns(*parityState, 20'000.0, 7'000.0, 280.0, 100'000.0);
                const auto& grid = *parityState->grid;
                const double radiusMeters = parityState->parameters.referenceRadiusMeters;
                auto& catalog = parityState->impactCraters;
                catalog.bombardmentSeed = 0x517CC1B727220A95ULL;
                catalog.referenceGravityMetersPerSecondSquared =
                    parityState->parameters.surfaceGravityMetersPerSecondSquared;
                for (std::uint32_t cellIndex = 0U; cellIndex < grid.totalCellCount; ++cellIndex) {
                    const float cellScale = 0.80F + 0.08F * static_cast<float>(cellIndex % 5U);
                    const float scalarReference = 0.005F * cellScale;
                    catalog.cellImpactFluencePerSquareKilometer[cellIndex] = scalarReference;
                    catalog.cellMesoscaleBandReferenceFluencePerSquareKilometer[cellIndex] = scalarReference;
                    catalog.cellImpactBurialDepthMeters[cellIndex] = 12.0F;
                    catalog.cellImpactDegradation[cellIndex] = 0.20F;
                    crustalImpacts::appendCellImpactHistoryKnot(catalog.cellImpactHistoryTracks[cellIndex], 0.0, 0.0,
                                                                0.0);
                    crustalImpacts::appendCellImpactHistoryKnot(catalog.cellImpactHistoryTracks[cellIndex],
                                                                0.5 * scalarReference, 4.0, 0.08);
                    crustalImpacts::appendCellImpactHistoryKnot(catalog.cellImpactHistoryTracks[cellIndex],
                                                                scalarReference, 12.0, 0.22);

                    const std::array<float, crustalImpacts::mesoscaleBandCount> divergentBandFluences{
                        0.020F * cellScale, 0.011F * cellScale, 0.004F * cellScale, 0.0012F * cellScale, 0.0F,
                    };
                    const std::array<double, crustalImpacts::mesoscaleBandCount> bandOpticalMultipliers{
                        0.06, 0.15, 0.45, 1.40, 2.50,
                    };
                    catalog.cellMesoscaleBandFluencePerSquareKilometer[cellIndex] = divergentBandFluences;
                    for (std::uint32_t bandIndex = 0U; bandIndex < crustalImpacts::mesoscaleBandCount; ++bandIndex) {
                        auto& bandTrack = catalog.cellMesoscaleBandHistoryTracks[cellIndex][bandIndex];
                        const double finalBandFluence = static_cast<double>(divergentBandFluences[bandIndex]);
                        crustalImpacts::appendCellImpactHistoryKnot(bandTrack, 0.0, 0.0, 0.0);
                        crustalImpacts::appendCellImpactHistoryKnot(bandTrack, 0.5 * finalBandFluence, 4.0,
                                                                    0.4 * bandOpticalMultipliers[bandIndex]);
                        crustalImpacts::appendCellImpactHistoryKnot(bandTrack, finalBandFluence, 12.0,
                                                                    bandOpticalMultipliers[bandIndex]);
                    }
                }
                const auto spatialIndex = crustalImpacts::buildImpactCraterSpatialIndex(grid, radiusMeters, catalog);
                const std::uint32_t firstNeighbor = grid.cellNeighborIndices[0U][0U];
                const std::array<core::Vector3Double, 2U> patchCenters{
                    grid.cellDirections[0U],
                    core::normalizeVector(
                        core::addVectors(grid.cellDirections[0U], grid.cellDirections[firstNeighbor])),
                };
                double maximumElevationError = 0.0;
                double maximumOpticalError = 0.0;
                double maximumSignal = 0.0;
                bool bothRegionsHoisted = true;
                for (const auto& centerUnit : patchCenters) {
                    constexpr double halfWidthMeters = 12'000.0;
                    core::Vector3Double eastAxis{};
                    core::Vector3Double northAxis{};
                    core::computeLocalEastNorthTangents(centerUnit, eastAxis, northAxis);
                    const auto pointAt = [&](double eastMeters, double northMeters) noexcept {
                        return core::normalizeVector(core::addVectors(
                            centerUnit, core::addVectors(core::scaleVector(eastAxis, eastMeters / radiusMeters),
                                                         core::scaleVector(northAxis, northMeters / radiusMeters))));
                    };
                    const std::array<core::Vector3Double, 4U> corners{
                        pointAt(-halfWidthMeters, -halfWidthMeters),
                        pointAt(halfWidthMeters, -halfWidthMeters),
                        pointAt(-halfWidthMeters, halfWidthMeters),
                        pointAt(halfWidthMeters, halfWidthMeters),
                    };
                    const std::uint32_t centerCell = world::voronoiSphere::locateVoronoiCell(grid, centerUnit);
                    crustalImpacts::RegionalImpactCraterSet regionSet{};
                    crustalImpacts::prepareRegionalImpactCraterSet(grid, catalog, spatialIndex, centerUnit,
                                                                   std::sqrt(2.0) * halfWidthMeters * 1.02, corners,
                                                                   centerCell, regionSet);
                    if (!regionSet.valid || regionSet.hoistedEndBandIndex == 0U) {
                        bothRegionsHoisted = false;
                    }
                    for (int southIndex = -4; southIndex <= 4; ++southIndex) {
                        for (int eastIndex = -4; eastIndex <= 4; ++eastIndex) {
                            const core::Vector3Double probeDirection =
                                pointAt(0.25 * static_cast<double>(eastIndex) * halfWidthMeters,
                                        0.25 * static_cast<double>(southIndex) * halfWidthMeters);
                            const auto location = world::voronoiSphere::locateDelaunayBarycentric(grid, probeDirection);
                            const auto referenceSample = crustalImpacts::evaluateImpactCraterCatalogAtDirection(
                                grid, catalog, spatialIndex, probeDirection, location.nearestCellIndex, false, false,
                                &location.vertexCellIndices, &location.barycentricWeights);
                            const auto hoistedSample = crustalImpacts::evaluateRegionalImpactCraterSetAtDirection(
                                grid, catalog, spatialIndex, regionSet, probeDirection, location.nearestCellIndex,
                                &location.vertexCellIndices, &location.barycentricWeights,
                                crustalImpacts::mesoscaleBandCount, true, false, false);
                            maximumSignal = std::max(maximumSignal, std::abs(referenceSample.elevationDeltaMeters));
                            maximumElevationError =
                                std::max(maximumElevationError, std::abs(hoistedSample.elevationDeltaMeters -
                                                                         referenceSample.elevationDeltaMeters));
                            maximumOpticalError = std::max(
                                maximumOpticalError,
                                std::max({
                                    std::abs(hoistedSample.excavationDepthMeters -
                                             referenceSample.excavationDepthMeters),
                                    std::abs(hoistedSample.exposedOpticalExcavationDepthMeters -
                                             referenceSample.exposedOpticalExcavationDepthMeters),
                                    std::abs(hoistedSample.wallTalusFraction - referenceSample.wallTalusFraction),
                                    std::abs(hoistedSample.ejectaThicknessMeters -
                                             referenceSample.ejectaThicknessMeters),
                                    std::abs(hoistedSample.excavatedEjectaStrataDepthMeters -
                                             referenceSample.excavatedEjectaStrataDepthMeters),
                                    std::abs(hoistedSample.ejectaRayIntensity - referenceSample.ejectaRayIntensity),
                                    std::abs(hoistedSample.boulderCoverage - referenceSample.boulderCoverage),
                                    std::abs(hoistedSample.brecciaDamageBoost - referenceSample.brecciaDamageBoost),
                                    std::abs(hoistedSample.regolithRoughnessVariation -
                                             referenceSample.regolithRoughnessVariation),
                                }));
                        }
                    }
                }
                requireSimulationCondition(
                    failures, bothRegionsHoisted && maximumSignal > 0.0,
                    "Divergent per-band hoisted regions are active with non-zero crater elevation signal");
                requireSimulationNear(failures, "Divergent per-band direct vs region-hoisted elevation parity",
                                      maximumElevationError, 0.0, 1.0e-12, "m");
                requireSimulationNear(failures, "Divergent per-band direct vs region-hoisted optical parity",
                                      maximumOpticalError, 0.0, 1.0e-12, "optical");
            }
        }

        // 6e. 1T == 4T bitwise parity for fast-advected L6 macro craters AND 3-point Dunavant quadratic exactness.
        {
            planetColumns::PlanetParameters parameters{};
            parameters.seed = 42U;
            parameters.subdivisionLevel = 6U;
            parameters.mixingAmplitude = 0.0;
            parameters.uniformInsolationControl = true;
            parameters.enableAtmosphere = false;
            parameters.enableBolideBombardment = false;
            auto singleThreadState = planetEvolution::initializePlanetColumns(parameters);
            requireSimulationCondition(failures, singleThreadState.has_value(),
                                       "L6 planet initializes for 1T==4T macro-crater advection parity");
            if (singleThreadState) {
                configureColdSolidPlanetColumns(*singleThreadState, 20'000.0, 7'000.0, 280.0, 100'000.0);
                const auto& grid = *singleThreadState->grid;
                const double radiusMeters = singleThreadState->parameters.referenceRadiusMeters;
                const double gravity = singleThreadState->parameters.surfaceGravityMetersPerSecondSquared;
                constexpr double targetArcMeters = 1'800'000.0;
                const double durationSeconds = 10.0e6 * chronology::secondsPerJulianYear;
                const double angularSpeedRadiansPerSecond = (targetArcMeters / radiusMeters) / durationSeconds;
                for (std::uint32_t cellIndex = 0U; cellIndex < grid.totalCellCount; ++cellIndex) {
                    const auto& direction = grid.cellDirections[cellIndex];
                    const core::Vector3Double omegaCrossDirection{
                        angularSpeedRadiansPerSecond * direction.coordinateZ,
                        0.0,
                        -angularSpeedRadiansPerSecond * direction.coordinateX,
                    };
                    const core::Vector3Double tangentVelocity = core::scaleVector(omegaCrossDirection, radiusMeters);
                    singleThreadState->plateVelocityEastMetersPerSecond[cellIndex] =
                        core::computeDotProduct(tangentVelocity, grid.cellEastTangents[cellIndex]);
                    singleThreadState->plateVelocityNorthMetersPerSecond[cellIndex] =
                        core::computeDotProduct(tangentVelocity, grid.cellNorthTangents[cellIndex]);
                }
                const auto dimensions = crustalImpacts::computeVolumeConservingCraterDimensions(60'000.0, gravity);
                constexpr std::uint32_t parallelCraterCount = 600U;
                const std::uint32_t cellStride = std::max<std::uint32_t>(1U, grid.totalCellCount / parallelCraterCount);
                for (std::uint32_t slot = 0U; slot < parallelCraterCount; ++slot) {
                    const std::uint32_t hostCell = (slot * cellStride) % grid.totalCellCount;
                    const auto& initialDirection = grid.cellDirections[hostCell];
                    static_cast<void>(
                        singleThreadState->impactCraters.macroCraters.append(crustalImpacts::ImpactCraterRecord{
                            .centerDirectionX = static_cast<float>(initialDirection.coordinateX),
                            .centerDirectionY = static_cast<float>(initialDirection.coordinateY),
                            .centerDirectionZ = static_cast<float>(initialDirection.coordinateZ),
                            .rimRadiusMeters = static_cast<float>(dimensions.rimRadiusMeters),
                            .excavationDepthMeters = static_cast<float>(dimensions.excavationDepthMeters),
                            .rimHeightMeters = static_cast<float>(dimensions.rimHeightMeters),
                            .centralUpliftHeightMeters = static_cast<float>(dimensions.centralUpliftHeightMeters),
                            .burialFillMeters = 0.0F,
                            .degradationFraction = 0.0F,
                            .complexityBlend = static_cast<float>(dimensions.complexityBlend),
                            .impactAngleRadians = static_cast<float>(0.35 * std::numbers::pi),
                            .impactAzimuthRadians = static_cast<float>(0.01 * static_cast<double>(slot)),
                            .hostCellIndex = hostCell,
                        }));
                }
                auto fourThreadState = *singleThreadState;
                const time::PhysicalInterval advectionInterval{
                    .beginSeconds = time::ExactSeconds{0},
                    .durationSeconds = time::ExactSeconds{static_cast<std::int64_t>(durationSeconds)},
                };
                core::WorkQueue fourThreadQueue(4U);
                const auto singleThreadResult =
                    columnImpacts::advectAndRelaxColumnImpactCatalog(*singleThreadState, advectionInterval);
                const auto fourThreadResult = columnImpacts::advectAndRelaxColumnImpactCatalog(
                    fourThreadState, advectionInterval, columnImpacts::ColumnImpactSurfaceResurfacing{}, nullptr, {},
                    &fourThreadQueue);
                bool macroRecordsBitwiseEqual =
                    singleThreadResult.has_value() && fourThreadResult.has_value() &&
                    singleThreadState->impactCraters.macroCraters.size() == parallelCraterCount &&
                    fourThreadState.impactCraters.macroCraters.size() == parallelCraterCount;
                for (std::size_t index = 0U; macroRecordsBitwiseEqual && index < parallelCraterCount; ++index) {
                    const auto& leftRecord = singleThreadState->impactCraters.macroCraters[index];
                    const auto& rightRecord = fourThreadState.impactCraters.macroCraters[index];
                    if (std::memcmp(&leftRecord, &rightRecord, sizeof(crustalImpacts::ImpactCraterRecord)) != 0) {
                        macroRecordsBitwiseEqual = false;
                    }
                }
                requireSimulationCondition(
                    failures, macroRecordsBitwiseEqual,
                    "L6 fast-advected 600-crater catalog achieves exact 1T == 4T bitwise parity");

                // 3-point degree-2 Dunavant/Hammer-Stroud triangle quadrature exactness on Voronoi fan polygon.
                const auto evaluateQuadraticField = [](double coordinateX, double coordinateY) noexcept -> double {
                    return 1.7 - 0.9 * coordinateX + 2.3 * coordinateY + 3.1 * coordinateX * coordinateX -
                           1.4 * coordinateX * coordinateY + 2.7 * coordinateY * coordinateY;
                };
                const auto& centerDirection = grid.cellDirections[0U];
                const auto& eastAxis = grid.cellEastTangents[0U];
                const auto& northAxis = grid.cellNorthTangents[0U];
                const std::uint8_t cornerCount = std::min<std::uint8_t>(grid.cellPolygonVertexCounts[0U], 6U);
                const auto& corners = grid.cellPolygonCornerDirections[0U];
                constexpr double majorBarycentricWeight = 2.0 / 3.0;
                constexpr double minorBarycentricWeight = 1.0 / 6.0;
                double dunavantIntegral = 0.0;
                double analyticalIntegral = 0.0;
                double totalPolygonArea = 0.0;
                for (std::uint8_t slot = 0U; slot < cornerCount; ++slot) {
                    const auto& firstCorner = corners[slot];
                    const auto& secondCorner = corners[(slot + 1U) % cornerCount];
                    const core::Vector3Double firstEdge = core::subtractVectors(firstCorner, centerDirection);
                    const core::Vector3Double secondEdge = core::subtractVectors(secondCorner, centerDirection);
                    const double firstCoordinateX =
                        core::computeDotProduct(firstEdge, eastAxis) * radiusMeters * 1.0e-5;
                    const double firstCoordinateY =
                        core::computeDotProduct(firstEdge, northAxis) * radiusMeters * 1.0e-5;
                    const double secondCoordinateX =
                        core::computeDotProduct(secondEdge, eastAxis) * radiusMeters * 1.0e-5;
                    const double secondCoordinateY =
                        core::computeDotProduct(secondEdge, northAxis) * radiusMeters * 1.0e-5;
                    const double triangleArea =
                        0.5 * std::abs(firstCoordinateX * secondCoordinateY - firstCoordinateY * secondCoordinateX);
                    totalPolygonArea += triangleArea;
                    const double sampleWeight = triangleArea / 3.0;
                    const double sampleZeroCoordinateX =
                        minorBarycentricWeight * (firstCoordinateX + secondCoordinateX);
                    const double sampleZeroCoordinateY =
                        minorBarycentricWeight * (firstCoordinateY + secondCoordinateY);
                    const double sampleOneCoordinateX =
                        majorBarycentricWeight * firstCoordinateX + minorBarycentricWeight * secondCoordinateX;
                    const double sampleOneCoordinateY =
                        majorBarycentricWeight * firstCoordinateY + minorBarycentricWeight * secondCoordinateY;
                    const double sampleTwoCoordinateX =
                        minorBarycentricWeight * firstCoordinateX + majorBarycentricWeight * secondCoordinateX;
                    const double sampleTwoCoordinateY =
                        minorBarycentricWeight * firstCoordinateY + majorBarycentricWeight * secondCoordinateY;
                    dunavantIntegral +=
                        sampleWeight * (evaluateQuadraticField(sampleZeroCoordinateX, sampleZeroCoordinateY) +
                                        evaluateQuadraticField(sampleOneCoordinateX, sampleOneCoordinateY) +
                                        evaluateQuadraticField(sampleTwoCoordinateX, sampleTwoCoordinateY));
                    const double meanCoordinateX = (firstCoordinateX + secondCoordinateX) / 3.0;
                    const double meanCoordinateY = (firstCoordinateY + secondCoordinateY) / 3.0;
                    const double integralCoordinateXSquared =
                        (triangleArea / 6.0) *
                        (firstCoordinateX * firstCoordinateX + secondCoordinateX * secondCoordinateX +
                         firstCoordinateX * secondCoordinateX);
                    const double integralCoordinateYSquared =
                        (triangleArea / 6.0) *
                        (firstCoordinateY * firstCoordinateY + secondCoordinateY * secondCoordinateY +
                         firstCoordinateY * secondCoordinateY);
                    const double integralCoordinateProduct =
                        (triangleArea / 12.0) *
                        (2.0 * (firstCoordinateX * firstCoordinateY + secondCoordinateX * secondCoordinateY) +
                         firstCoordinateX * secondCoordinateY + secondCoordinateX * firstCoordinateY);
                    analyticalIntegral += 1.7 * triangleArea - 0.9 * triangleArea * meanCoordinateX +
                                          2.3 * triangleArea * meanCoordinateY + 3.1 * integralCoordinateXSquared -
                                          1.4 * integralCoordinateProduct + 2.7 * integralCoordinateYSquared;
                }
                requireSimulationCondition(failures, totalPolygonArea > 0.0,
                                           "Voronoi fan polygon has strictly positive tangent area");
                requireSimulationNear(
                    failures, "3-point Dunavant triangle quadrature integrates general quadratic fields exactly",
                    dunavantIntegral, analyticalIntegral, 1.0e-13 * std::max(std::abs(analyticalIntegral), 1.0), "");
            }
        }

        // 6f. Heavy atmospheric blowoff where erosion.mechanicalEscapeWorkJoules > response.shockThermalEnergyJoules.
        {
            planetColumns::PlanetParameters parameters{};
            parameters.seed = 42U;
            parameters.subdivisionLevel = 2U;
            parameters.mixingAmplitude = 0.0;
            parameters.uniformInsolationControl = true;
            parameters.enableAtmosphere = true;
            parameters.enableBolideBombardment = false;
            auto blowoffBasePlanet = planetEvolution::initializePlanetColumns(parameters);
            requireSimulationCondition(failures, blowoffBasePlanet.has_value(),
                                       "L2 planet initializes for heavy atmospheric blowoff partition test");
            if (blowoffBasePlanet) {
                configureColdSolidPlanetColumns(*blowoffBasePlanet, 20'000.0, 7'000.0, 288.0, 80'000.0);
                const double radiusMeters = blowoffBasePlanet->parameters.referenceRadiusMeters;
                const double gravity = blowoffBasePlanet->parameters.surfaceGravityMetersPerSecondSquared;
                const double escapeVelocity = std::sqrt(2.0 * gravity * radiusMeters);
                const double surfaceArea = 4.0 * std::numbers::pi * radiusMeters * radiusMeters;
                const double cellSpacing =
                    radiusMeters *
                    std::sqrt((4.0 * std::numbers::pi) / static_cast<double>(blowoffBasePlanet->columnCount()));
                const double tenBarNitrogenMass = (10.0 * 101'325.0 * surfaceArea) / gravity;
                blowoffBasePlanet->atmosphere.atmosphericWaterVaporMassKilograms = 0.0;
                blowoffBasePlanet->atmosphere.atmosphericCarbonDioxideMassKilograms = 0.0;
                blowoffBasePlanet->atmosphere.atmosphericNitrogenMassKilograms = tenBarNitrogenMass;
                blowoffBasePlanet->atmosphere.atmosphericSilicateVaporMassKilograms = 0.0;
                blowoffBasePlanet->atmosphere.condensedSurfaceWaterMassKilograms = 0.0;
                blowoffBasePlanet->atmosphere.crustCarbonateCarbonDioxideMassKilograms = 0.0;
                blowoffBasePlanet->atmosphere.mantleWaterMassKilograms = 0.0;
                blowoffBasePlanet->atmosphere.mantleCarbonDioxideMassKilograms = 0.0;
                blowoffBasePlanet->atmosphere.mantleNitrogenMassKilograms = 0.0;
                blowoffBasePlanet->atmosphere.volatileAndAtmosphereInternalEnergyJoules =
                    tenBarNitrogenMass * columnAtmosphere::nitrogenGasSpecificHeatJoulesPerKilogramKelvin * 288.0;
                columnAtmosphere::refreshDerivedAtmosphereState(blowoffBasePlanet->atmosphere, gravity, surfaceArea,
                                                                288.0);

                const double ironProjectileVolume = (std::numbers::pi / 6.0) * std::pow(10'000.0, 3);
                const double ironProjectileMass =
                    speciesCatalog.metallicIronDensityKilogramsPerCubicMeter * ironProjectileVolume;
                const double nominalKineticEnergyJoules = 0.5 * ironProjectileMass * 25'000.0 * 25'000.0;
                crustalImpacts::PhysicalBolideImpactEvent blowoffBolide{
                    .impactTimeSeconds = 100.0,
                    .impactDirectionUnit = blowoffBasePlanet->grid->cellDirections[0U],
                    .projectileMassKilograms = ironProjectileMass,
                    .projectileDensityKilogramsPerCubicMeter = speciesCatalog.metallicIronDensityKilogramsPerCubicMeter,
                    .projectileSpeciesKey = speciesCatalog.metallicIronSpeciesKey,
                    .impactSpeedMetersPerSecond = 25'000.0,
                    .impactAngleRadians = (15.0 / 180.0) * std::numbers::pi,
                    .impactAzimuthRadians = 0.0,
                    .kineticEnergyJoules = 0.05 * nominalKineticEnergyJoules,
                };
                const auto blowoffTarget =
                    columnImpacts::sampleColumnImpactTargetProperties(*blowoffBasePlanet, 0U, escapeVelocity);
                const auto rawBlowoffResponse =
                    crustalImpacts::computeBolideImpactResponse(blowoffBolide, blowoffTarget);
                auto blowoffState = *blowoffBasePlanet;
                columnImpacts::ColumnImpactApplicationWorkspace workspace{};
                columnImpacts::ColumnImpactStepSummary blowoffSummary{};
                const auto blowoffApplied =
                    columnImpacts::applyBolideImpactToColumns(blowoffState, blowoffBolide, speciesCatalog,
                                                              escapeVelocity, cellSpacing, workspace, blowoffSummary);
                if (blowoffApplied) {
                    commitSummaryLedgers(blowoffState, blowoffSummary);
                }
                const auto blowoffVerified = planetColumns::verifyPlanetColumnStep(*blowoffBasePlanet, blowoffState);
                const double summedPartitionEnergy =
                    blowoffSummary.atmosphericHeatingEnergyJoules + blowoffSummary.shockThermalEnergyJoules +
                    blowoffSummary.seismicRadiatedEnergyJoules + blowoffSummary.ejectaAndExcavationEnergyJoules +
                    blowoffSummary.escapedEjectaKineticEnergyJoules +
                    blowoffSummary.atmosphericEscapeKineticEnergyJoules;
                requireSimulationCondition(
                    failures,
                    blowoffApplied.has_value() && blowoffVerified.has_value() &&
                        blowoffSummary.atmosphericEscapeKineticEnergyJoules >
                            rawBlowoffResponse.shockThermalEnergyJoules &&
                        blowoffSummary.shockThermalEnergyJoules >= 0.0 &&
                        blowoffSummary.seismicRadiatedEnergyJoules >= 0.0 &&
                        blowoffSummary.ejectaAndExcavationEnergyJoules >= 0.0,
                    "Heavy atmospheric blowoff (mechanical escape work > shock thermal energy) keeps net shock, "
                    "seismic, and ejecta terms non-negative with exact PlanetColumns conservation");
                requireSimulationNear(failures, "Heavy atmospheric blowoff 6-term KE partition closes identically",
                                      summedPartitionEnergy, blowoffSummary.deliveredKineticEnergyJoules,
                                      1.0e-12 * std::max(blowoffSummary.deliveredKineticEnergyJoules, 1.0), "J");
            }
        }
    }
}

struct MeasuredMicroCraterPit {
    bool located = false;
    core::Vector3Double refinedCenter{};
    double aspectRatio = 0.0;
};

template <typename Evaluator>
[[nodiscard]] MeasuredMicroCraterPit locateAndMeasureCleanMicroCraterAspectRatio(
    const core::Vector3Double& anchorDirection, double planetRadiusMeters, Evaluator&& evaluateRegolith) {
    core::Vector3Double eastTangent{};
    core::Vector3Double northTangent{};
    core::computeLocalEastNorthTangents(anchorDirection, eastTangent, northTangent);

    for (int cellOffsetY = 0; cellOffsetY < 16; ++cellOffsetY) {
        for (int cellOffsetX = 0; cellOffsetX < 16; ++cellOffsetX) {
            const double baseEastMeters = static_cast<double>(cellOffsetX) * 67.0;
            const double baseNorthMeters = static_cast<double>(cellOffsetY) * 67.0;
            double localDeepest = 0.0;
            core::Vector3Double localBestDirection = anchorDirection;
            for (int sampleStepY = 0; sampleStepY < 12; ++sampleStepY) {
                for (int sampleStepX = 0; sampleStepX < 12; ++sampleStepX) {
                    const double eastMeters = baseEastMeters + static_cast<double>(sampleStepX) * 5.0;
                    const double northMeters = baseNorthMeters + static_cast<double>(sampleStepY) * 5.0;
                    const core::Vector3Double probe = core::normalizeVector(core::addVectors(
                        anchorDirection,
                        core::addVectors(core::scaleVector(eastTangent, eastMeters / planetRadiusMeters),
                                         core::scaleVector(northTangent, northMeters / planetRadiusMeters))));
                    const auto evaluation = evaluateRegolith(probe, false);
                    if (evaluation.elevationDeltaMeters < localDeepest && evaluation.boulderCoverage == 0.0) {
                        localDeepest = evaluation.elevationDeltaMeters;
                        localBestDirection = probe;
                    }
                }
            }
            if (!(localDeepest < -2.0)) {
                continue;
            }

            core::Vector3Double refinedCenter = localBestDirection;
            double refinedDepth = localDeepest;
            for (double stepMeters : {1.5, 0.35, 0.08, 0.02}) {
                bool improved = true;
                while (improved) {
                    improved = false;
                    for (int stepOffsetY = -1; stepOffsetY <= 1; ++stepOffsetY) {
                        for (int stepOffsetX = -1; stepOffsetX <= 1; ++stepOffsetX) {
                            if (stepOffsetX == 0 && stepOffsetY == 0) {
                                continue;
                            }
                            const core::Vector3Double candidate = core::normalizeVector(core::addVectors(
                                refinedCenter,
                                core::addVectors(
                                    core::scaleVector(eastTangent, static_cast<double>(stepOffsetX) * stepMeters /
                                                                       planetRadiusMeters),
                                    core::scaleVector(northTangent, static_cast<double>(stepOffsetY) * stepMeters /
                                                                        planetRadiusMeters))));
                            const auto evaluation = evaluateRegolith(candidate, false);
                            if (evaluation.elevationDeltaMeters < refinedDepth && evaluation.boulderCoverage == 0.0) {
                                refinedDepth = evaluation.elevationDeltaMeters;
                                refinedCenter = candidate;
                                improved = true;
                            }
                        }
                    }
                }
            }

            const double halfDepthThreshold = 0.5 * refinedDepth;
            double minimumRadiusMeters = 1.0e9;
            double maximumRadiusMeters = 0.0;
            bool strictlyMonotonicProfile = true;
            core::Vector3Double pitEast{};
            core::Vector3Double pitNorth{};
            core::computeLocalEastNorthTangents(refinedCenter, pitEast, pitNorth);
            for (int rayIndex = 0; rayIndex < 8; ++rayIndex) {
                const double angle = static_cast<double>(rayIndex) * (0.25 * std::numbers::pi);
                const core::Vector3Double rayAxis = core::addVectors(core::scaleVector(pitEast, std::cos(angle)),
                                                                     core::scaleVector(pitNorth, std::sin(angle)));
                double previousElevation = refinedDepth;
                bool crossedZero = false;
                for (int radialStep = 1; radialStep <= 16; ++radialStep) {
                    const double radialMeters = static_cast<double>(radialStep) * 0.75;
                    const core::Vector3Double sampleDirection = core::normalizeVector(
                        core::addVectors(refinedCenter, core::scaleVector(rayAxis, radialMeters / planetRadiusMeters)));
                    const auto evaluation = evaluateRegolith(sampleDirection, false);
                    if (evaluation.boulderCoverage > 0.0) {
                        strictlyMonotonicProfile = false;
                        break;
                    }
                    if (!crossedZero) {
                        if (evaluation.elevationDeltaMeters < previousElevation - 1.0e-3) {
                            strictlyMonotonicProfile = false;
                            break;
                        }
                        if (evaluation.elevationDeltaMeters >= 0.0) {
                            crossedZero = true;
                        }
                    }
                    previousElevation = evaluation.elevationDeltaMeters;
                }
                if (!strictlyMonotonicProfile) {
                    break;
                }
                double lowerMeters = 0.0;
                double upperMeters = 20.0;
                for (int bisection = 0; bisection < 24; ++bisection) {
                    const double midpointMeters = 0.5 * (lowerMeters + upperMeters);
                    const core::Vector3Double sampleDirection = core::normalizeVector(core::addVectors(
                        refinedCenter, core::scaleVector(rayAxis, midpointMeters / planetRadiusMeters)));
                    const auto evaluation = evaluateRegolith(sampleDirection, true);
                    if (evaluation.elevationDeltaMeters < halfDepthThreshold) {
                        lowerMeters = midpointMeters;
                    } else {
                        upperMeters = midpointMeters;
                    }
                }
                const double contourRadiusMeters = 0.5 * (lowerMeters + upperMeters);
                minimumRadiusMeters = std::min(minimumRadiusMeters, contourRadiusMeters);
                maximumRadiusMeters = std::max(maximumRadiusMeters, contourRadiusMeters);
            }

            if (strictlyMonotonicProfile && minimumRadiusMeters > 2.0) {
                return MeasuredMicroCraterPit{
                    .located = true,
                    .refinedCenter = refinedCenter,
                    .aspectRatio = maximumRadiusMeters / minimumRadiusMeters,
                };
            }
        }
    }
    return MeasuredMicroCraterPit{};
}

void checkGardenedRegolithCubeSphereCornerIsotropy(int& failures) {
    // Verify equal-angle cube-sphere micro-craters remain strictly circular (aspect ratio <= 1.015 instead of the
    // legacy sqrt(2) = 1.414 edge stretch and sqrt(3) = 1.732 corner skew) and are C^0 continuous across cell edges.
    constexpr double planetRadiusMeters = 6.371e6;
    constexpr std::uint64_t generationSeed = 0x5EED420000001234ULL;
    const double faceArcLengthMeters = 0.5 * std::numbers::pi * planetRadiusMeters;
    const std::uint32_t broadResolution =
        std::max<std::uint32_t>(64U, static_cast<std::uint32_t>(std::lround(faceArcLengthMeters / 67.0)));
    const double broadCellWidthMeters = faceArcLengthMeters / static_cast<double>(broadResolution);
    const std::uint32_t fineResolution =
        std::max<std::uint32_t>(64U, static_cast<std::uint32_t>(std::lround(faceArcLengthMeters / 29.0)));
    const double fineCellWidthMeters = faceArcLengthMeters / static_cast<double>(fineResolution);

    const auto evaluateMicroFeatures = [&](const core::Vector3Double& direction, bool elevationOnly) {
        const auto faceCoordinate = crustalImpacts::projectUnitDirectionToCubeSphereFace(direction);
        crustalImpacts::GardenedRegolithEvaluation evaluation{};
        crustalImpacts::detail::accumulateGardenedRegolithMicroFeatures(
            faceCoordinate, planetRadiusMeters, generationSeed, broadResolution, broadCellWidthMeters, fineResolution,
            fineCellWidthMeters, elevationOnly, evaluation);
        return evaluation;
    };

    const auto verifyCircularityAtAnchor = [&](const char* siteName, const core::Vector3Double& anchorDirection) {
        const MeasuredMicroCraterPit pit =
            locateAndMeasureCleanMicroCraterAspectRatio(anchorDirection, planetRadiusMeters, evaluateMicroFeatures);
        const std::string locateLabel =
            std::string("Located clean broad micro-crater pit for circularity test at ") + siteName;
        requireSimulationCondition(failures, pit.located, locateLabel.c_str());
        if (!pit.located) {
            return;
        }
        const auto centerFace = crustalImpacts::projectUnitDirectionToCubeSphereFace(pit.refinedCenter);
        const auto centerTile = crustalImpacts::quantizeCubeSphereFaceCoordinate(centerFace, broadResolution);
        const double inverseResolution = 1.0 / static_cast<double>(broadResolution);
        constexpr double boundaryEpsilonCells = 1.0e-8;
        double maximumBoundaryStepMeters = 0.0;
        for (double edgeFraction : {0.0, 1.0}) {
            for (int sampleStep = 0; sampleStep <= 8; ++sampleStep) {
                const double alongFraction = (static_cast<double>(sampleStep) + 0.5) / 9.0;
                const double uInside =
                    -1.0 + 2.0 *
                               (static_cast<double>(centerTile.tileX) + edgeFraction +
                                (edgeFraction == 0.0 ? boundaryEpsilonCells : -boundaryEpsilonCells)) *
                               inverseResolution;
                const double uOutside =
                    -1.0 + 2.0 *
                               (static_cast<double>(centerTile.tileX) + edgeFraction +
                                (edgeFraction == 0.0 ? -boundaryEpsilonCells : boundaryEpsilonCells)) *
                               inverseResolution;
                const double vAlong =
                    -1.0 + 2.0 * (static_cast<double>(centerTile.tileY) + alongFraction) * inverseResolution;
                const auto firstInside = evaluateMicroFeatures(
                    crustalImpacts::cubeSphereCoordinateToUnitDirection(centerTile.faceIndex, uInside, vAlong), true);
                const auto firstOutside = evaluateMicroFeatures(
                    crustalImpacts::cubeSphereCoordinateToUnitDirection(centerTile.faceIndex, uOutside, vAlong), true);
                const double uAlong =
                    -1.0 + 2.0 * (static_cast<double>(centerTile.tileX) + alongFraction) * inverseResolution;
                const double vInside =
                    -1.0 + 2.0 *
                               (static_cast<double>(centerTile.tileY) + edgeFraction +
                                (edgeFraction == 0.0 ? boundaryEpsilonCells : -boundaryEpsilonCells)) *
                               inverseResolution;
                const double vOutside =
                    -1.0 + 2.0 *
                               (static_cast<double>(centerTile.tileY) + edgeFraction +
                                (edgeFraction == 0.0 ? -boundaryEpsilonCells : boundaryEpsilonCells)) *
                               inverseResolution;
                const auto secondInside = evaluateMicroFeatures(
                    crustalImpacts::cubeSphereCoordinateToUnitDirection(centerTile.faceIndex, uAlong, vInside), true);
                const auto secondOutside = evaluateMicroFeatures(
                    crustalImpacts::cubeSphereCoordinateToUnitDirection(centerTile.faceIndex, uAlong, vOutside), true);
                maximumBoundaryStepMeters =
                    std::max({maximumBoundaryStepMeters,
                              std::abs(firstInside.elevationDeltaMeters - firstOutside.elevationDeltaMeters),
                              std::abs(secondInside.elevationDeltaMeters - secondOutside.elevationDeltaMeters)});
            }
        }
        const std::string circularityLabel =
            std::string("Cube-sphere micro-crater is strictly circular (<= 1.015 aspect) at ") + siteName +
            " (ratio=" + std::to_string(pit.aspectRatio) + ")";
        const std::string boundaryLabel =
            std::string("Cube-sphere micro-crater is C^0 continuous across all 4 cell edges at ") + siteName +
            " (maxStep=" + std::to_string(maximumBoundaryStepMeters) + " m)";
        requireSimulationCondition(failures, pit.aspectRatio <= 1.015, circularityLabel.c_str());
        requireSimulationCondition(failures, maximumBoundaryStepMeters < 1.0e-4, boundaryLabel.c_str());
    };

    verifyCircularityAtAnchor("cube-face-corner", core::normalizeVector({1.0, 0.99, 0.99}));
    verifyCircularityAtAnchor("cube-face-edge", core::normalizeVector({1.0, 0.99, 0.0}));
    verifyCircularityAtAnchor("negative-cube-face-opposite-corner", core::normalizeVector({-1.0, 0.99, -0.99}));
}

void checkGardenedRegolithTectonicShearIsotropyAndContinuity(int& failures) {
    planetColumns::PlanetParameters parameters{};
    parameters.seed = 42U;
    parameters.subdivisionLevel = 3U;
    parameters.referenceRadiusMeters = 6.371e6;
    parameters.mixingAmplitude = 0.0;
    parameters.uniformInsolationControl = true;
    parameters.enableAtmosphere = false;
    const double planetRadiusMeters = parameters.referenceRadiusMeters;
    auto baseState = planetEvolution::initializePlanetColumns(parameters);
    if (!baseState) {
        requireSimulationCondition(failures, false, "Build PlanetColumns for tectonic shear regolith test");
        return;
    }
    const auto& grid = *baseState->grid;
    auto baseCatalog = baseState->impactCraters;
    std::fill(baseCatalog.cellImpactFluencePerSquareKilometer.begin(),
              baseCatalog.cellImpactFluencePerSquareKilometer.end(), 1.0F);
    std::fill(baseCatalog.cellSurfaceGenerationId.begin(), baseCatalog.cellSurfaceGenerationId.end(), 2U);
    const auto baseIndex = crustalImpacts::buildImpactCraterSpatialIndex(grid, planetRadiusMeters, baseCatalog);

    // 1. Pure rigid SO(3) drift (500 km): every cell keeps exact cellMaterialRigidCoherence == 1.0.
    {
        auto rigidCatalog = baseCatalog;
        const core::Vector3Double axis = core::normalizeVector({-0.4, 0.7, 0.5});
        const double rigidAngleRadians = 500'000.0 / planetRadiusMeters;
        for (std::uint32_t cellIndex = 0U; cellIndex < grid.totalCellCount; ++cellIndex) {
            const core::Vector3Double origin =
                rotateVectorRodrigues(grid.cellDirections[cellIndex], axis, -rigidAngleRadians);
            rigidCatalog.cellMaterialOriginX[cellIndex] = static_cast<float>(origin.coordinateX);
            rigidCatalog.cellMaterialOriginY[cellIndex] = static_cast<float>(origin.coordinateY);
            rigidCatalog.cellMaterialOriginZ[cellIndex] = static_cast<float>(origin.coordinateZ);
        }
        const auto rigidIndex = crustalImpacts::buildImpactCraterSpatialIndex(grid, planetRadiusMeters, rigidCatalog);
        double minimumRigidCoherence = 1.0;
        for (double coherence : rigidIndex.cellMaterialRigidCoherence) {
            minimumRigidCoherence = std::min(minimumRigidCoherence, coherence);
        }
        requireSimulationCondition(failures,
                                   rigidIndex.cellMaterialRigidCoherence.size() == grid.totalCellCount &&
                                       minimumRigidCoherence == 1.0,
                                   "500 km pure SO(3) rigid plate drift keeps cellMaterialRigidCoherence == 1.0");
    }

    const auto& targetTriangle = grid.triangles[0U];
    const std::uint32_t vertexZero = targetTriangle.vertexIndices[0U];
    const std::uint32_t vertexOne = targetTriangle.vertexIndices[1U];
    const std::uint32_t vertexTwo = targetTriangle.vertexIndices[2U];
    const core::Vector3Double triangleCenter = core::normalizeVector(
        core::addVectors(core::scaleVector(grid.cellDirections[vertexZero], 0.34),
                         core::addVectors(core::scaleVector(grid.cellDirections[vertexOne], 0.33),
                                          core::scaleVector(grid.cellDirections[vertexTwo], 0.33))));
    core::Vector3Double localEast{};
    core::Vector3Double localNorth{};
    core::computeLocalEastNorthTangents(triangleCenter, localEast, localNorth);

    const auto verifyDeformedTriangleAttenuation = [&](const char* caseName, auto&& deformWorldToMaterial) {
        auto deformedCatalog = baseCatalog;
        for (std::uint32_t cellIndex = 0U; cellIndex < grid.totalCellCount; ++cellIndex) {
            const core::Vector3Double deformedOrigin = deformWorldToMaterial(grid.cellDirections[cellIndex]);
            deformedCatalog.cellMaterialOriginX[cellIndex] = static_cast<float>(deformedOrigin.coordinateX);
            deformedCatalog.cellMaterialOriginY[cellIndex] = static_cast<float>(deformedOrigin.coordinateY);
            deformedCatalog.cellMaterialOriginZ[cellIndex] = static_cast<float>(deformedOrigin.coordinateZ);
        }
        const auto deformedIndex =
            crustalImpacts::buildImpactCraterSpatialIndex(grid, planetRadiusMeters, deformedCatalog);
        const bool allCornersZeroCoherence = deformedIndex.cellMaterialRigidCoherence[vertexZero] == 0.0 &&
                                             deformedIndex.cellMaterialRigidCoherence[vertexOne] == 0.0 &&
                                             deformedIndex.cellMaterialRigidCoherence[vertexTwo] == 0.0;
        const std::string coherenceLabel =
            std::string("All three corners drop to zero rigid coherence under ") + caseName;
        requireSimulationCondition(failures, allCornersZeroCoherence, coherenceLabel.c_str());

        // Heavily deformed tectonic crust must attenuate fine lunar micro-craters & boulders to exact 0.0 rather than
        // projecting 100% pristine lunar micro-craters/boulders into undeformed world coordinates.
        double maximumResidualElevationMeters = 0.0;
        double maximumResidualBoulderCoverage = 0.0;
        for (int offsetY = -5; offsetY <= 5; ++offsetY) {
            for (int offsetX = -5; offsetX <= 5; ++offsetX) {
                const core::Vector3Double sampleCenter = core::normalizeVector(core::addVectors(
                    triangleCenter,
                    core::addVectors(
                        core::scaleVector(localEast, static_cast<double>(offsetX) * 19.0 / planetRadiusMeters),
                        core::scaleVector(localNorth, static_cast<double>(offsetY) * 19.0 / planetRadiusMeters))));
                const std::uint32_t nearestCell = world::voronoiSphere::locateVoronoiCell(grid, sampleCenter);
                const auto deformedSample = crustalImpacts::evaluateImpactGardenedRegolithAtDirection(
                    grid, deformedCatalog, deformedIndex, sampleCenter, nearestCell);
                maximumResidualElevationMeters =
                    std::max(maximumResidualElevationMeters, std::abs(deformedSample.elevationDeltaMeters));
                maximumResidualBoulderCoverage =
                    std::max(maximumResidualBoulderCoverage, deformedSample.boulderCoverage);
            }
        }
        const std::string attenuationLabel =
            std::string("Fully sheared triangle attenuates lunar regolith & boulders to zero under ") + caseName;
        requireSimulationCondition(failures,
                                   maximumResidualElevationMeters == 0.0 && maximumResidualBoulderCoverage == 0.0,
                                   attenuationLabel.c_str());
    };

    // 2. Uniaxial 5:1 tectonic stretch/compression across the triangle.
    verifyDeformedTriangleAttenuation("5:1 uniaxial tectonic stretch", [&](const core::Vector3Double& worldDirection) {
        const double eastCoordinate = core::computeDotProduct(worldDirection, localEast);
        const double northCoordinate = core::computeDotProduct(worldDirection, localNorth);
        const double normalCoordinate = core::computeDotProduct(worldDirection, triangleCenter);
        return core::normalizeVector(
            core::addVectors(core::scaleVector(triangleCenter, normalCoordinate),
                             core::addVectors(core::scaleVector(localEast, 5.0 * eastCoordinate),
                                              core::scaleVector(localNorth, northCoordinate))));
    });

    // 3. Area-preserving pure simple shear (gamma = 3.0, det(C) == 1.0, singular value ratio ~= 10.9:1).
    verifyDeformedTriangleAttenuation(
        "gamma=3 area-preserving simple shear", [&](const core::Vector3Double& worldDirection) {
            const double eastCoordinate = core::computeDotProduct(worldDirection, localEast);
            const double northCoordinate = core::computeDotProduct(worldDirection, localNorth);
            const double normalCoordinate = core::computeDotProduct(worldDirection, triangleCenter);
            return core::normalizeVector(
                core::addVectors(core::scaleVector(triangleCenter, normalCoordinate),
                                 core::addVectors(core::scaleVector(localEast, eastCoordinate + 3.0 * northCoordinate),
                                                  core::scaleVector(localNorth, northCoordinate))));
        });

    // 4. Folded / inverted triangle (swapping vertexOne and vertexTwo material origins).
    {
        auto foldedCatalog = baseCatalog;
        foldedCatalog.cellMaterialOriginX[vertexOne] = static_cast<float>(grid.cellDirections[vertexTwo].coordinateX);
        foldedCatalog.cellMaterialOriginY[vertexOne] = static_cast<float>(grid.cellDirections[vertexTwo].coordinateY);
        foldedCatalog.cellMaterialOriginZ[vertexOne] = static_cast<float>(grid.cellDirections[vertexTwo].coordinateZ);
        foldedCatalog.cellMaterialOriginX[vertexTwo] = static_cast<float>(grid.cellDirections[vertexOne].coordinateX);
        foldedCatalog.cellMaterialOriginY[vertexTwo] = static_cast<float>(grid.cellDirections[vertexOne].coordinateY);
        foldedCatalog.cellMaterialOriginZ[vertexTwo] = static_cast<float>(grid.cellDirections[vertexOne].coordinateZ);
        const auto foldedIndex = crustalImpacts::buildImpactCraterSpatialIndex(grid, planetRadiusMeters, foldedCatalog);
        requireSimulationCondition(
            failures,
            foldedIndex.cellMaterialRigidCoherence[vertexZero] == 0.0 &&
                foldedIndex.cellMaterialRigidCoherence[vertexOne] == 0.0 &&
                foldedIndex.cellMaterialRigidCoherence[vertexTwo] == 0.0,
            "Folded/inverted material triangle drops all three vertices to zero rigid coherence");
    }

    // 5. Mixed-generation stretched edge: 2 same-generation vertices stretched 4x + 1 different-generation corner.
    {
        auto mixedEdgeCatalog = baseCatalog;
        for (std::uint32_t cellIndex = 0U; cellIndex < grid.totalCellCount; ++cellIndex) {
            if (cellIndex != vertexZero && cellIndex != vertexOne) {
                mixedEdgeCatalog.cellSurfaceGenerationId[cellIndex] = 4U;
            }
        }
        const core::Vector3Double edgeDelta =
            core::subtractVectors(grid.cellDirections[vertexOne], grid.cellDirections[vertexZero]);
        const core::Vector3Double stretchedOriginOne =
            core::normalizeVector(core::addVectors(grid.cellDirections[vertexZero], core::scaleVector(edgeDelta, 4.0)));
        mixedEdgeCatalog.cellMaterialOriginX[vertexOne] = static_cast<float>(stretchedOriginOne.coordinateX);
        mixedEdgeCatalog.cellMaterialOriginY[vertexOne] = static_cast<float>(stretchedOriginOne.coordinateY);
        mixedEdgeCatalog.cellMaterialOriginZ[vertexOne] = static_cast<float>(stretchedOriginOne.coordinateZ);
        const auto mixedEdgeIndex =
            crustalImpacts::buildImpactCraterSpatialIndex(grid, planetRadiusMeters, mixedEdgeCatalog);
        requireSimulationCondition(failures,
                                   mixedEdgeIndex.cellMaterialRigidCoherence[vertexZero] == 0.0 &&
                                       mixedEdgeIndex.cellMaterialRigidCoherence[vertexOne] == 0.0,
                                   "4x stretched same-generation edge drops both endpoints to zero rigid coherence");
    }

    // 6. Strict C^0 continuity across a rigid -> transitional -> sheared tectonic boundary (unflooded & flooded).
    {
        auto transitionCatalog = baseCatalog;
        for (std::uint32_t cellIndex = 0U; cellIndex < grid.totalCellCount; ++cellIndex) {
            auto& track = transitionCatalog.cellImpactHistoryTracks[cellIndex];
            crustalImpacts::appendCellImpactHistoryKnot(track, 0.0, 0.0, 0.0);
            crustalImpacts::appendCellImpactHistoryKnot(track, 0.5, 250.0, 0.1);
            crustalImpacts::appendCellImpactHistoryKnot(track, 1.0, 250.0, 0.15);
            transitionCatalog.cellImpactBurialDepthMeters[cellIndex] = 250.0F;
        }
        const core::Vector3Double mildShift = core::normalizeVector(core::addVectors(
            grid.cellDirections[vertexZero],
            core::scaleVector(core::subtractVectors(grid.cellDirections[vertexOne], grid.cellDirections[vertexZero]),
                              0.16)));
        transitionCatalog.cellMaterialOriginX[vertexZero] = static_cast<float>(mildShift.coordinateX);
        transitionCatalog.cellMaterialOriginY[vertexZero] = static_cast<float>(mildShift.coordinateY);
        transitionCatalog.cellMaterialOriginZ[vertexZero] = static_cast<float>(mildShift.coordinateZ);

        const core::Vector3Double strongShift = core::normalizeVector(core::addVectors(
            grid.cellDirections[vertexTwo],
            core::scaleVector(core::subtractVectors(grid.cellDirections[vertexOne], grid.cellDirections[vertexTwo]),
                              -0.65)));
        transitionCatalog.cellMaterialOriginX[vertexTwo] = static_cast<float>(strongShift.coordinateX);
        transitionCatalog.cellMaterialOriginY[vertexTwo] = static_cast<float>(strongShift.coordinateY);
        transitionCatalog.cellMaterialOriginZ[vertexTwo] = static_cast<float>(strongShift.coordinateZ);

        const auto transitionIndex =
            crustalImpacts::buildImpactCraterSpatialIndex(grid, planetRadiusMeters, transitionCatalog);
        bool sawRigid = false;
        bool sawTransitional = false;
        bool sawSheared = false;
        for (double coherence : transitionIndex.cellMaterialRigidCoherence) {
            sawRigid = sawRigid || (coherence == 1.0);
            sawTransitional = sawTransitional || (coherence > 0.0 && coherence < 1.0);
            sawSheared = sawSheared || (coherence == 0.0);
        }
        requireSimulationCondition(
            failures, sawRigid && sawTransitional && sawSheared,
            "Transition fixture exercises rigid (1.0), transitional (0,1), and sheared (0.0) cells");

        const double oneMillimeterRadians = 1.0e-3 / planetRadiusMeters;
        double maximumTotalElevationStepMeters = 0.0;
        double maximumPostFloodElevationStepMeters = 0.0;
        double maximumTotalBoulderStep = 0.0;
        double maximumPostFloodBoulderStep = 0.0;
        for (std::uint32_t cellIndex = 0U; cellIndex < grid.totalCellCount; ++cellIndex) {
            const double centerCoherence = transitionIndex.cellMaterialRigidCoherence[cellIndex];
            const std::uint8_t degree = std::min<std::uint8_t>(grid.cellPolygonVertexCounts[cellIndex], 6U);
            for (std::uint8_t slot = 0U; slot < degree; ++slot) {
                const std::uint32_t neighbor = grid.cellNeighborIndices[cellIndex][slot];
                if (neighbor <= cellIndex || neighbor >= grid.totalCellCount) {
                    continue;
                }
                if (centerCoherence == transitionIndex.cellMaterialRigidCoherence[neighbor]) {
                    continue;
                }
                const core::Vector3Double midpoint = core::normalizeVector(
                    core::addVectors(grid.cellDirections[cellIndex], grid.cellDirections[neighbor]));
                const core::Vector3Double edgeTangent = core::normalizeVector(
                    core::subtractVectors(grid.cellDirections[neighbor], grid.cellDirections[cellIndex]));
                const core::Vector3Double acrossEdge =
                    core::normalizeVector(core::computeCrossProduct(midpoint, edgeTangent));
                const core::Vector3Double sideA = core::normalizeVector(
                    core::addVectors(midpoint, core::scaleVector(acrossEdge, oneMillimeterRadians)));
                const core::Vector3Double sideB = core::normalizeVector(
                    core::subtractVectors(midpoint, core::scaleVector(acrossEdge, oneMillimeterRadians)));
                crustalImpacts::GardenedRegolithEvaluation totalA{};
                crustalImpacts::GardenedRegolithEvaluation postA{};
                crustalImpacts::GardenedRegolithEvaluation totalB{};
                crustalImpacts::GardenedRegolithEvaluation postB{};
                crustalImpacts::evaluateChronologicalImpactGardenedRegolithAtDirection(
                    grid, transitionCatalog, transitionIndex, sideA,
                    world::voronoiSphere::locateVoronoiCell(grid, sideA), 250.0, totalA, postA);
                crustalImpacts::evaluateChronologicalImpactGardenedRegolithAtDirection(
                    grid, transitionCatalog, transitionIndex, sideB,
                    world::voronoiSphere::locateVoronoiCell(grid, sideB), 250.0, totalB, postB);
                maximumTotalElevationStepMeters =
                    std::max(maximumTotalElevationStepMeters,
                             std::abs(totalA.elevationDeltaMeters - totalB.elevationDeltaMeters));
                maximumPostFloodElevationStepMeters =
                    std::max(maximumPostFloodElevationStepMeters,
                             std::abs(postA.elevationDeltaMeters - postB.elevationDeltaMeters));
                maximumTotalBoulderStep =
                    std::max(maximumTotalBoulderStep, std::abs(totalA.boulderCoverage - totalB.boulderCoverage));
                maximumPostFloodBoulderStep =
                    std::max(maximumPostFloodBoulderStep, std::abs(postA.boulderCoverage - postB.boulderCoverage));
            }
        }
        requireSimulationCondition(failures,
                                   maximumTotalElevationStepMeters < 5.0e-3 &&
                                       maximumPostFloodElevationStepMeters < 5.0e-3 && maximumTotalBoulderStep < 0.01 &&
                                       maximumPostFloodBoulderStep < 0.01,
                                   "Rigid-to-sheared regolith coherence transition is strictly C^0 across all Delaunay "
                                   "edges (both unflooded and chronological post-flood)");
    }
}

void checkDeformedPlateMesoscaleContinuityAndParity(int& failures) {
    // T0a regression: densely sample (0.25 m step) Band-0..4 mesoscale craters across (1) a 1.18x strained plate
    // entering the smooth [1.08, 1.40] material-chord envelope and cube-sphere tile midpoint, (2) a rigid-to-sheared
    // tectonic coherence boundary, and (3) an 80 km drifted mixed-generation remelt seam, verifying zero sheer step
    // discontinuities and exact (< 1e-12 m) direct == region-hoisted == elevation-only parity.
    planetColumns::PlanetParameters parameters{};
    parameters.seed = 42U;
    parameters.subdivisionLevel = 4U;
    parameters.referenceRadiusMeters = 6.371e6;
    parameters.mixingAmplitude = 0.0;
    parameters.uniformInsolationControl = true;
    parameters.enableAtmosphere = false;
    auto baseState = planetEvolution::initializePlanetColumns(parameters);
    requireSimulationCondition(failures, baseState.has_value(),
                               "L4 planet initializes for deformed-plate mesoscale continuity test");
    if (!baseState) {
        return;
    }

    const auto& grid = *baseState->grid;
    const double planetRadiusMeters = baseState->parameters.referenceRadiusMeters;
    const double gravityMetersPerSecondSquared = baseState->parameters.surfaceGravityMetersPerSecondSquared;
    const auto makePopulatedCatalog = [&]() {
        crustalImpacts::ImpactCraterCatalog catalog = baseState->impactCraters;
        catalog.bombardmentSeed = 0x517CC1B727220A95ULL;
        catalog.referenceGravityMetersPerSecondSquared = gravityMetersPerSecondSquared;
        catalog.cellImpactFluencePerSquareKilometer.assign(grid.totalCellCount, 0.025F);
        catalog.cellSurfaceGenerationId.assign(grid.totalCellCount, 2U);
        catalog.cellImpactBurialDepthMeters.assign(grid.totalCellCount, 0.0F);
        catalog.cellImpactDegradation.assign(grid.totalCellCount, 0.0F);
        catalog.cellImpactHistoryTracks.assign(grid.totalCellCount, {});
        catalog.cellMaterialOriginX.resize(grid.totalCellCount);
        catalog.cellMaterialOriginY.resize(grid.totalCellCount);
        catalog.cellMaterialOriginZ.resize(grid.totalCellCount);
        for (std::uint32_t cellIndex = 0U; cellIndex < grid.totalCellCount; ++cellIndex) {
            catalog.cellMaterialOriginX[cellIndex] = static_cast<float>(grid.cellDirections[cellIndex].coordinateX);
            catalog.cellMaterialOriginY[cellIndex] = static_cast<float>(grid.cellDirections[cellIndex].coordinateY);
            catalog.cellMaterialOriginZ[cellIndex] = static_cast<float>(grid.cellDirections[cellIndex].coordinateZ);
        }
        return catalog;
    };

    const auto verifyDenseTransectContinuityAndParity =
        [&](const char* transectLabel, const crustalImpacts::ImpactCraterCatalog& catalog,
            const crustalImpacts::ImpactCraterSpatialIndex& spatialIndex, const core::Vector3Double& startDirection,
            const core::Vector3Double& stepAxisUnit, std::uint32_t sampleCount, double stepMeters,
            double maximumAllowedStepMeters, double& maximumObservedSignalMetersOut) {
            constexpr double patchHalfWidthMeters = 96.0;
            const core::Vector3Double transectCenter = core::normalizeVector(core::addVectors(
                startDirection, core::scaleVector(stepAxisUnit, (0.5 * static_cast<double>(sampleCount) * stepMeters) /
                                                                    planetRadiusMeters)));
            core::Vector3Double patchEast{};
            core::Vector3Double patchNorth{};
            core::computeLocalEastNorthTangents(transectCenter, patchEast, patchNorth);
            const auto patchPoint = [&](double eastMeters, double northMeters) noexcept {
                return core::normalizeVector(core::addVectors(
                    transectCenter, core::addVectors(core::scaleVector(patchEast, eastMeters / planetRadiusMeters),
                                                     core::scaleVector(patchNorth, northMeters / planetRadiusMeters))));
            };
            const std::array<core::Vector3Double, 4U> patchCorners{
                patchPoint(-patchHalfWidthMeters, -patchHalfWidthMeters),
                patchPoint(patchHalfWidthMeters, -patchHalfWidthMeters),
                patchPoint(-patchHalfWidthMeters, patchHalfWidthMeters),
                patchPoint(patchHalfWidthMeters, patchHalfWidthMeters),
            };
            crustalImpacts::RegionalImpactCraterSet regionSet{};
            crustalImpacts::prepareRegionalImpactCraterSet(
                grid, catalog, spatialIndex, transectCenter, std::sqrt(2.0) * patchHalfWidthMeters * 1.02, patchCorners,
                world::voronoiSphere::locateVoronoiCell(grid, transectCenter), regionSet);

            double previousElevationMeters = 0.0;
            double maximumStepMeters = 0.0;
            double maximumHoistedParityErrorMeters = 0.0;
            double maximumElevationOnlyErrorMeters = 0.0;
            maximumObservedSignalMetersOut = 0.0;
            for (std::uint32_t stepIndex = 0U; stepIndex < sampleCount; ++stepIndex) {
                const core::Vector3Double probeDirection = core::normalizeVector(core::addVectors(
                    startDirection, core::scaleVector(stepAxisUnit, (static_cast<double>(stepIndex) * stepMeters) /
                                                                        planetRadiusMeters)));
                const auto location = world::voronoiSphere::locateDelaunayBarycentric(grid, probeDirection);
                const auto directSample = crustalImpacts::evaluateImpactCraterCatalogAtDirection(
                    grid, catalog, spatialIndex, probeDirection, location.nearestCellIndex, false, false,
                    &location.vertexCellIndices, &location.barycentricWeights);
                const auto hoistedSample = crustalImpacts::evaluateRegionalImpactCraterSetAtDirection(
                    grid, catalog, spatialIndex, regionSet, probeDirection, location.nearestCellIndex,
                    &location.vertexCellIndices, &location.barycentricWeights, crustalImpacts::mesoscaleBandCount, true,
                    false, false);
                const auto elevationOnlySample = crustalImpacts::evaluateRegionalImpactCraterSetAtDirection(
                    grid, catalog, spatialIndex, regionSet, probeDirection, location.nearestCellIndex,
                    &location.vertexCellIndices, &location.barycentricWeights, crustalImpacts::mesoscaleBandCount, true,
                    false, true);

                maximumObservedSignalMetersOut =
                    std::max(maximumObservedSignalMetersOut, std::abs(directSample.elevationDeltaMeters));
                maximumHoistedParityErrorMeters =
                    std::max(maximumHoistedParityErrorMeters,
                             std::abs(hoistedSample.elevationDeltaMeters - directSample.elevationDeltaMeters));
                maximumElevationOnlyErrorMeters =
                    std::max(maximumElevationOnlyErrorMeters,
                             std::abs(elevationOnlySample.elevationDeltaMeters - directSample.elevationDeltaMeters));
                if (stepIndex > 0U) {
                    maximumStepMeters = std::max(maximumStepMeters,
                                                 std::abs(directSample.elevationDeltaMeters - previousElevationMeters));
                }
                previousElevationMeters = directSample.elevationDeltaMeters;
            }
            char diagnostic[256];
            std::snprintf(diagnostic, sizeof(diagnostic),
                          "%s (maxStep=%.4f m <= %.2f m, signal=%.2f m, hoistedErr=%.2e m)", transectLabel,
                          maximumStepMeters, maximumAllowedStepMeters, maximumObservedSignalMetersOut,
                          maximumHoistedParityErrorMeters);
            requireSimulationCondition(failures,
                                       maximumStepMeters <= maximumAllowedStepMeters &&
                                           maximumHoistedParityErrorMeters <= 1.0e-12 &&
                                           maximumElevationOnlyErrorMeters <= 1.0e-12,
                                       diagnostic);
        };

    // 1. Deformed plate with genuine rigid (1.0) -> transitional (0,1) -> sheared (0.0) coherence boundary AND 80 km
    //    drifted mixed-generation remelt seam, densely sampled at 0.25 m with verified active crater topography.
    {
        auto deformedCatalog = makePopulatedCatalog();
        const auto& triangle = grid.triangles[0U];
        const std::uint32_t vertexZero = triangle.vertexIndices[0U];
        const std::uint32_t vertexOne = triangle.vertexIndices[1U];
        const std::uint32_t vertexTwo = triangle.vertexIndices[2U];

        const core::Vector3Double driftAxis = core::normalizeVector({0.42, -0.63, 0.65});
        const double driftRadians = 80'000.0 / planetRadiusMeters;
        for (std::uint32_t cellIndex = 0U; cellIndex < grid.totalCellCount; ++cellIndex) {
            const core::Vector3Double origin =
                rotateVectorRodrigues(grid.cellDirections[cellIndex], driftAxis, -driftRadians);
            deformedCatalog.cellMaterialOriginX[cellIndex] = static_cast<float>(origin.coordinateX);
            deformedCatalog.cellMaterialOriginY[cellIndex] = static_cast<float>(origin.coordinateY);
            deformedCatalog.cellMaterialOriginZ[cellIndex] = static_cast<float>(origin.coordinateZ);
        }

        // Shift vertexOne slightly (~14% edge stretch -> transitional coherence in (0, 1)) and a 2-hop neighbor
        // beyond vertexTwo strongly (~85% -> coherence == 0.0) so rigid, transitional, and sheared zones coexist.
        std::uint32_t twoHopShearedCell = grid.totalCellCount;
        const std::uint8_t degreeTwo = std::min<std::uint8_t>(grid.cellPolygonVertexCounts[vertexTwo], 6U);
        for (std::uint8_t slot = 0U; slot < degreeTwo; ++slot) {
            const std::uint32_t candidate = grid.cellNeighborIndices[vertexTwo][slot];
            if (candidate != vertexZero && candidate != vertexOne && candidate < grid.totalCellCount &&
                !crustalImpacts::areVoronoiCellsAdjacent(grid, vertexZero, candidate) &&
                !crustalImpacts::areVoronoiCellsAdjacent(grid, vertexOne, candidate)) {
                twoHopShearedCell = candidate;
                break;
            }
        }
        requireSimulationCondition(failures, twoHopShearedCell < grid.totalCellCount,
                                   "Located 2-hop cell for rigid -> transitional -> sheared tectonic belt");
        const core::Vector3Double originZero{deformedCatalog.cellMaterialOriginX[vertexZero],
                                             deformedCatalog.cellMaterialOriginY[vertexZero],
                                             deformedCatalog.cellMaterialOriginZ[vertexZero]};
        const core::Vector3Double originOne{deformedCatalog.cellMaterialOriginX[vertexOne],
                                            deformedCatalog.cellMaterialOriginY[vertexOne],
                                            deformedCatalog.cellMaterialOriginZ[vertexOne]};
        const core::Vector3Double mildShiftedOne = core::normalizeVector(
            core::addVectors(originOne, core::scaleVector(core::subtractVectors(originOne, originZero), 0.14)));
        deformedCatalog.cellMaterialOriginX[vertexOne] = static_cast<float>(mildShiftedOne.coordinateX);
        deformedCatalog.cellMaterialOriginY[vertexOne] = static_cast<float>(mildShiftedOne.coordinateY);
        deformedCatalog.cellMaterialOriginZ[vertexOne] = static_cast<float>(mildShiftedOne.coordinateZ);
        if (twoHopShearedCell < grid.totalCellCount) {
            const core::Vector3Double originTwo{deformedCatalog.cellMaterialOriginX[vertexTwo],
                                                deformedCatalog.cellMaterialOriginY[vertexTwo],
                                                deformedCatalog.cellMaterialOriginZ[vertexTwo]};
            const core::Vector3Double originSheared{deformedCatalog.cellMaterialOriginX[twoHopShearedCell],
                                                    deformedCatalog.cellMaterialOriginY[twoHopShearedCell],
                                                    deformedCatalog.cellMaterialOriginZ[twoHopShearedCell]};
            const core::Vector3Double stronglyShifted = core::normalizeVector(core::addVectors(
                originSheared, core::scaleVector(core::subtractVectors(originSheared, originTwo), 0.85)));
            deformedCatalog.cellMaterialOriginX[twoHopShearedCell] = static_cast<float>(stronglyShifted.coordinateX);
            deformedCatalog.cellMaterialOriginY[twoHopShearedCell] = static_cast<float>(stronglyShifted.coordinateY);
            deformedCatalog.cellMaterialOriginZ[twoHopShearedCell] = static_cast<float>(stronglyShifted.coordinateZ);
        }

        // Stamp a remelt generation seam on a rigid neighbor of vertexZero.
        std::uint32_t remeltNeighbor = grid.totalCellCount;
        const std::uint8_t degreeZero = std::min<std::uint8_t>(grid.cellPolygonVertexCounts[vertexZero], 6U);
        for (std::uint8_t slot = 0U; slot < degreeZero; ++slot) {
            const std::uint32_t candidate = grid.cellNeighborIndices[vertexZero][slot];
            if (candidate != vertexOne && candidate != vertexTwo && candidate < grid.totalCellCount) {
                remeltNeighbor = candidate;
                break;
            }
        }
        requireSimulationCondition(failures, remeltNeighbor < grid.totalCellCount,
                                   "Located rigid neighbor for remelt generation seam transect");
        if (remeltNeighbor < grid.totalCellCount) {
            deformedCatalog.cellSurfaceGenerationId[remeltNeighbor] = 4U;
            deformedCatalog.cellImpactFluencePerSquareKilometer[remeltNeighbor] = 0.015F;
        }

        const auto deformedIndex =
            crustalImpacts::buildImpactCraterSpatialIndex(grid, planetRadiusMeters, deformedCatalog);
        const bool hasActiveTransitionalAndSheared =
            twoHopShearedCell < grid.totalCellCount &&
            deformedIndex.cellMaterialRigidCoherence[twoHopShearedCell] == 0.0 &&
            deformedIndex.cellMaterialRigidCoherence[vertexOne] > 0.0 &&
            deformedIndex.cellMaterialRigidCoherence[vertexOne] < 1.0;
        requireSimulationCondition(failures, hasActiveTransitionalAndSheared,
                                   "Deformed fixture exercises transitional (0,1) and sheared (0.0) coherence zones");

        if (twoHopShearedCell < grid.totalCellCount) {
            const auto shearedVertexLocation =
                world::voronoiSphere::locateDelaunayBarycentric(grid, grid.cellDirections[twoHopShearedCell]);
            const auto shearedVertexSample = crustalImpacts::evaluateImpactCraterCatalogAtDirection(
                grid, deformedCatalog, deformedIndex, grid.cellDirections[twoHopShearedCell],
                shearedVertexLocation.nearestCellIndex, false, false, &shearedVertexLocation.vertexCellIndices,
                &shearedVertexLocation.barycentricWeights);
            requireSimulationNear(failures,
                                  "Severely sheared tectonic cell erases coherent mesoscale craters & regolith",
                                  shearedVertexSample.elevationDeltaMeters, 0.0, 1.0e-12, "m");
        }

        // Dense 0.25 m transect across the transitional coherence edge (vertexZero -> vertexOne).
        const core::Vector3Double coherenceMidpoint =
            core::normalizeVector(core::addVectors(grid.cellDirections[vertexZero], grid.cellDirections[vertexOne]));
        const core::Vector3Double coherenceAxis = core::normalizeVector(
            core::subtractVectors(grid.cellDirections[vertexOne], grid.cellDirections[vertexZero]));
        const core::Vector3Double coherenceStart = core::normalizeVector(
            core::subtractVectors(coherenceMidpoint, core::scaleVector(coherenceAxis, 64.0 / planetRadiusMeters)));
        double coherenceSignalMeters = 0.0;
        verifyDenseTransectContinuityAndParity("0.25 m deformed coherence-transition transect", deformedCatalog,
                                               deformedIndex, coherenceStart, coherenceAxis, 513U, 0.25, 0.40,
                                               coherenceSignalMeters);
        requireSimulationCondition(failures, coherenceSignalMeters > 0.2,
                                   "Deformed coherence-transition transect exercises active non-zero crater relief");

        // Dense 0.25 m transect across the 80 km drifted mixed-generation remelt seam.
        if (remeltNeighbor < grid.totalCellCount) {
            const core::Vector3Double seamMidpoint = core::normalizeVector(
                core::addVectors(grid.cellDirections[vertexZero], grid.cellDirections[remeltNeighbor]));
            const core::Vector3Double seamAxis = core::normalizeVector(
                core::subtractVectors(grid.cellDirections[remeltNeighbor], grid.cellDirections[vertexZero]));
            const core::Vector3Double seamStart = core::normalizeVector(
                core::subtractVectors(seamMidpoint, core::scaleVector(seamAxis, 64.0 / planetRadiusMeters)));
            double seamSignalMeters = 0.0;
            verifyDenseTransectContinuityAndParity("0.25 m drifted mixed-generation remelt transect", deformedCatalog,
                                                   deformedIndex, seamStart, seamAxis, 513U, 0.25, 0.40,
                                                   seamSignalMeters);
            requireSimulationCondition(failures, seamSignalMeters > 0.2,
                                       "Drifted mixed-generation remelt transect exercises active non-zero relief");
        }
    }

    // 2. Band-0 giant crater (4-30 km) dense 0.25 m transect across the [1.08, 1.40] material-chord fade margin and
    //    rim crest on a 1.20x strained plate (so d_material = 1.08 * R_outer lands inside active ejecta at 0.90 *
    //    R_outer): zero sheer vertical wall!
    {
        auto strainedCatalog = makePopulatedCatalog();
        const std::uint32_t bandZeroResolution =
            crustalImpacts::computeMesoscaleBandGridResolutions(planetRadiusMeters)[0U];
        const auto bandZeroMetrics = crustalImpacts::computeMesoscaleBandTileMetrics(
            0U, bandZeroResolution, planetRadiusMeters, crustalImpacts::resolveMesoscaleChordPaddingFactor(true));
        const core::Vector3Double anchorWorld = grid.cellDirections[0U];
        core::Vector3Double anchorEast{};
        core::Vector3Double anchorNorth{};
        core::computeLocalEastNorthTangents(anchorWorld, anchorEast, anchorNorth);
        const core::Vector3Double anchorMaterial =
            rotateVectorRodrigues(anchorWorld, core::normalizeVector({0.3, 0.8, -0.5}), 0.08);
        for (std::uint32_t cellIndex = 0U; cellIndex < grid.totalCellCount; ++cellIndex) {
            const auto& direction = grid.cellDirections[cellIndex];
            const double eastRadians = core::computeDotProduct(direction, anchorEast);
            const double northRadians = core::computeDotProduct(direction, anchorNorth);
            const double normalProjection = core::computeDotProduct(direction, anchorWorld);
            const core::Vector3Double localStrained = core::normalizeVector(
                core::addVectors(core::scaleVector(anchorWorld, normalProjection),
                                 core::addVectors(core::scaleVector(anchorEast, 1.20 * eastRadians),
                                                  core::scaleVector(anchorNorth, northRadians))));
            const core::Vector3Double origin =
                crustalImpacts::rotateDirectionMinimal(anchorWorld, anchorMaterial, localStrained);
            strainedCatalog.cellMaterialOriginX[cellIndex] = static_cast<float>(origin.coordinateX);
            strainedCatalog.cellMaterialOriginY[cellIndex] = static_cast<float>(origin.coordinateY);
            strainedCatalog.cellMaterialOriginZ[cellIndex] = static_cast<float>(origin.coordinateZ);
        }
        strainedCatalog.cellImpactFluencePerSquareKilometer.assign(
            grid.totalCellCount, static_cast<float>(0.65 * bandZeroMetrics.saturationFluence));
        const auto strainedIndex =
            crustalImpacts::buildImpactCraterSpatialIndex(grid, planetRadiusMeters, strainedCatalog);

        // Locate a Band-0 crater near anchorMaterial and sample densely across its rim and material-chord fade margin.
        const auto anchorFace = crustalImpacts::projectUnitDirectionToCubeSphereFace(anchorMaterial);
        const auto anchorTile = crustalImpacts::quantizeCubeSphereFaceCoordinate(anchorFace, bandZeroResolution);
        const std::uint64_t generationSeed = strainedCatalog.bombardmentSeed ^ (2ULL * 0xBF58476D1CE4E5B9ULL);
        const std::array<std::uint64_t, 1U> binZero{0U};
        std::array<crustalImpacts::CubeSphereTileKey, 9U> nearbyTiles{};
        const std::uint32_t nearbyTileCount =
            crustalImpacts::collectCubeSphereNeighborTiles(anchorTile, bandZeroResolution, nearbyTiles, true);
        core::Vector3Double foundCraterWorld{};
        double foundOuterRadiusMeters = 0.0;
        for (std::uint32_t tileSlot = 0U; tileSlot < nearbyTileCount && foundOuterRadiusMeters == 0.0; ++tileSlot) {
            const auto& tile = nearbyTiles[tileSlot];
            crustalImpacts::forEachActiveMesoscaleTileSlot(
                tile, generationSeed, 0U, std::span<const std::uint64_t>{binZero}, bandZeroMetrics.saturationFluence,
                0.65 * bandZeroMetrics.saturationFluence,
                [&](std::uint64_t /*binIndex*/, double /*arrivalFluence*/, std::uint64_t hashFirst,
                    std::uint64_t hashThird, double craterScaledU, double craterScaledV) {
                    if (foundOuterRadiusMeters > 0.0) {
                        return;
                    }
                    const double uniformDiameter =
                        std::clamp(crustalImpacts::hashToUnitOpenClosedDouble(hashFirst), 1.0e-12, 1.0 - 1.0e-12);
                    const double inverseDiameterSquared = bandZeroMetrics.inverseMinimumDiameterSquared +
                                                          uniformDiameter * bandZeroMetrics.inverseDiameterSquaredSpan;
                    const double diameterMeters =
                        std::clamp(1.0 / std::sqrt(inverseDiameterSquared), bandZeroMetrics.minimumDiameterMeters,
                                   bandZeroMetrics.maximumDiameterMeters);
                    const double centerU = -1.0 + 2.0 * craterScaledU * bandZeroMetrics.inverseResolution;
                    const double centerV = -1.0 + 2.0 * craterScaledV * bandZeroMetrics.inverseResolution;
                    const core::Vector3Double candidateMaterial =
                        crustalImpacts::cubeSphereCoordinateToUnitDirection(tile.faceIndex, centerU, centerV);
                    const core::Vector3Double candidateWorld = crustalImpacts::mapMaterialDirectionToWorldDirection(
                        grid, strainedCatalog, candidateMaterial, 2U, 0U, true);
                    const double hashFourth = crustalImpacts::hashToUnitOpenClosedDouble(
                        crustalImpacts::advanceDeterministicImpactHash(hashThird));
                    const double semiMajor = hashFourth < crustalImpacts::mesoscaleGrazingUniformThreshold
                                                 ? crustalImpacts::computeObliqueCraterSemiMajorFactor(
                                                       crustalImpacts::sampleShoemakerImpactAngleRadians(hashFourth))
                                                 : 1.0;
                    foundCraterWorld = candidateWorld;
                    foundOuterRadiusMeters =
                        0.5 * diameterMeters * crustalImpacts::simpleEjectaOuterRadiusMultiple * semiMajor;
                });
        }
        requireSimulationCondition(failures, foundOuterRadiusMeters > 4'000.0,
                                   "Located active Band-0 crater for 1.20x strained material-envelope transect");
        if (foundOuterRadiusMeters > 4'000.0) {
            core::Vector3Double craterEast{};
            core::Vector3Double craterNorth{};
            core::computeLocalEastNorthTangents(foundCraterWorld, craterEast, craterNorth);
            // Sample densely at 0.25 m across the rim crest AND across d_material == 1.08 * R_outer (0.90 * R_outer
            // world distance along the 1.20x stretch axis, well inside active ejecta).
            const core::Vector3Double rimCrossStart = core::normalizeVector(core::addVectors(
                foundCraterWorld, core::scaleVector(craterEast, (0.28 * foundOuterRadiusMeters) / planetRadiusMeters)));
            double rimSignalMeters = 0.0;
            verifyDenseTransectContinuityAndParity("0.25 m Band-0 1.20x strained rim-crest transect", strainedCatalog,
                                                   strainedIndex, rimCrossStart, craterEast, 401U, 0.25, 0.50,
                                                   rimSignalMeters);
            const core::Vector3Double envelopeBoundaryStart = core::normalizeVector(core::addVectors(
                foundCraterWorld,
                core::scaleVector(craterEast, (0.90 * foundOuterRadiusMeters - 50.0) / planetRadiusMeters)));
            double envelopeSignalMeters = 0.0;
            verifyDenseTransectContinuityAndParity("0.25 m Band-0 1.20x strained material-fade transect",
                                                   strainedCatalog, strainedIndex, envelopeBoundaryStart, craterEast,
                                                   401U, 0.25, 0.50, envelopeSignalMeters);
            requireSimulationCondition(failures, rimSignalMeters > 5.0 && envelopeSignalMeters > 0.2,
                                       "1.20x strained Band-0 transects exercise active rim and material-fade relief");
        }
    }
}

void checkAtmosphericAndDegradationGardenedRegolithSuppression(int& failures) {
    // T0b regression: verify (1) airless undegraded crust retains full lunar gardened regolith & angular faceted
    // low-aspect cleaved blocks (not smooth rounded (1 - r^4)^2 gumdrop domes), (2) 1-bar atmospheric + aeolian
    // degraded Earth-like crust suppresses sub-40 m lunar micro-craters & boulders cleanly even with high >= 1 km
    // scalar fluence, and (3) degradation optical depth attenuates regolith monotonically across history tracks.
    planetColumns::PlanetParameters airlessParameters{};
    airlessParameters.seed = 42U;
    airlessParameters.subdivisionLevel = 2U;
    airlessParameters.mixingAmplitude = 0.0;
    airlessParameters.uniformInsolationControl = true;
    airlessParameters.enableAtmosphere = false;
    airlessParameters.enableBolideBombardment = true;

    auto airlessPlanet = planetEvolution::initializePlanetColumns(airlessParameters);
    auto atmosphericPlanet = planetEvolution::initializePlanetColumns(airlessParameters);
    requireSimulationCondition(failures, airlessPlanet.has_value() && atmosphericPlanet.has_value(),
                               "L2 planets initialize for atmospheric & degradation gardened-regolith check");
    if (!airlessPlanet || !atmosphericPlanet) {
        return;
    }

    configureColdSolidPlanetColumns(*airlessPlanet, 30'000.0, 5'000.0, 280.0, 100'000.0);
    configureColdSolidPlanetColumns(*atmosphericPlanet, 30'000.0, 5'000.0, 288.0, 100'000.0);
    atmosphericPlanet->parameters.enableAtmosphere = true;
    const double radiusMeters = atmosphericPlanet->parameters.referenceRadiusMeters;
    const double gravity = atmosphericPlanet->parameters.surfaceGravityMetersPerSecondSquared;
    const double surfaceArea = 4.0 * std::numbers::pi * radiusMeters * radiusMeters;
    const double oneBarNitrogenMass = (101'325.0 * surfaceArea) / gravity;
    atmosphericPlanet->atmosphere.atmosphericWaterVaporMassKilograms = 0.0;
    atmosphericPlanet->atmosphere.atmosphericCarbonDioxideMassKilograms = 0.0;
    atmosphericPlanet->atmosphere.atmosphericNitrogenMassKilograms = oneBarNitrogenMass;
    atmosphericPlanet->atmosphere.atmosphericSilicateVaporMassKilograms = 0.0;
    atmosphericPlanet->atmosphere.volatileAndAtmosphereInternalEnergyJoules =
        oneBarNitrogenMass * columnAtmosphere::nitrogenGasSpecificHeatJoulesPerKilogramKelvin * 288.0;
    columnAtmosphere::refreshDerivedAtmosphereState(atmosphericPlanet->atmosphere, gravity, surfaceArea, 288.0);

    // Advance early Hadean bombardment (10 Myr) so >= 1 km scalar fluence is strongly above 0.0008 km^-2 on both
    // worlds.
    const time::PhysicalInterval bombardmentInterval{
        .beginSeconds = time::ExactSeconds{0},
        .durationSeconds = time::ExactSeconds{static_cast<std::int64_t>(10.0e6 * chronology::secondsPerJulianYear)},
    };
    const columnImpacts::ColumnImpactSurfaceResurfacing airlessResurfacing{};
    const columnImpacts::ColumnImpactSurfaceResurfacing earthAeolianResurfacing{
        .aeolianCraterDiffusivitySquareMetersPerSecond = 1.0e-8,
    };
    const auto airlessAdvected =
        columnImpacts::advectAndRelaxColumnImpactCatalog(*airlessPlanet, bombardmentInterval, airlessResurfacing);
    const auto atmosphericAdvected = columnImpacts::advectAndRelaxColumnImpactCatalog(
        *atmosphericPlanet, bombardmentInterval, earthAeolianResurfacing);
    requireSimulationCondition(failures, airlessAdvected.has_value() && atmosphericAdvected.has_value(),
                               "Airless and 1-bar atmospheric bombardment advection steps succeed");

    const double airlessScalarFluence = airlessPlanet->impactCraters.cellImpactFluencePerSquareKilometer[0U];
    const double atmosphericScalarFluence = atmosphericPlanet->impactCraters.cellImpactFluencePerSquareKilometer[0U];
    const double airlessBulkRegolithStrength =
        crustalImpacts::computeVertexGardenedRegolithStrength(airlessPlanet->impactCraters, 0U);
    const double atmosphericBulkRegolithStrength =
        crustalImpacts::computeVertexGardenedRegolithStrength(atmosphericPlanet->impactCraters, 0U);
    const double airlessRegolithStrength =
        crustalImpacts::computeSubFortyMeterGardenedRegolithStrength(airlessPlanet->impactCraters, 0U);
    const double atmosphericRegolithStrength =
        crustalImpacts::computeSubFortyMeterGardenedRegolithStrength(atmosphericPlanet->impactCraters, 0U);
    requireSimulationCondition(failures,
                               airlessScalarFluence > 0.005 && atmosphericScalarFluence > 0.002 &&
                                   airlessBulkRegolithStrength > 0.90 && atmosphericBulkRegolithStrength > 0.90 &&
                                   airlessRegolithStrength > 0.90 && atmosphericRegolithStrength < 1.0e-6,
                               "1-bar atmosphere screens sub-40 m gardened regolith cleanly while preserving bulk "
                               "Deep-Time regolith strength");

    // Verify 3D regolith evaluation reflects the screening directly (active relief/boulders on Moon, zero on Earth).
    const auto& grid = *airlessPlanet->grid;
    const auto airlessIndex =
        crustalImpacts::buildImpactCraterSpatialIndex(grid, radiusMeters, airlessPlanet->impactCraters);
    const auto atmosphericIndex =
        crustalImpacts::buildImpactCraterSpatialIndex(grid, radiusMeters, atmosphericPlanet->impactCraters);
    double airlessMaximumReliefMeters = 0.0;
    double atmosphericMaximumReliefMeters = 0.0;
    double atmosphericMaximumBoulderCoverage = 0.0;
    const core::Vector3Double anchor = grid.cellDirections[0U];
    const core::Vector3Double east = grid.cellEastTangents[0U];
    const core::Vector3Double north = grid.cellNorthTangents[0U];
    for (int rowIndex = -4; rowIndex <= 4; ++rowIndex) {
        for (int columnIndex = -4; columnIndex <= 4; ++columnIndex) {
            const core::Vector3Double probe = core::normalizeVector(core::addVectors(
                anchor,
                core::addVectors(core::scaleVector(east, (static_cast<double>(columnIndex) * 14.0) / radiusMeters),
                                 core::scaleVector(north, (static_cast<double>(rowIndex) * 14.0) / radiusMeters))));
            const auto airlessSample = crustalImpacts::evaluateImpactGardenedRegolithAtDirection(
                grid, airlessPlanet->impactCraters, airlessIndex, probe, 0U);
            const auto atmosphericSample = crustalImpacts::evaluateImpactGardenedRegolithAtDirection(
                grid, atmosphericPlanet->impactCraters, atmosphericIndex, probe, 0U);
            airlessMaximumReliefMeters =
                std::max(airlessMaximumReliefMeters, std::abs(airlessSample.elevationDeltaMeters));
            atmosphericMaximumReliefMeters =
                std::max(atmosphericMaximumReliefMeters, std::abs(atmosphericSample.elevationDeltaMeters));
            atmosphericMaximumBoulderCoverage =
                std::max(atmosphericMaximumBoulderCoverage, atmosphericSample.boulderCoverage);
        }
    }
    requireSimulationCondition(
        failures,
        airlessMaximumReliefMeters > 0.25 && atmosphericMaximumReliefMeters < 1.0e-6 &&
            atmosphericMaximumBoulderCoverage < 1.0e-6,
        "1-bar atmospheric crust emits zero lunar micro-craters/boulders while airless control retains relief");

    // Verify degradation optical depth monotonically suppresses pre-existing airless regolith (e.g., Hadean regolith
    // later eroded by wind or tectonics), in both multi-knot Band-4 tracks and scalar degradation fallback.
    auto degradedCatalog = airlessPlanet->impactCraters;
    constexpr double highlandsBandFourFluence = 0.005;
    degradedCatalog.cellMesoscaleBandFluencePerSquareKilometer[0U][crustalImpacts::mesoscaleBandCount - 1U] =
        static_cast<float>(highlandsBandFourFluence);
    auto& bandFourTrack = degradedCatalog.cellMesoscaleBandHistoryTracks[0U][crustalImpacts::mesoscaleBandCount - 1U];
    bandFourTrack = {};
    crustalImpacts::appendCellImpactHistoryKnot(bandFourTrack, 0.0, 0.0, 0.0);
    crustalImpacts::appendCellImpactHistoryKnot(bandFourTrack, highlandsBandFourFluence, 0.0, 0.0);
    const double strengthZeroDegradation =
        crustalImpacts::computeSubFortyMeterGardenedRegolithStrength(degradedCatalog, 0U);
    crustalImpacts::appendCellImpactHistoryKnot(bandFourTrack, highlandsBandFourFluence, 0.0, 3.0);
    const double strengthModerateDegradation =
        crustalImpacts::computeSubFortyMeterGardenedRegolithStrength(degradedCatalog, 0U);
    crustalImpacts::appendCellImpactHistoryKnot(bandFourTrack, highlandsBandFourFluence, 0.0, 10.0);
    const double strengthHeavyDegradation =
        crustalImpacts::computeSubFortyMeterGardenedRegolithStrength(degradedCatalog, 0U);

    // Also verify scalar degradation fallback on manually overridden catalogs with empty tracks.
    auto scalarDegradedCatalog = airlessPlanet->impactCraters;
    scalarDegradedCatalog.cellImpactFluencePerSquareKilometer[0U] = 0.005F;
    scalarDegradedCatalog.cellImpactHistoryTracks[0U] = {};
    scalarDegradedCatalog.cellImpactDegradation[0U] = 0.0F;
    const double scalarFreshStrength =
        crustalImpacts::computeSubFortyMeterGardenedRegolithStrength(scalarDegradedCatalog, 0U);
    scalarDegradedCatalog.cellImpactDegradation[0U] = 0.99F;
    const double scalarErodedStrength =
        crustalImpacts::computeSubFortyMeterGardenedRegolithStrength(scalarDegradedCatalog, 0U);
    requireSimulationCondition(
        failures,
        strengthZeroDegradation > 0.95 && strengthModerateDegradation < 0.40 &&
            strengthModerateDegradation < strengthZeroDegradation && strengthHeavyDegradation < 0.01 &&
            scalarFreshStrength > 0.95 && scalarErodedStrength < 0.10,
        "Cumulative degradation optical depth monotonically attenuates pre-existing gardened regolith");

    // Verify angular cleaved rock block kernel has crisp sloped faceted flanks (not flat-topped bulbous (1 - r^4)^2
    // gumdrop plateau where h(0.5) ~= 0.88 * h(0)).
    double apexHeight = 0.0;
    double apexInterior = 0.0;
    crustalImpacts::evaluateAngularCleavedBlockKernel(0.0, 0.0, 0.44, 0x123456789ABCDEF0ULL, apexHeight, apexInterior);
    double meanMidFlankHeight = 0.0;
    for (int rayIndex = 0; rayIndex < 16; ++rayIndex) {
        const double angle = (2.0 * std::numbers::pi * static_cast<double>(rayIndex)) / 16.0;
        double sampleHeight = 0.0;
        double sampleInterior = 0.0;
        crustalImpacts::evaluateAngularCleavedBlockKernel(0.28 * std::cos(angle), 0.28 * std::sin(angle), 0.44,
                                                          0x123456789ABCDEF0ULL, sampleHeight, sampleInterior);
        meanMidFlankHeight += sampleHeight / 16.0;
    }
    requireSimulationCondition(
        failures, apexHeight > 0.85 && apexInterior == 1.0 && meanMidFlankHeight < 0.60 * apexHeight,
        "Angular cleaved rock block kernel produces crisp sloped facets instead of flat-topped bulbous gumdrop domes");
}

void checkSurfaceErosionAndSedimentBurialCraterCoupling(int& failures) {
    const std::int64_t oneMillionYearsSeconds = static_cast<std::int64_t>(1.0e6 * chronology::secondsPerJulianYear);
    const auto makeMacroCraterAtCell = [](const world::voronoiSphere::VoronoiSphereGrid& grid,
                                          std::uint32_t hostCellIndex, double rimRadiusMeters,
                                          double excavationDepthMeters, double rimHeightMeters) {
        const auto& direction = grid.cellDirections[hostCellIndex];
        return crustalImpacts::ImpactCraterRecord{
            .centerDirectionX = static_cast<float>(direction.coordinateX),
            .centerDirectionY = static_cast<float>(direction.coordinateY),
            .centerDirectionZ = static_cast<float>(direction.coordinateZ),
            .rimRadiusMeters = static_cast<float>(rimRadiusMeters),
            .excavationDepthMeters = static_cast<float>(excavationDepthMeters),
            .rimHeightMeters = static_cast<float>(rimHeightMeters),
            .centralUpliftHeightMeters = static_cast<float>(0.15 * excavationDepthMeters),
            .complexityBlend = 1.0F,
            .impactAngleRadians = static_cast<float>(0.25 * std::numbers::pi),
            .impactAzimuthRadians = 0.0F,
            .hostCellIndex = hostCellIndex,
        };
    };

    // 1. Semigroup-invariant fluvial/glacial/coastal bedrock denudation & sediment burial on macro craters and
    //    mesoscale bands (2 x dz/2 == 1 x dz), matching Craddock & Howard (2002) / Howard (2007).
    {
        planetColumns::PlanetParameters parameters{};
        parameters.seed = 42U;
        parameters.subdivisionLevel = 2U;
        parameters.mixingAmplitude = 0.0;
        parameters.uniformInsolationControl = true;
        parameters.enableAtmosphere = false;
        parameters.enableBiosphere = false;
        parameters.enableBolideBombardment = false;
        auto basePlanet = planetEvolution::initializePlanetColumns(parameters);
        requireSimulationCondition(failures, basePlanet.has_value(),
                                   "L2 planet initializes for erosion-crater semigroup verification");
        if (!basePlanet) {
            return;
        }
        configureColdSolidPlanetColumns(*basePlanet, 30'000.0, 7'000.0, 220.0, 120'000.0);
        const auto& grid = *basePlanet->grid;
        const std::uint32_t cellCount = basePlanet->columnCount();
        static_cast<void>(
            basePlanet->impactCraters.macroCraters.append(makeMacroCraterAtCell(grid, 0U, 15'000.0, 1'500.0, 450.0)));
        static_cast<void>(
            basePlanet->impactCraters.macroCraters.append(makeMacroCraterAtCell(grid, 1U, 15'000.0, 1'500.0, 450.0)));
        basePlanet->impactCraters.cellImpactFluencePerSquareKilometer[0U] = 0.005F;
        basePlanet->impactCraters.cellImpactFluencePerSquareKilometer[1U] = 0.005F;

        std::vector<float> halfErodedMeters(cellCount, 0.0F);
        std::vector<float> fullErodedMeters(cellCount, 0.0F);
        std::vector<float> halfBurialMeters(cellCount, 0.0F);
        std::vector<float> fullBurialMeters(cellCount, 0.0F);
        halfErodedMeters[0U] = 200.0F;
        fullErodedMeters[0U] = 400.0F;
        halfBurialMeters[1U] = 125.0F;
        fullBurialMeters[1U] = 250.0F;

        const columnImpacts::ColumnImpactSurfaceResurfacing halfStepResurfacing{
            .cellStepErodedRockDepthMeters = halfErodedMeters,
            .cellStepSedimentBurialMeters = halfBurialMeters,
        };
        const columnImpacts::ColumnImpactSurfaceResurfacing fullStepResurfacing{
            .cellStepErodedRockDepthMeters = fullErodedMeters,
            .cellStepSedimentBurialMeters = fullBurialMeters,
        };

        auto twoStepState = *basePlanet;
        auto oneStepState = *basePlanet;
        const auto firstHalf = columnImpacts::advectAndRelaxColumnImpactCatalog(
            twoStepState,
            time::PhysicalInterval{.beginSeconds = time::ExactSeconds{0},
                                   .durationSeconds = time::ExactSeconds{oneMillionYearsSeconds}},
            halfStepResurfacing);
        const auto secondHalf = columnImpacts::advectAndRelaxColumnImpactCatalog(
            twoStepState,
            time::PhysicalInterval{.beginSeconds = time::ExactSeconds{oneMillionYearsSeconds},
                                   .durationSeconds = time::ExactSeconds{oneMillionYearsSeconds}},
            halfStepResurfacing);
        const auto fullStep = columnImpacts::advectAndRelaxColumnImpactCatalog(
            oneStepState,
            time::PhysicalInterval{.beginSeconds = time::ExactSeconds{0},
                                   .durationSeconds = time::ExactSeconds{2 * oneMillionYearsSeconds}},
            fullStepResurfacing);
        requireSimulationCondition(
            failures,
            firstHalf.has_value() && secondHalf.has_value() && fullStep.has_value() &&
                twoStepState.impactCraters.macroCraters.size() == 2U &&
                oneStepState.impactCraters.macroCraters.size() == 2U,
            "Erosion denudation and sediment burial catalog steps succeed and preserve both macro craters");

        if (twoStepState.impactCraters.macroCraters.size() == 2U &&
            oneStepState.impactCraters.macroCraters.size() == 2U) {
            const double expectedReliefScaleMeters =
                columnImpacts::computeCraterDenudationReliefScaleMeters(450.0, 1'500.0);
            const double expectedDegradation = 1.0 - std::exp(-400.0 / expectedReliefScaleMeters);
            requireSimulationNear(failures, "Macro crater denudation matches analytical 1 - exp(-400 / 780)",
                                  static_cast<double>(oneStepState.impactCraters.macroCraters[0U].degradationFraction),
                                  expectedDegradation, 1.0e-5, "fraction");
            requireSimulationNear(failures, "Macro crater denudation semigroup parity (2 x dz/2 == 1 x dz)",
                                  static_cast<double>(twoStepState.impactCraters.macroCraters[0U].degradationFraction),
                                  static_cast<double>(oneStepState.impactCraters.macroCraters[0U].degradationFraction),
                                  1.0e-5, "fraction");
            requireSimulationNear(failures, "Macro crater sediment burial accumulates exact 250 m in one step",
                                  static_cast<double>(oneStepState.impactCraters.macroCraters[1U].burialFillMeters),
                                  250.0, 1.0e-4, "m");
            requireSimulationNear(failures, "Macro crater sediment burial semigroup parity (2 x dz/2 == 1 x dz)",
                                  static_cast<double>(twoStepState.impactCraters.macroCraters[1U].burialFillMeters),
                                  static_cast<double>(oneStepState.impactCraters.macroCraters[1U].burialFillMeters),
                                  1.0e-4, "m");
            requireSimulationNear(failures, "Pure sediment burial does not spuriously add erosion degradation",
                                  static_cast<double>(oneStepState.impactCraters.macroCraters[1U].degradationFraction),
                                  0.0, 1.0e-5, "fraction");

            // Mesoscale band semigroup invariance and size-dependent erasure (fine Band 4 erases faster than Band 0).
            const std::uint32_t fineBandIndex = crustalImpacts::mesoscaleBandCount - 1U;
            const auto& oneStepBandZero = oneStepState.impactCraters.cellMesoscaleBandHistoryTracks[0U][0U];
            const auto& twoStepBandZero = twoStepState.impactCraters.cellMesoscaleBandHistoryTracks[0U][0U];
            const auto& oneStepBandFour = oneStepState.impactCraters.cellMesoscaleBandHistoryTracks[0U][fineBandIndex];
            const auto& twoStepBandFour = twoStepState.impactCraters.cellMesoscaleBandHistoryTracks[0U][fineBandIndex];
            requireSimulationCondition(failures,
                                       oneStepBandZero.knotCount >= 1U && twoStepBandZero.knotCount >= 1U &&
                                           oneStepBandFour.knotCount >= 1U && twoStepBandFour.knotCount >= 1U,
                                       "Denudation appends mesoscale band history knots on eroding column");
            if (oneStepBandZero.knotCount >= 1U && twoStepBandZero.knotCount >= 1U && oneStepBandFour.knotCount >= 1U &&
                twoStepBandFour.knotCount >= 1U) {
                const double oneStepZeroOptical = static_cast<double>(
                    oneStepBandZero.knots[oneStepBandZero.knotCount - 1U].cumulativeDegradationOpticalDepth);
                const double twoStepZeroOptical = static_cast<double>(
                    twoStepBandZero.knots[twoStepBandZero.knotCount - 1U].cumulativeDegradationOpticalDepth);
                const double oneStepFourOptical = static_cast<double>(
                    oneStepBandFour.knots[oneStepBandFour.knotCount - 1U].cumulativeDegradationOpticalDepth);
                const double twoStepFourOptical = static_cast<double>(
                    twoStepBandFour.knots[twoStepBandFour.knotCount - 1U].cumulativeDegradationOpticalDepth);
                requireSimulationNear(failures, "Mesoscale Band-0 denudation optical depth semigroup parity",
                                      twoStepZeroOptical, oneStepZeroOptical, 1.0e-4, "opticalDepth");
                requireSimulationNear(failures, "Mesoscale Band-4 denudation optical depth semigroup parity",
                                      twoStepFourOptical, oneStepFourOptical, 1.0e-3, "opticalDepth");
                requireSimulationCondition(failures,
                                           oneStepZeroOptical > 0.25 && oneStepFourOptical > 10.0 * oneStepZeroOptical,
                                           "Small mesoscale Band-4 craters degrade >10x faster than Band-0 basins");
            }
            requireSimulationNear(failures, "Mesoscale cell sediment burial depth matches 250 m",
                                  static_cast<double>(oneStepState.impactCraters.cellImpactBurialDepthMeters[1U]),
                                  250.0, 1.0e-4, "m");
            requireSimulationNear(failures, "Mesoscale cell sediment burial semigroup parity",
                                  static_cast<double>(twoStepState.impactCraters.cellImpactBurialDepthMeters[1U]),
                                  static_cast<double>(oneStepState.impactCraters.cellImpactBurialDepthMeters[1U]),
                                  1.0e-4, "m");
            const double erodedRegolithStrength =
                crustalImpacts::computeSubFortyMeterGardenedRegolithStrength(oneStepState.impactCraters, 0U);
            const double buriedRegolithStrength =
                crustalImpacts::computeSubFortyMeterGardenedRegolithStrength(oneStepState.impactCraters, 1U);
            requireSimulationCondition(
                failures, erodedRegolithStrength < 1.0e-4 && buriedRegolithStrength < 1.0e-4,
                "Bedrock denudation and sediment burial suppress lunar-style sub-40 m gardened regolith");
        }

        // 2. Airless dry Moon/Mars world receives exact zero erosion resurfacing and preserves craters bit-identically.
        auto airlessPlanet = *basePlanet;
        columnErosion::ColumnErosionSurfaceResurfacingOutput airlessResurfacingOut{
            .cellStepErodedRockDepthMeters = {99.0F},
            .cellStepSedimentBurialMeters = {77.0F},
        };
        const columnHydrosphere::HydrosphereErosionClimateContext emptyClimate{};
        const time::PhysicalInterval airlessInterval{
            .beginSeconds = time::ExactSeconds{0},
            .durationSeconds = time::ExactSeconds{oneMillionYearsSeconds},
        };
        const auto airlessErosion = columnErosion::evolveColumnSurfaceErosion(
            airlessPlanet, airlessInterval, emptyClimate, {}, nullptr, &airlessResurfacingOut);
        requireSimulationCondition(failures,
                                   airlessErosion.has_value() && airlessErosion->transportedCrustMassKilograms == 0.0 &&
                                       airlessResurfacingOut.cellStepErodedRockDepthMeters.empty() &&
                                       airlessResurfacingOut.cellStepSedimentBurialMeters.empty(),
                                   "Airless dry early-out clears erosion resurfacing output vectors cleanly");
        auto airlessWithOutput = airlessPlanet;
        auto airlessControl = airlessPlanet;
        const columnImpacts::ColumnImpactSurfaceResurfacing emptyResurfacingFromErosion{
            .cellStepErodedRockDepthMeters = airlessResurfacingOut.cellStepErodedRockDepthMeters,
            .cellStepSedimentBurialMeters = airlessResurfacingOut.cellStepSedimentBurialMeters,
        };
        const auto airlessAdvected = columnImpacts::advectAndRelaxColumnImpactCatalog(
            airlessWithOutput, airlessInterval, emptyResurfacingFromErosion);
        const auto airlessControlAdvected = columnImpacts::advectAndRelaxColumnImpactCatalog(
            airlessControl, airlessInterval, columnImpacts::ColumnImpactSurfaceResurfacing{});
        requireSimulationCondition(failures,
                                   airlessAdvected.has_value() && airlessControlAdvected.has_value() &&
                                       airlessWithOutput.impactCraters == airlessControl.impactCraters &&
                                       airlessWithOutput.impactCraters.macroCraters.size() == 2U &&
                                       airlessWithOutput.impactCraters.macroCraters[0U].degradationFraction < 1.0e-5F &&
                                       airlessWithOutput.impactCraters.macroCraters[0U].burialFillMeters == 0.0F,
                                   "Airless Moon/Mars world preserves macro and mesoscale craters bit-identically");
    }

    // 3. Direct multi-pass fluvial + glacial + coastal accumulation (verifying glacial workspace reset does not wipe
    //    fluvial resurfacing), exact mass/energy closure, and 1T == 4T bitwise parity.
    {
        planetColumns::PlanetParameters parameters{};
        parameters.seed = 42U;
        parameters.subdivisionLevel = 3U;
        parameters.mixingAmplitude = 0.0;
        parameters.uniformInsolationControl = false;
        parameters.enableAtmosphere = true;
        parameters.enableBiosphere = false;
        parameters.enableBolideBombardment = false;
        auto initialized = planetEvolution::initializePlanetColumns(parameters);
        requireSimulationCondition(failures, initialized.has_value(),
                                   "L3 planet initializes for multi-pass fluvial/glacial/coastal resurfacing test");
        if (!initialized) {
            return;
        }
        auto wetPlanet = std::move(*initialized);
        configureColdSolidPlanetColumns(wetPlanet, 0.0, 7'000.0, 288.0, 80'000.0);
        const auto& grid = *wetPlanet.grid;
        const std::uint32_t cellCount = wetPlanet.columnCount();
        std::uint32_t fluvialPeakCell = 0U;
        std::uint32_t glacialPeakCell = 1U;
        double maximumEquatorialCoordinateX = -2.0;
        double maximumPolarCoordinateY = -2.0;
        for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
            const auto& direction = grid.cellDirections[cellIndex];
            if (direction.coordinateX > maximumEquatorialCoordinateX) {
                maximumEquatorialCoordinateX = direction.coordinateX;
                fluvialPeakCell = cellIndex;
            }
            if (direction.coordinateY > maximumPolarCoordinateY) {
                maximumPolarCoordinateY = direction.coordinateY;
                glacialPeakCell = cellIndex;
            }
        }

        const auto configureCellCrust = [&](std::uint32_t cellIndex, double felsicThicknessMeters,
                                            double basaltThicknessMeters, double surfaceTemperatureKelvin,
                                            double waterDepthMeters, double brittleDamageValue) {
            const double areaSquareMeters = std::max(grid.cellAreasSquareMeters[cellIndex], 1.0);
            const double basaltMassKilograms =
                basaltThicknessMeters * areaSquareMeters * planetColumns::referenceBasaltDensityKilogramsPerCubicMeter;
            const double felsicMassKilograms =
                felsicThicknessMeters * areaSquareMeters * planetColumns::referenceFelsicDensityKilogramsPerCubicMeter;
            const double totalCrustMassKilograms = basaltMassKilograms + felsicMassKilograms;
            const double felsicFraction =
                totalCrustMassKilograms > 0.0 ? (felsicMassKilograms / totalCrustMassKilograms) : 0.0;
            const double bulkTemperatureKelvin = surfaceTemperatureKelvin + 200.0;
            wetPlanet.basaltMassKilograms[cellIndex] = basaltMassKilograms;
            wetPlanet.felsicMassKilograms[cellIndex] = felsicMassKilograms;
            wetPlanet.surfaceIronMassKilograms[cellIndex] = 0.0;
            planetColumns::seedColumnStratigraphyFromBulkScalars(wetPlanet, cellIndex);
            wetPlanet.relaxedCrustalMassPerAreaKilogramsPerSquareMeter[cellIndex] =
                totalCrustMassKilograms / areaSquareMeters;
            wetPlanet.crustTemperatureKelvin[cellIndex] = bulkTemperatureKelvin;
            wetPlanet.crustInternalEnergyJoules[cellIndex] =
                totalCrustMassKilograms *
                planetColumns::crustSpecificEnthalpyJoulesPerKilogram(bulkTemperatureKelvin, felsicFraction);
            wetPlanet.surfaceTemperatureKelvin[cellIndex] = surfaceTemperatureKelvin;
            wetPlanet.surfaceLiquidFraction[cellIndex] = 0.0;
            wetPlanet.brittleDamage[cellIndex] = brittleDamageValue;
            wetPlanet.waterMassKilograms[cellIndex] =
                waterDepthMeters * areaSquareMeters * planetColumns::referenceWaterDensityKilogramsPerCubicMeter;
            wetPlanet.surfaceIceMassKilograms[cellIndex] = 0.0;
            wetPlanet.surfaceIceFraction[cellIndex] = 0.0;
        };

        for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
            configureCellCrust(cellIndex, 0.0, 7'000.0, 288.0, 2'000.0, 0.05);
        }
        // Fluvial island: dry highland peak surrounded by lower dry 1-ring foothills bordering ocean.
        configureCellCrust(fluvialPeakCell, 36'000.0, 7'000.0, 290.0, 0.0, 0.60);
        for (std::uint8_t slot = 0U; slot < grid.cellPolygonVertexCounts[fluvialPeakCell]; ++slot) {
            const std::uint32_t neighborCell = grid.cellNeighborIndices[fluvialPeakCell][slot];
            configureCellCrust(neighborCell, 20'000.0, 7'000.0, 290.0, 0.0, 0.70);
        }
        // Polar glacial island: sub-freezing temperate glacier peak (T = 260 K < 263.15 K -> zero fluvial) ringed
        // by glacier-free dry foreland so glacial abrasion and moraine till burial are cleanly isolated.
        configureCellCrust(glacialPeakCell, 38'000.0, 7'000.0, 260.0, 0.0, 0.50);
        for (std::uint8_t slot = 0U; slot < grid.cellPolygonVertexCounts[glacialPeakCell]; ++slot) {
            const std::uint32_t neighborCell = grid.cellNeighborIndices[glacialPeakCell][slot];
            configureCellCrust(neighborCell, 20'000.0, 7'000.0, 260.0, 0.0, 0.25);
        }

        const double radiusMeters = wetPlanet.parameters.referenceRadiusMeters;
        const double surfaceAreaSquareMeters = 4.0 * std::numbers::pi * radiusMeters * radiusMeters;
        const double gravityMetersPerSecondSquared = wetPlanet.parameters.surfaceGravityMetersPerSecondSquared;
        double totalWaterMassKilograms = 0.0;
        for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
            totalWaterMassKilograms += wetPlanet.waterMassKilograms[cellIndex];
        }
        wetPlanet.atmosphere.atmosphericCarbonDioxideMassKilograms =
            (5'000.0 * surfaceAreaSquareMeters) / gravityMetersPerSecondSquared;
        wetPlanet.atmosphere.atmosphericNitrogenMassKilograms =
            (96'325.0 * surfaceAreaSquareMeters) / gravityMetersPerSecondSquared;
        wetPlanet.atmosphere.atmosphericWaterVaporMassKilograms = 0.0;
        wetPlanet.atmosphere.atmosphericSilicateVaporMassKilograms = 0.0;
        wetPlanet.atmosphere.condensedSurfaceWaterMassKilograms = 0.0;
        wetPlanet.atmosphere.crustCarbonateCarbonDioxideMassKilograms = 0.0;
        wetPlanet.atmosphere.volatileAndAtmosphereInternalEnergyJoules =
            columnAtmosphere::computeVolatileReservoirTargetEnergyJoules(wetPlanet.atmosphere, 288.0, 1600.0,
                                                                         totalWaterMassKilograms);
        columnAtmosphere::refreshDerivedAtmosphereState(wetPlanet.atmosphere, gravityMetersPerSecondSquared,
                                                        surfaceAreaSquareMeters, 288.0);
        planetColumns::computeColumnIsostasy(wetPlanet);

        static_cast<void>(wetPlanet.impactCraters.macroCraters.append(
            makeMacroCraterAtCell(grid, fluvialPeakCell, 12'000.0, 1'400.0, 400.0)));
        static_cast<void>(wetPlanet.impactCraters.macroCraters.append(
            makeMacroCraterAtCell(grid, glacialPeakCell, 12'000.0, 1'400.0, 400.0)));
        for (std::uint8_t slot = 0U; slot < grid.cellPolygonVertexCounts[glacialPeakCell]; ++slot) {
            const std::uint32_t terminusCell = grid.cellNeighborIndices[glacialPeakCell][slot];
            static_cast<void>(wetPlanet.impactCraters.macroCraters.append(
                makeMacroCraterAtCell(grid, terminusCell, 12'000.0, 1'400.0, 400.0)));
        }

        columnHydrosphere::HydrosphereErosionClimateContext multiPassClimate{};
        multiPassClimate.subBoilingMask.assign(cellCount, 1U);
        multiPassClimate.grossPrecipitationMetersPerSecond.assign(cellCount, 1.8 / chronology::secondsPerJulianYear);
        multiPassClimate.potentialEvaporationMetersPerSecond.assign(cellCount, 0.4 / chronology::secondsPerJulianYear);
        multiPassClimate.equilibriumSnowIceFraction.assign(cellCount, 0.0F);
        multiPassClimate.equilibriumGlacierFraction.assign(cellCount, 0.0F);
        multiPassClimate.snowfallMassBalanceMetersPerSecond.assign(cellCount, 0.0);
        multiPassClimate.equilibriumSnowIceFraction[glacialPeakCell] = 1.0F;
        multiPassClimate.equilibriumGlacierFraction[glacialPeakCell] = 1.0F;
        multiPassClimate.snowfallMassBalanceMetersPerSecond[glacialPeakCell] = 1.2 / chronology::secondsPerJulianYear;
        multiPassClimate.valid = true;

        const time::PhysicalInterval erosionInterval{
            .beginSeconds = time::ExactSeconds{0},
            .durationSeconds = time::ExactSeconds{5 * oneMillionYearsSeconds},
        };
        const auto beforeBalance = planetColumns::validateAndComputePlanetColumnBalance(wetPlanet);
        requireSimulationCondition(failures, beforeBalance.has_value(),
                                   "Pre-erosion multi-pass planet column balance validates");

        auto singleThreadPlanet = wetPlanet;
        auto fourThreadPlanet = wetPlanet;
        columnErosion::ColumnErosionSurfaceResurfacingOutput singleResurfacing{};
        columnErosion::ColumnErosionSurfaceResurfacingOutput parallelResurfacing{};
        core::WorkQueue fourThreadQueue(4U);

        const auto singleErosion = columnErosion::evolveColumnSurfaceErosion(
            singleThreadPlanet, erosionInterval, multiPassClimate, {}, nullptr, &singleResurfacing);
        const auto parallelErosion = columnErosion::evolveColumnSurfaceErosion(
            fourThreadPlanet, erosionInterval, multiPassClimate, {}, &fourThreadQueue, &parallelResurfacing);
        requireSimulationCondition(
            failures,
            singleErosion.has_value() && parallelErosion.has_value() &&
                singleErosion->fluvialTransportedCrustMassKilograms > 0.0 &&
                singleErosion->glacialTransportedCrustMassKilograms > 0.0 &&
                singleErosion->coastalTransportedCrustMassKilograms > 0.0,
            "Multi-pass erosion activates fluvial, glacial, and coastal transport simultaneously");

        if (beforeBalance && singleErosion && parallelErosion) {
            const auto conserved = planetColumns::verifyPlanetColumnStepFromBalance(*beforeBalance, singleThreadPlanet);
            requireSimulationCondition(failures, conserved.has_value(),
                                       "Multi-pass fluvial/glacial/coastal erosion conserves 100% of mass and energy");

            bool anyGlacialTerminusBuried = false;
            for (std::uint8_t slot = 0U; slot < grid.cellPolygonVertexCounts[glacialPeakCell]; ++slot) {
                const std::uint32_t terminusCell = grid.cellNeighborIndices[glacialPeakCell][slot];
                if (singleResurfacing.cellStepSedimentBurialMeters[terminusCell] > 0.0F) {
                    anyGlacialTerminusBuried = true;
                }
            }
            bool anyWetShelfBuried = false;
            for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
                if (singleThreadPlanet.waterMassKilograms[cellIndex] > 0.0 &&
                    singleResurfacing.cellStepSedimentBurialMeters[cellIndex] > 0.0F) {
                    anyWetShelfBuried = true;
                    break;
                }
            }
            requireSimulationCondition(
                failures,
                singleResurfacing.cellStepErodedRockDepthMeters.size() == cellCount &&
                    singleResurfacing.cellStepSedimentBurialMeters.size() == cellCount &&
                    singleResurfacing.cellStepErodedRockDepthMeters[fluvialPeakCell] > 0.0F &&
                    singleResurfacing.cellStepErodedRockDepthMeters[glacialPeakCell] > 0.0F &&
                    anyGlacialTerminusBuried && anyWetShelfBuried,
                "Multi-pass resurfacing preserves fluvial denudation across glacial reset and captures glacial & "
                "coastal burial");

            const bool resurfacingBitwiseEqual =
                singleResurfacing.cellStepErodedRockDepthMeters.size() ==
                    parallelResurfacing.cellStepErodedRockDepthMeters.size() &&
                singleResurfacing.cellStepSedimentBurialMeters.size() ==
                    parallelResurfacing.cellStepSedimentBurialMeters.size() &&
                std::memcmp(singleResurfacing.cellStepErodedRockDepthMeters.data(),
                            parallelResurfacing.cellStepErodedRockDepthMeters.data(), cellCount * sizeof(float)) == 0 &&
                std::memcmp(singleResurfacing.cellStepSedimentBurialMeters.data(),
                            parallelResurfacing.cellStepSedimentBurialMeters.data(), cellCount * sizeof(float)) == 0;
            requireSimulationCondition(failures, resurfacingBitwiseEqual,
                                       "1T == 4T bitwise parity holds on ColumnErosionSurfaceResurfacingOutput");

            const columnImpacts::ColumnImpactSurfaceResurfacing singleImpactInput{
                .cellStepErodedRockDepthMeters = singleResurfacing.cellStepErodedRockDepthMeters,
                .cellStepSedimentBurialMeters = singleResurfacing.cellStepSedimentBurialMeters,
            };
            const columnImpacts::ColumnImpactSurfaceResurfacing parallelImpactInput{
                .cellStepErodedRockDepthMeters = parallelResurfacing.cellStepErodedRockDepthMeters,
                .cellStepSedimentBurialMeters = parallelResurfacing.cellStepSedimentBurialMeters,
            };
            const auto singleImpacts = columnImpacts::advectAndRelaxColumnImpactCatalog(
                singleThreadPlanet, erosionInterval, singleImpactInput, nullptr, {}, nullptr);
            const auto parallelImpacts = columnImpacts::advectAndRelaxColumnImpactCatalog(
                fourThreadPlanet, erosionInterval, parallelImpactInput, nullptr, {}, &fourThreadQueue);
            bool anyTerminusCraterBuried = false;
            std::size_t survivingTerminusCraters = 0U;
            bool fluvialPeakCraterFound = false;
            bool glacialPeakCraterFound = false;
            bool fluvialPeakCraterDegraded = false;
            bool glacialPeakCraterDegraded = false;
            for (std::size_t index = 0U; index < singleThreadPlanet.impactCraters.macroCraters.size(); ++index) {
                const auto& crater = singleThreadPlanet.impactCraters.macroCraters[index];
                if (crater.hostCellIndex == fluvialPeakCell) {
                    fluvialPeakCraterFound = true;
                    fluvialPeakCraterDegraded = crater.degradationFraction > 0.0F;
                } else if (crater.hostCellIndex == glacialPeakCell) {
                    glacialPeakCraterFound = true;
                    glacialPeakCraterDegraded = crater.degradationFraction > 0.0F;
                } else {
                    ++survivingTerminusCraters;
                    if (crater.burialFillMeters > 0.0F) {
                        anyTerminusCraterBuried = true;
                    }
                }
            }
            const bool fluvialCraterAffected = !fluvialPeakCraterFound || fluvialPeakCraterDegraded;
            const bool glacialCraterAffected = !glacialPeakCraterFound || glacialPeakCraterDegraded;
            const std::size_t initialTerminusCraterCount = grid.cellPolygonVertexCounts[glacialPeakCell];
            const bool terminusCraterBuriedOrObliterated =
                anyTerminusCraterBuried || survivingTerminusCraters < initialTerminusCraterCount;
            const bool impactCatalogBitwiseEqual =
                singleImpacts.has_value() && parallelImpacts.has_value() &&
                singleThreadPlanet.impactCraters == fourThreadPlanet.impactCraters &&
                std::memcmp(singleThreadPlanet.impactCraters.cellImpactDegradation.data(),
                            fourThreadPlanet.impactCraters.cellImpactDegradation.data(),
                            cellCount * sizeof(float)) == 0 &&
                std::memcmp(singleThreadPlanet.impactCraters.cellImpactBurialDepthMeters.data(),
                            fourThreadPlanet.impactCraters.cellImpactBurialDepthMeters.data(),
                            cellCount * sizeof(float)) == 0;
            requireSimulationCondition(failures, fluvialCraterAffected,
                                       "Fluvial peak macro crater degrades or is erased under fluvial denudation");
            requireSimulationCondition(failures, glacialCraterAffected,
                                       "Glacial peak macro crater degrades or is erased under glacial abrasion");
            requireSimulationCondition(failures, terminusCraterBuriedOrObliterated,
                                       "Glacial terminus macro craters accumulate moraine sediment burial");
            requireSimulationCondition(failures, impactCatalogBitwiseEqual,
                                       "Fluvial/glacial denudation and sediment burial maintain exact 1T == 4T parity");
        }

        // 4. Full coupled advancePlanetColumns verification (eroded vs enableSurfaceErosion=false + 1T == 4T parity).
        auto coupledPlanet = wetPlanet;
        coupledPlanet.impactCraters.macroCraters.clear();
        for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
            coupledPlanet.impactCraters.cellImpactFluencePerSquareKilometer[cellIndex] = 0.005F;
            if (!(coupledPlanet.waterMassKilograms[cellIndex] > 0.0)) {
                static_cast<void>(coupledPlanet.impactCraters.macroCraters.append(
                    makeMacroCraterAtCell(grid, cellIndex, 10'000.0, 1'200.0, 350.0)));
            }
        }
        const time::PhysicalInterval coupledInterval{
            .beginSeconds = time::ExactSeconds{4'000 * oneMillionYearsSeconds},
            .durationSeconds = time::ExactSeconds{5 * oneMillionYearsSeconds},
        };
        const auto coupledSingle = planetEvolution::advancePlanetColumns(
            coupledPlanet, coupledInterval,
            planetEvolution::PlanetStepInputs{.workQueue = nullptr, .enableSurfaceErosion = true});
        const auto coupledParallel = planetEvolution::advancePlanetColumns(
            coupledPlanet, coupledInterval,
            planetEvolution::PlanetStepInputs{.workQueue = &fourThreadQueue, .enableSurfaceErosion = true});
        const auto coupledControl = planetEvolution::advancePlanetColumns(
            coupledPlanet, coupledInterval,
            planetEvolution::PlanetStepInputs{.workQueue = &fourThreadQueue, .enableSurfaceErosion = false});
        requireSimulationCondition(
            failures,
            coupledSingle.has_value() && coupledParallel.has_value() && coupledControl.has_value() &&
                coupledSingle->erosion.transportedCrustMassKilograms > 0.0,
            "Coupled advancePlanetColumns succeeds with active erosion and exact balance closure");
        if (coupledSingle && coupledParallel && coupledControl) {
            const auto sumSurvivingMacroReliefMeters = [](const crustalImpacts::ImpactCraterCatalog& catalog) {
                double totalResidualReliefMeters = 0.0;
                for (std::size_t index = 0U; index < catalog.macroCraters.size(); ++index) {
                    totalResidualReliefMeters +=
                        columnImpacts::computeResidualMacroCraterReliefMeters(catalog.macroCraters[index]);
                }
                return totalResidualReliefMeters;
            };
            const auto sumCellResurfacingSignal = [&](const crustalImpacts::ImpactCraterCatalog& catalog) {
                double totalSignal = 0.0;
                for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
                    totalSignal += static_cast<double>(catalog.cellImpactDegradation[cellIndex]) +
                                   1.0e-3 * static_cast<double>(catalog.cellImpactBurialDepthMeters[cellIndex]);
                }
                return totalSignal;
            };
            const double erodedResidualRelief = sumSurvivingMacroReliefMeters(coupledSingle->columns.impactCraters);
            const double controlResidualRelief = sumSurvivingMacroReliefMeters(coupledControl->columns.impactCraters);
            const double erodedCellSignal = sumCellResurfacingSignal(coupledSingle->columns.impactCraters);
            const double controlCellSignal = sumCellResurfacingSignal(coupledControl->columns.impactCraters);
            const bool coupledParityExact =
                coupledSingle->columns.impactCraters == coupledParallel->columns.impactCraters &&
                std::memcmp(coupledSingle->columns.impactCraters.cellImpactDegradation.data(),
                            coupledParallel->columns.impactCraters.cellImpactDegradation.data(),
                            cellCount * sizeof(float)) == 0 &&
                std::memcmp(coupledSingle->columns.impactCraters.cellImpactBurialDepthMeters.data(),
                            coupledParallel->columns.impactCraters.cellImpactBurialDepthMeters.data(),
                            cellCount * sizeof(float)) == 0;
            requireSimulationCondition(
                failures,
                erodedResidualRelief < controlResidualRelief && erodedCellSignal > controlCellSignal &&
                    coupledParityExact,
                "Coupled advancePlanetColumns erodes/buries wet-planet craters over control with 1T == 4T parity");
        }
    }
}

void checkAiryCompensatedResolvedBasinExcavationDepth(int& failures) {
    planetColumns::PlanetParameters parameters{};
    parameters.seed = 42U;
    parameters.subdivisionLevel = 5U; // ~224 km spacing -> 48 km bolide resolves ~520 km basin cleanly
    parameters.mixingAmplitude = 0.0;
    parameters.uniformInsolationControl = true;
    parameters.enableAtmosphere = false;
    auto state = planetEvolution::initializePlanetColumns(parameters);
    requireSimulationCondition(failures, state.has_value(), "L5 continental planet initializes for Airy basin check");
    if (!state) {
        return;
    }
    configureColdSolidPlanetColumns(*state, 35'000.0, 7'000.0, 290.0, 100'000.0);
    const auto beforeState = *state;
    const std::uint32_t targetCell = 0U;
    const double initialElevationMeters = state->elevationMeters[targetCell];
    const double initialCrustThicknessMeters =
        state->felsicThicknessMeters[targetCell] + state->basaltThicknessMeters[targetCell];
    const auto species = crustalImpacts::resolveBolideSpeciesCatalog(thermodynamics::defaultComponentLaws());
    const double radiusMeters = state->parameters.referenceRadiusMeters;
    const double gravity = state->parameters.surfaceGravityMetersPerSecondSquared;
    const double escapeSpeed = std::sqrt(2.0 * gravity * radiusMeters);
    const double cellSpacing =
        radiusMeters * std::sqrt((4.0 * std::numbers::pi) / static_cast<double>(state->columnCount()));

    constexpr double bolideDiameterMeters = 48'000.0;
    const double bolideMass = species.silicateChondriticDensityKilogramsPerCubicMeter * (std::numbers::pi / 6.0) *
                              std::pow(bolideDiameterMeters, 3);
    const crustalImpacts::PhysicalBolideImpactEvent bolide{
        .impactTimeSeconds = 1'000.0,
        .impactWholeSeconds = 1'000LL,
        .impactDirectionUnit = state->grid->cellDirections[targetCell],
        .projectileMassKilograms = bolideMass,
        .projectileDensityKilogramsPerCubicMeter = species.silicateChondriticDensityKilogramsPerCubicMeter,
        .projectileSpeciesKey = species.silicateChondriticSpeciesKey,
        .impactSpeedMetersPerSecond = 20'000.0,
        .impactAngleRadians = 0.25 * std::numbers::pi,
        .kineticEnergyJoules = 0.5 * bolideMass * 20'000.0 * 20'000.0,
    };
    columnImpacts::ColumnImpactApplicationWorkspace workspace{};
    columnImpacts::ColumnImpactStepSummary summary{};
    auto applied = columnImpacts::applyBolideImpactToColumns(*state, bolide, species, escapeSpeed, cellSpacing,
                                                             workspace, summary);
    if (applied) {
        commitSummaryLedgers(*state, summary);
    }
    planetColumns::computeColumnIsostasy(*state);
    const double postIsostasyElevationDropMeters = initialElevationMeters - state->elevationMeters[targetCell];
    const double removedCrustThicknessMeters = initialCrustThicknessMeters - (state->felsicThicknessMeters[targetCell] +
                                                                              state->basaltThicknessMeters[targetCell]);
    const double area = std::max(state->grid->cellAreasSquareMeters[targetCell], 1.0);
    const double postImpactCrustMassPerArea =
        (state->basaltMassKilograms[targetCell] + state->felsicMassKilograms[targetCell] +
         state->surfaceIronMassKilograms[targetCell]) /
        area;
    const double relaxedMassDeltaRatio =
        std::abs(state->relaxedCrustalMassPerAreaKilogramsPerSquareMeter[targetCell] - postImpactCrustMassPerArea) /
        std::max(postImpactCrustMassPerArea, 1.0);
    const auto verified = planetColumns::verifyPlanetColumnStep(beforeState, *state);
    // Re-equilibrate a copy's transient impact shock heat back to ambient temperatures to isolate the permanent
    // Airy-compensated crustal basin depth from transient impact-melt thermal buoyancy.
    auto cooledState = *state;
    cooledState.mantleTemperatureKelvin[targetCell] = 1600.0;
    cooledState.crustTemperatureKelvin[targetCell] = 290.0 + 250.0;
    cooledState.surfaceTemperatureKelvin[targetCell] = 290.0;
    cooledState.surfaceLiquidFraction[targetCell] = 0.0;
    planetColumns::computeColumnIsostasy(cooledState);
    const double cooledElevationDropMeters = initialElevationMeters - cooledState.elevationMeters[targetCell];
    if (currentTest.verbose) {
        std::printf("  [AiryBasin] basins=%llu immediateDrop=%.1f m cooledDrop=%.1f m removedCrust=%.1f m "
                    "relaxedRatio=%.3e ver=%d\n",
                    static_cast<unsigned long long>(summary.resolvedBasinCount), postIsostasyElevationDropMeters,
                    cooledElevationDropMeters, removedCrustThicknessMeters, relaxedMassDeltaRatio,
                    verified.has_value() ? 1 : 0);
    }
    // Airy compensation factor for felsic crust on mantle is rho_m / (rho_m - rho_f) ~= 5.5, so crustal thinning must
    // match ~5.5x the permanent cooled depression depth while closing all conservation ledgers.
    requireSimulationCondition(
        failures,
        applied.has_value() && verified.has_value() && summary.resolvedBasinCount == 1U &&
            cooledElevationDropMeters > 1'000.0 && removedCrustThicknessMeters > 4.0 * cooledElevationDropMeters &&
            removedCrustThicknessMeters < 7.0 * cooledElevationDropMeters && relaxedMassDeltaRatio < 0.05,
        "Airy-compensated resolved basin excavation accounts for (1 - rho_c / rho_m) and preserves basin relief after "
        "isostasy with exact step conservation");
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
    checkCraterAftermathMorphologyVolumeAndGardenedRegolith(failures);
    checkWithheldCraterAftermathValidationAndSensitivity(failures);
    checkRegionalImpactCraterSetExactParityAcrossShearedAndFloodedRegimes(failures);
    checkGardenedRegolithThreadLocalRadiusShiftParity(failures);
    checkGardenedRegolithCubeSphereCornerIsotropy(failures);
    checkGardenedRegolithTectonicShearIsotropyAndContinuity(failures);
    checkBatchCImpactsEnergyVolatileBasinsPerBandAdvectionAndRheology(failures);
    checkDeformedPlateMesoscaleContinuityAndParity(failures);
    checkAtmosphericAndDegradationGardenedRegolithSuppression(failures);
    checkSurfaceErosionAndSedimentBurialCraterCoupling(failures);
    checkAiryCompensatedResolvedBasinExcavationDepth(failures);
    return failures;
}

} // namespace derivean::simulation::test
