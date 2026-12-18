// Cohesive first-class history, impact catalog, and crustal provenance core tests (~450 lines):
// checks > 9,000 macro craters without truncation, epoch-shift accuracy < 1e-12, cohort mass
// conservation < 1e-13 across all crustal operators, and Seed 42 bitwise observer independence.
#include "SimulationTestSupport.hpp"
#include "history/HistoryArenaAndLedgerTests.hpp"

#include "chronology/constant/JulianTime.hpp"
#include "crustal-impacts/fn/EvolveCrustalImpacts.hpp"
#include "crustal-surface/fn/AdvectCrustalStratigraphy.hpp"
#include "crustal-surface/fn/ApplyConvergentSubductionAndArcs.hpp"
#include "crustal-surface/fn/ApplyStratigraphicPetrology.hpp"
#include "crustal-surface/fn/InitializeCrustalSurface.hpp"
#include "crustal-surface/fn/SolveCrustalChannelFlow.hpp"
#include "crustal-surface/fn/TransportCrustalProvenance.hpp"
#include "crustal-tectonics/fn/EvolveConvectionAndTectonics.hpp"
#include "planet-initialization/fn/InitializePlanet.hpp"
#include "radial-mechanics/fn/EvolveRadialMechanics.hpp"
#include "sample-time/schema/PhysicalInterval.hpp"
#include "spherical-multigrid/fn/AcquireSphericalGridHierarchy.hpp"
#include "surface-flow/fn/EvolvePlanetSurfaceFlow.hpp"
#include "thermal-evolution/fn/EvaluateSurfaceLidBalance.hpp"
#include "thermal-evolution/fn/EvolveThermalState.hpp"
#include "thermodynamics/constant/ComponentKeys.hpp"
#include "thermodynamics/fn/ComponentLaws.hpp"
#include "vector/fn/Vector3DoubleOperations.hpp"
#include "work-queue/service/WorkQueue.hpp"

#include <cmath>
#include <cstdint>
#include <cstdio>
#include <numbers>
#include <optional>
#include <vector>

namespace derivean::simulation::test {
namespace {

bool compareCrustalPhysicalStateBitwise(const crustalSurface::CrustalSurfaceState& left,
                                        const crustalSurface::CrustalSurfaceState& right) noexcept {
    return left.subdivisionLevel == right.subdivisionLevel &&
           left.mantleSubdivisionLevel == right.mantleSubdivisionLevel && left.cellCount == right.cellCount &&
           left.revision == right.revision && left.planetRadiusMeters == right.planetRadiusMeters &&
           left.platenessMetric == right.platenessMetric &&
           left.rigidInteriorAreaFraction == right.rigidInteriorAreaFraction &&
           left.layerThicknessMeters == right.layerThicknessMeters &&
           left.layerPrimarySpeciesKeys == right.layerPrimarySpeciesKeys &&
           left.layerSecondarySpeciesKeys == right.layerSecondarySpeciesKeys &&
           left.layerSecondaryFractionBytes == right.layerSecondaryFractionBytes &&
           left.layerMultiSpeciesInventories == right.layerMultiSpeciesInventories &&
           left.surfaceElevationMeters == right.surfaceElevationMeters &&
           left.plateVelocityEastMetersPerSecond == right.plateVelocityEastMetersPerSecond &&
           left.plateVelocityNorthMetersPerSecond == right.plateVelocityNorthMetersPerSecond &&
           left.plasticDamage == right.plasticDamage &&
           left.strainRateInvariantPerSecond == right.strainRateInvariantPerSecond &&
           left.surfaceSkinTemperatureKelvin == right.surfaceSkinTemperatureKelvin &&
           left.emplacedSurfaceFluidThicknessMeters == right.emplacedSurfaceFluidThicknessMeters &&
           left.surfaceFluidHeatFluxWattsPerSquareMeter == right.surfaceFluidHeatFluxWattsPerSquareMeter &&
           left.thermalLithosphereThicknessMeters == right.thermalLithosphereThicknessMeters &&
           left.depletedMantleKeelThicknessMeters == right.depletedMantleKeelThicknessMeters &&
           left.boundWaterMassPerSquareMeter == right.boundWaterMassPerSquareMeter &&
           left.totalDegassedWaterMassKilograms == right.totalDegassedWaterMassKilograms &&
           left.totalMantleRecycledWaterMassKilograms == right.totalMantleRecycledWaterMassKilograms &&
           left.subductedSlabNegativeBuoyancyKilogramsPerSquareMeter ==
               right.subductedSlabNegativeBuoyancyKilogramsPerSquareMeter &&
           left.subductedSlabPullDirectionEast == right.subductedSlabPullDirectionEast &&
           left.subductedSlabPullDirectionNorth == right.subductedSlabPullDirectionNorth &&
           left.pendingMobileSurfaceFluid == right.pendingMobileSurfaceFluid &&
           left.impactCatalog == right.impactCatalog;
}

void checkImpactCraterCatalogRetainsOverNineThousandCraters(int& failures) {
    using namespace derivean::simulation::crustalImpacts;
    const auto hierarchy = sphericalMultigrid::acquireSphericalGridHierarchy(2U);
    requireSimulationCondition(failures, hierarchy && !hierarchy->gridsByLevel.empty(),
                               "Voronoi L=2 grid acquires for > 9,000 macro crater catalog check");
    if (!hierarchy || hierarchy->gridsByLevel.empty()) {
        return;
    }
    const auto& surfaceGrid = *hierarchy->gridsByLevel.back();
    const std::uint32_t cellCount = surfaceGrid.totalCellCount;

    constexpr std::uint32_t injectedCraterCount = 9'200U;
    std::vector<PhysicalBolideImpactEvent> injectedBolides;
    injectedBolides.reserve(injectedCraterCount);
    const double projectileDiameterMeters = 650.0;
    const double projectileDensity = 3300.0;
    const double projectileMass = projectileDensity * (std::numbers::pi / 6.0) * projectileDiameterMeters *
                                  projectileDiameterMeters * projectileDiameterMeters;
    const double impactSpeed = 18'000.0;
    const double kineticEnergy = 0.5 * projectileMass * impactSpeed * impactSpeed;
    for (std::uint32_t index = 0U; index < injectedCraterCount; ++index) {
        const std::uint32_t targetCell = index % cellCount;
        injectedBolides.push_back(PhysicalBolideImpactEvent{
            .impactTimeSeconds = 100.0 + static_cast<double>(index) * 10.0,
            .impactDirectionUnit = surfaceGrid.cellDirections[targetCell],
            .projectileMassKilograms = projectileMass,
            .projectileDensityKilogramsPerCubicMeter = projectileDensity,
            .projectileSpeciesKey = static_cast<std::uint8_t>(thermodynamics::forsteriteComponent),
            .impactSpeedMetersPerSecond = impactSpeed,
            .impactAngleRadians = 0.25 * std::numbers::pi,
            .impactAzimuthRadians = 0.0,
            .kineticEnergyJoules = kineticEnergy,
        });
    }

    const std::vector<float> coldSkinTemperatures(cellCount, 280.0F);
    const std::vector<double> solidusTemperatures(cellCount, 1350.0);
    const std::vector<double> liquidusTemperatures(cellCount, 1550.0);
    const std::vector<double> gravities(cellCount, 9.81);
    const std::vector<double> densities(cellCount, 2950.0);
    const std::vector<double> specificHeats(cellCount, 1200.0);
    const std::vector<double> latentHeats(cellCount, 5.0e5);
    const std::vector<double> cohesions(cellCount, 20.0e6);
    const std::vector<double> lithosphereThicknesses(cellCount, 40'000.0);
    const std::vector<double> fluidMobilities(cellCount, 0.0);
    const std::vector<float> zeroFloats(cellCount, 0.0F);

    history::CausalHistoryLedger ledger;
    ImpactCraterCatalog catalog{};
    catalog.bombardmentSeed = 0x123456789ABCDEF0ULL;

    CrustalImpactEvolutionInputs inputs{
        .planetRadiusMeters = 6.371e6,
        .stepDurationSeconds = 1.0e6 * chronology::secondsPerJulianYear,
        .escapeVelocityMetersPerSecond = 11'186.0,
        .surfaceSkinTemperatureKelvin = coldSkinTemperatures,
        .structuralCrustSolidusTemperatureKelvin = solidusTemperatures,
        .structuralCrustLiquidusTemperatureKelvin = liquidusTemperatures,
        .surfaceGravityMetersPerSecondSquared = gravities,
        .targetRockDensityKilogramsPerCubicMeter = densities,
        .targetSpecificHeatJoulesPerKilogramKelvin = specificHeats,
        .targetLatentHeatJoulesPerKilogram = latentHeats,
        .targetCohesionPascals = cohesions,
        .lithosphereThicknessMeters = lithosphereThicknesses,
        .surfaceFluidMobilityFactors = fluidMobilities,
        .plateVelocityEastMetersPerSecond = zeroFloats,
        .plateVelocityNorthMetersPerSecond = zeroFloats,
        .strainRateInvariantPerSecond = zeroFloats,
        .plasticDamage = zeroFloats,
        .stepDepositedSurfaceFluidThicknessMeters = zeroFloats,
        .explicitInjectedBolides = injectedBolides,
        .enableBackgroundBolideFlux = false,
        .bakedResolutionDiameterFactor = 100.0,
        .historyLedger = &ledger,
        .historyRunIdentifier = 42U,
        .historyPublishSequence = 1U,
    };

    const auto summary = evolveCrustalImpacts(surfaceGrid, inputs, catalog);
    const bool hasCausalLink =
        !catalog.macroCraters.empty() &&
        catalog.macroCraters[0U].historyEventIdentifier != history::invalidHistoryEventIdentifier &&
        catalog.macroCraters[0U].causeEventIdentifier != history::invalidHistoryEventIdentifier &&
        ledger.collectCausalAncestors(catalog.macroCraters[0U].historyEventIdentifier).size() == 1U;
    requireSimulationCondition(failures,
                               catalog.macroCraters.size() == injectedCraterCount &&
                                   summary.survivingMacroCraterCount == injectedCraterCount &&
                                   summary.evictedAndBakedMacroCraterCount == 0U && hasCausalLink,
                               "ImpactCraterCatalog retains > 9,000 surviving macro craters without 8192 truncation "
                               "and links bolide->crater causal IDs");
}

void checkProvenanceEpochShiftAndCohortConservation(int& failures) {
    using namespace derivean::simulation::crustalSurface;
    const double millionYearSeconds = 1.0e6 * chronology::secondsPerJulianYear;
    const double billionYearSeconds = 1.0e9 * chronology::secondsPerJulianYear;

    // 1. Exact epoch-shift accuracy (< 1e-12) across 4.568 Gyr.
    CrustalProvenanceState epochState{};
    epochState.cellCount = 2U;
    epochState.referenceEpochSeconds = 0.0;
    epochState.currentElapsedSeconds = 4.568 * billionYearSeconds;
    epochState.extractionMassKilograms.assign(2U, 0.0);
    epochState.extractionFirstTimeMomentKilogramSeconds.assign(2U, 0.0);
    epochState.extractionSecondTimeMomentKilogramSecondsSquared.assign(2U, 0.0);
    epochState.crystallizationFirstTimeMomentKilogramSeconds.assign(2U, 0.0);
    epochState.crystallizationSecondTimeMomentKilogramSecondsSquared.assign(2U, 0.0);
    epochState.lastExposureTimeSeconds.assign(2U, 0.0);

    const std::array<double, 4U> injectionTimes{0.0, 50.0 * millionYearSeconds, 250.0 * millionYearSeconds,
                                                1.2 * billionYearSeconds};
    const std::array<double, 4U> injectionMasses{2.0e15, 3.0e15, 5.0e15, 4.0e15};
    double totalMass = 0.0;
    double weightedTime = 0.0;
    for (std::size_t index = 0U; index < injectionTimes.size(); ++index) {
        injectMantleExtractionProvenance(epochState, 0U, injectionMasses[index], injectionTimes[index]);
        totalMass += injectionMasses[index];
        weightedTime += injectionMasses[index] * injectionTimes[index];
    }
    const double exactMeanTime = weightedTime / totalMass;
    double exactVariance = 0.0;
    for (std::size_t index = 0U; index < injectionTimes.size(); ++index) {
        const double delta = injectionTimes[index] - exactMeanTime;
        exactVariance += (injectionMasses[index] / totalMass) * delta * delta;
    }
    const double exactMeanAge = epochState.currentElapsedSeconds - exactMeanTime;

    shiftCrustalProvenanceReferenceEpoch(epochState, 500.0 * millionYearSeconds);
    shiftCrustalProvenanceReferenceEpoch(epochState, 2.5 * billionYearSeconds);
    shiftCrustalProvenanceReferenceEpoch(epochState, 4.568 * billionYearSeconds);

    const double shiftedMeanAge = computeCellMeanExtractionAgeSeconds(epochState, 0U);
    const double shiftedVariance = computeCellExtractionAgeVarianceSecondsSquared(epochState, 0U);
    const double meanRelativeError = std::abs(shiftedMeanAge - exactMeanAge) / std::max(exactMeanAge, 1.0);
    const double varianceRelativeError = std::abs(shiftedVariance - exactVariance) / std::max(exactVariance, 1.0);
    requireSimulationCondition(failures, meanRelativeError < 1.0e-12 && varianceRelativeError < 1.0e-12,
                               "CrustalProvenanceState epoch shift preserves mean age and variance to < 1e-12");

    // 2. Exact cohort mass conservation (< 1e-13) across flux transport, subduction+arcs, and petrology exits.
    CrustalProvenanceState conservationState{};
    conservationState.cellCount = 6U;
    conservationState.referenceEpochSeconds = 0.0;
    conservationState.currentElapsedSeconds = 200.0 * millionYearSeconds;
    conservationState.extractionMassKilograms = {1.0e16, 2.0e16, 1.5e16, 3.0e16, 0.8e16, 1.2e16};
    conservationState.extractionFirstTimeMomentKilogramSeconds.assign(6U, 0.0);
    conservationState.extractionSecondTimeMomentKilogramSecondsSquared.assign(6U, 0.0);
    conservationState.crystallizationFirstTimeMomentKilogramSeconds.assign(6U, 0.0);
    conservationState.crystallizationSecondTimeMomentKilogramSecondsSquared.assign(6U, 0.0);
    conservationState.lastExposureTimeSeconds.assign(6U, 0.0);

    const std::vector<double> initialCohortZero{1.0e16, 1.0e16, 0.0, 0.5e16, 0.0, 0.0};
    const std::vector<double> initialCohortOne{0.0, 0.5e16, 1.5e16, 1.0e16, 0.8e16, 0.6e16};
    const std::uint32_t cohortZero = registerProvenanceCohort(conservationState, initialCohortZero);
    const std::uint32_t cohortOne = registerProvenanceCohort(conservationState, initialCohortOne);
    const double expectedMassZero = 2.5e16;
    const double expectedMassOne = 4.4e16;

    // Conservative flux step (2 incoming fluxes per cell max): 0->1 (3e15), 1->2 (4e15), 3->4 (6e15), 5->0 (2e15).
    const std::vector<double> donorOutflows{3.0e15, 4.0e15, 0.0, 6.0e15, 0.0, 2.0e15};
    const std::vector<std::uint8_t> incomingCounts{1U, 1U, 1U, 0U, 1U, 0U};
    std::vector<ProvenanceIncomingCellFlux> incomingFluxes(12U);
    incomingFluxes[0U * 2U] = {.donorCellIndex = 5U, .massKilograms = 2.0e15};
    incomingFluxes[1U * 2U] = {.donorCellIndex = 0U, .massKilograms = 3.0e15};
    incomingFluxes[2U * 2U] = {.donorCellIndex = 1U, .massKilograms = 4.0e15};
    incomingFluxes[4U * 2U] = {.donorCellIndex = 3U, .massKilograms = 6.0e15};
    transportProvenanceAlongApprovedFluxes(conservationState, donorOutflows, incomingCounts, incomingFluxes, 2U);

    // Subduction + arc transfer from cell 1 (recycled + 2 arc targets) and cell 2.
    ProvenanceSubductionArcTransfer subductionOne{
        .sourceCellIndex = 1U,
        .recycledToMantleMassKilograms = 5.0e15,
        .arcTargetCount = 2U,
    };
    subductionOne.arcTargetCells[0] = 3U;
    subductionOne.arcTargetCells[1] = 4U;
    subductionOne.arcTargetMassesKilograms[0] = 0.8e15;
    subductionOne.arcTargetMassesKilograms[1] = 0.7e15;
    const std::array<ProvenanceSubductionArcTransfer, 1U> subductionTransfers{subductionOne};
    applyProvenanceSubductionAndArcTransfers(conservationState, subductionTransfers, 200.0 * millionYearSeconds);

    // Petrology events: metamorphism non-buoyant conversion + anatexis + delamination + thermal ablation.
    const std::array<ProvenanceCellPetrologyEvent, 2U> petrologyEvents{{
        {.cellIndex = 3U,
         .delaminatedMassKilograms = 4.0e15,
         .ablatedMassKilograms = 1.5e15,
         .anatecticMeltMassKilograms = 2.0e15,
         .convertedNonBuoyantMassKilograms = 3.0e15},
        {.cellIndex = 4U,
         .delaminatedMassKilograms = 1.0e15,
         .ablatedMassKilograms = 0.5e15,
         .anatecticMeltMassKilograms = 0.0,
         .convertedNonBuoyantMassKilograms = 0.5e15},
    }};
    applyProvenancePetrologyEvents(conservationState, petrologyEvents, 200.0 * millionYearSeconds);

    const double accountedZero = computeCohortTotalAccountedMassKilograms(conservationState, cohortZero);
    const double accountedOne = computeCohortTotalAccountedMassKilograms(conservationState, cohortOne);
    const double relativeErrorZero = std::abs(accountedZero - expectedMassZero) / expectedMassZero;
    const double relativeErrorOne = std::abs(accountedOne - expectedMassOne) / expectedMassOne;
    requireSimulationCondition(failures,
                               relativeErrorZero < 1.0e-13 && relativeErrorOne < 1.0e-13 &&
                                   conservationState.subductedToMantleMassKilograms[cohortZero] > 0.0 &&
                                   conservationState.delaminatedToMantleMassKilograms[cohortZero] > 0.0 &&
                                   conservationState.ablatedMassKilograms[cohortZero] > 0.0 &&
                                   conservationState.petrologyConvertedNonBuoyantMassKilograms[cohortZero] > 0.0,
                               "CrustalProvenanceState conserves cohort mass to < 1e-13 across flux, subduction, "
                               "delamination, ablation, and petrology ledgers");
}

void checkSeed42ObserverIndependence(int& failures) {
    planetInitialization::PlanetInitializationConfiguration initializationConfiguration{};
    initializationConfiguration.seed = 42U;
    initializationConfiguration.subdivisionLevel = 2U;
    initializationConfiguration.radialLayerCount = 8U;
    auto initialized = planetInitialization::initializePlanet(initializationConfiguration);
    requireSimulationCondition(failures, initialized.has_value(), "Seed 42 observer-independence planet initializes");
    if (!initialized) {
        return;
    }

    const auto laws = thermodynamics::defaultComponentLaws();
    const auto thermalConfiguration = thermalEvolution::makeDefaultThermalStepConfiguration();
    const auto radialConfiguration = radialMechanics::makeDefaultRadialMechanicsConfiguration();
    const auto tectonicsConfiguration = crustalTectonics::makeDefaultCrustalTectonicsConfiguration();
    const auto surfaceFlowConfiguration = surfaceFlow::makeDefaultPlanetSurfaceFlowConfiguration();
    const auto initialSkinTemperatures = thermalEvolution::computeColumnRadiatingSurfaceTemperaturesKelvin(
        *initialized->matter->fields, initialized->material, laws, time::ExactSeconds{0}, thermalConfiguration);
    auto initialCrustal = crustalSurface::initializeCrustalSurface(*initialized->matter->fields, initialized->material,
                                                                   laws, initialSkinTemperatures);
    requireSimulationCondition(failures, initialCrustal.has_value(), "Seed 42 crustal surface initializes");
    if (!initialCrustal) {
        return;
    }

    struct Seed42RunOutcome {
        world::MaterialFields fields;
        crustalSurface::CrustalSurfaceState crustalSurface;
        std::vector<double> initialCohortMasses;
    };

    enum class ProvenanceMode { Empty, MomentsOnly, ActiveCohorts };
    const auto runSeed42Steps = [&](ProvenanceMode mode) -> std::optional<Seed42RunOutcome> {
        core::WorkQueue workQueue(2U);
        world::MaterialFields fields = *initialized->matter->fields;
        std::vector<thermodynamics::ThermodynamicState> states = initialized->material;
        crustalSurface::CrustalSurfaceState surfaceState = *initialCrustal;
        std::vector<double> initialCohortMasses;

        if (mode == ProvenanceMode::Empty) {
            surfaceState.provenanceState = {};
        } else if (mode == ProvenanceMode::ActiveCohorts) {
            const std::uint32_t surfaceCellCount = surfaceState.cellCount;
            std::vector<double> northernCohort(surfaceCellCount, 0.0);
            std::vector<double> southernCohort(surfaceCellCount, 0.0);
            double northernTotal = 0.0;
            double southernTotal = 0.0;
            for (std::uint32_t cellIndex = 0U; cellIndex < surfaceCellCount; ++cellIndex) {
                const double cellMass =
                    std::max(surfaceState.provenanceState.extractionMassKilograms[cellIndex], 1.0e14);
                surfaceState.provenanceState.extractionMassKilograms[cellIndex] = cellMass;
                if ((cellIndex & 1U) == 0U) {
                    northernCohort[cellIndex] = cellMass;
                    northernTotal += cellMass;
                } else {
                    southernCohort[cellIndex] = cellMass;
                    southernTotal += cellMass;
                }
            }
            static_cast<void>(crustalSurface::registerProvenanceCohort(surfaceState.provenanceState, northernCohort));
            static_cast<void>(crustalSurface::registerProvenanceCohort(surfaceState.provenanceState, southernCohort));
            initialCohortMasses = {northernTotal, southernTotal};
        }

        std::optional<crustalTectonics::PlanetaryMorphologyMemory> morphologyMemory;
        const std::int64_t stepDurationSeconds = static_cast<std::int64_t>(5.0e6 * chronology::secondsPerJulianYear);
        const std::int64_t halfDurationSeconds = stepDurationSeconds / 2;

        for (std::uint32_t step = 0U; step < 3U; ++step) {
            const std::int64_t beginSeconds = static_cast<std::int64_t>(step) * stepDurationSeconds;
            const time::PhysicalInterval firstHalf{time::ExactSeconds{beginSeconds},
                                                   time::ExactSeconds{halfDurationSeconds}};
            const time::PhysicalInterval fullInterval{time::ExactSeconds{beginSeconds},
                                                      time::ExactSeconds{stepDurationSeconds}};
            const time::PhysicalInterval secondHalf{time::ExactSeconds{beginSeconds + halfDurationSeconds},
                                                    time::ExactSeconds{stepDurationSeconds - halfDurationSeconds}};

            auto thermalFirst = thermalEvolution::evolveThermalState(fields, states, firstHalf, laws,
                                                                     thermalConfiguration, {}, &workQueue);
            if (!thermalFirst) {
                return std::nullopt;
            }
            auto radialResult = radialMechanics::evolveRadialMechanics(
                thermalFirst->fields, thermalFirst->states, fullInterval, laws, radialConfiguration, {}, &workQueue);
            if (!radialResult) {
                return std::nullopt;
            }
            auto tectonicsResult = crustalTectonics::evolveConvectionAndTectonics(
                radialResult->fields, radialResult->states, fullInterval, laws, tectonicsConfiguration, {}, &workQueue,
                morphologyMemory ? &(*morphologyMemory) : nullptr, &surfaceState);
            if (!tectonicsResult) {
                return std::nullopt;
            }
            auto flowResult =
                surfaceFlow::evolvePlanetSurfaceFlow(tectonicsResult->fields, tectonicsResult->states, fullInterval,
                                                     laws, surfaceFlowConfiguration, {}, &workQueue);
            if (!flowResult) {
                return std::nullopt;
            }
            auto thermalSecond = thermalEvolution::evolveThermalState(
                flowResult->fields, flowResult->states, secondHalf, laws, thermalConfiguration, {}, &workQueue);
            if (!thermalSecond) {
                return std::nullopt;
            }
            fields = std::move(thermalSecond->fields);
            states = std::move(thermalSecond->states);
            surfaceState = std::move(tectonicsResult->crustalSurface);
            morphologyMemory = std::move(tectonicsResult->morphologyMemory);
        }
        return Seed42RunOutcome{
            .fields = std::move(fields),
            .crustalSurface = std::move(surfaceState),
            .initialCohortMasses = std::move(initialCohortMasses),
        };
    };

    const auto emptyRun = runSeed42Steps(ProvenanceMode::Empty);
    const auto cohortsOffRun = runSeed42Steps(ProvenanceMode::MomentsOnly);
    const auto cohortsOnRun = runSeed42Steps(ProvenanceMode::ActiveCohorts);
    requireSimulationCondition(failures, emptyRun.has_value() && cohortsOffRun.has_value() && cohortsOnRun.has_value(),
                               "Seed 42 multi-step observer-independence runs complete");
    if (!emptyRun || !cohortsOffRun || !cohortsOnRun) {
        return;
    }

    const bool fieldsIdenticalOffVsOn =
        cohortsOffRun->fields.internalEnergyJoules == cohortsOnRun->fields.internalEnergyJoules &&
        cohortsOffRun->fields.surfaceRadiusMeters == cohortsOnRun->fields.surfaceRadiusMeters &&
        cohortsOffRun->fields.components == cohortsOnRun->fields.components;
    const bool fieldsIdenticalEmptyVsOn =
        emptyRun->fields.internalEnergyJoules == cohortsOnRun->fields.internalEnergyJoules &&
        emptyRun->fields.surfaceRadiusMeters == cohortsOnRun->fields.surfaceRadiusMeters &&
        emptyRun->fields.components == cohortsOnRun->fields.components;
    const bool surfaceIdenticalOffVsOn =
        compareCrustalPhysicalStateBitwise(cohortsOffRun->crustalSurface, cohortsOnRun->crustalSurface);
    const bool surfaceIdenticalEmptyVsOn =
        compareCrustalPhysicalStateBitwise(emptyRun->crustalSurface, cohortsOnRun->crustalSurface);

    double maximumCohortConservationRelativeError = 0.0;
    for (std::uint32_t cohortIndex = 0U; cohortIndex < cohortsOnRun->initialCohortMasses.size(); ++cohortIndex) {
        const double expectedMass = cohortsOnRun->initialCohortMasses[cohortIndex];
        const double accountedMass = crustalSurface::computeCohortTotalAccountedMassKilograms(
            cohortsOnRun->crustalSurface.provenanceState, cohortIndex);
        maximumCohortConservationRelativeError =
            std::max(maximumCohortConservationRelativeError, std::abs(accountedMass - expectedMass) / expectedMass);
    }

    if (currentTest.verbose) {
        std::printf("[historyCore] Seed 42 3x5Myr observer independence: off==on=%d empty==on=%d "
                    "maximumCohortRelativeError=%.3e\n",
                    (fieldsIdenticalOffVsOn && surfaceIdenticalOffVsOn) ? 1 : 0,
                    (fieldsIdenticalEmptyVsOn && surfaceIdenticalEmptyVsOn) ? 1 : 0,
                    maximumCohortConservationRelativeError);
    }
    requireSimulationCondition(failures,
                               fieldsIdenticalOffVsOn && surfaceIdenticalOffVsOn && fieldsIdenticalEmptyVsOn &&
                                   surfaceIdenticalEmptyVsOn,
                               "Seed 42 multi-step physical evolution is bit-for-bit identical with provenance cohorts "
                               "OFF, ON, or empty");
    requireSimulationCondition(failures, maximumCohortConservationRelativeError < 1.0e-13,
                               "Seed 42 multi-step coupled evolution conserves tracked provenance cohorts to < 1e-13");
}

} // namespace

int runHistoryCoreTests() {
    int failures = 0;
    checkPagedAndScratchArenas(failures);
    checkPagedHistoryChannelAndCausalLedger(failures);
    checkImpactCraterCatalogRetainsOverNineThousandCraters(failures);
    checkProvenanceEpochShiftAndCohortConservation(failures);
    checkSeed42ObserverIndependence(failures);
    return failures;
}

} // namespace derivean::simulation::test
