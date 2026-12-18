// Cohesive first-class history, impact catalog, and per-layer crustal provenance core tests (~860 lines):
// checks > 9,000 macro craters without truncation, epoch-shift accuracy < 1e-12, cohort conservation < 1e-13,
// H01 phase-by-phase per-layer inventory parity (deposit/advection/fluid/compaction/pending/impacts), H02 Astra
// 3-cell zero cross-layer tag jumping & exposure-time semantics, H03 Astra 2-layer column cohort conversion &
// foreign-dense isolation, and Seed 42 bitwise observer independence.
#include "SimulationTestSupport.hpp"
#include "crustal-surface/ContinentCohortAccountingDiagnostics.hpp"
#include "history/HistoryArenaAndLedgerTests.hpp"

#include "chronology/constant/JulianTime.hpp"
#include "crustal-impacts/fn/EvolveCrustalImpacts.hpp"
#include "crustal-surface/fn/AdvectCrustalStratigraphy.hpp"
#include "crustal-surface/fn/ApplyConvergentSubductionAndArcs.hpp"
#include "crustal-surface/fn/ApplyImpactSurfaceFeedback.hpp"
#include "crustal-surface/fn/ApplyStratigraphicPetrology.hpp"
#include "crustal-surface/fn/CrustalStratigraphyHelpers.hpp"
#include "crustal-surface/fn/EvolveCrustalSurface.hpp"
#include "crustal-surface/fn/EvolveSurfaceFluidTransport.hpp"
#include "crustal-surface/fn/InitializeCrustalSurface.hpp"
#include "crustal-surface/fn/SolveCrustalChannelFlow.hpp"
#include "crustal-surface/fn/TransportCrustalProvenance.hpp"
#include "crustal-tectonics/fn/EvolveConvectionAndTectonics.hpp"
#include "history/service/ScratchArena.hpp"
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

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <numbers>
#include <optional>
#include <span>
#include <stdexcept>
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
           left.layerBoundWaterMassPerSquareMeter == right.layerBoundWaterMassPerSquareMeter &&
           left.totalDegassedWaterMassKilograms == right.totalDegassedWaterMassKilograms &&
           left.totalMantleRecycledWaterMassKilograms == right.totalMantleRecycledWaterMassKilograms &&
           left.subductedSlabNegativeBuoyancyKilogramsPerSquareMeter ==
               right.subductedSlabNegativeBuoyancyKilogramsPerSquareMeter &&
           left.subductedSlabPullDirectionEast == right.subductedSlabPullDirectionEast &&
           left.subductedSlabPullDirectionNorth == right.subductedSlabPullDirectionNorth &&
           left.pendingMobileSurfaceFluid == right.pendingMobileSurfaceFluid &&
           left.impactCatalog == right.impactCatalog;
}

crustalSurface::CrustalProvenanceState makeSyntheticProvenanceState(std::uint32_t cellCount,
                                                                    double referenceEpochSeconds,
                                                                    double currentElapsedSeconds) {
    crustalSurface::CrustalProvenanceState state{};
    state.cellCount = cellCount;
    state.referenceEpochSeconds = referenceEpochSeconds;
    state.currentElapsedSeconds = currentElapsedSeconds;
    state.extractionMassKilograms.assign(cellCount, 0.0);
    state.lastExposureTimeSeconds.assign(cellCount, referenceEpochSeconds);
    for (std::uint32_t reservoirIndex = 0U; reservoirIndex < crustalSurface::provenanceReservoirCount;
         ++reservoirIndex) {
        auto& reservoir = state.reservoirs[reservoirIndex];
        reservoir.extractionMassKilograms.assign(cellCount, 0.0);
        reservoir.extractionFirstTimeMomentKilogramSeconds.assign(cellCount, 0.0);
        reservoir.extractionSecondTimeMomentKilogramSecondsSquared.assign(cellCount, 0.0);
        reservoir.crystallizationFirstTimeMomentKilogramSeconds.assign(cellCount, 0.0);
        reservoir.crystallizationSecondTimeMomentKilogramSecondsSquared.assign(cellCount, 0.0);
        reservoir.lastExposureTimeSeconds.assign(cellCount, referenceEpochSeconds);
    }
    return state;
}

struct ProvenanceParityReport {
    double worstCellRelativeError = 0.0;
    double worstGlobalReservoirRelativeError = 0.0;
    std::uint32_t worstReservoirIndex = 0U;
    std::uint32_t worstCellIndex = 0U;
};

ProvenanceParityReport measureProvenanceInventoryParity(const world::voronoiSphere::VoronoiSphereGrid& surfaceGrid,
                                                        const crustalSurface::SpeciesPropertyLookup& lookup,
                                                        const crustalSurface::CrustalSurfaceState& state) {
    ProvenanceParityReport report{};
    const auto reference = crustalSurface::initializeCrustalProvenanceState(
        surfaceGrid, lookup, state, state.provenanceState.currentElapsedSeconds);
    const std::uint32_t cellCount = surfaceGrid.totalCellCount;
    const double radiusSquared = state.planetRadiusMeters * state.planetRadiusMeters;

    for (std::uint32_t reservoirIndex = 0U; reservoirIndex < crustalSurface::provenanceReservoirCount;
         ++reservoirIndex) {
        world::CompensatedSum liveTotalSum{};
        world::CompensatedSum referenceTotalSum{};
        for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
            const double liveMass = state.provenanceState.reservoirs[reservoirIndex].extractionMassKilograms[cellIndex];
            const double referenceMass = reference.reservoirs[reservoirIndex].extractionMassKilograms[cellIndex];
            world::accumulate(liveTotalSum, liveMass);
            world::accumulate(referenceTotalSum, referenceMass);

            const double cellArea = radiusSquared * surfaceGrid.cellSolidAnglesSteradians[cellIndex];
            const double absoluteFloorKilograms = std::max(1.0e-3 * cellArea * 3000.0, 1.0);
            const double denominator = std::max({std::abs(referenceMass), std::abs(liveMass), absoluteFloorKilograms});
            const double cellRelativeError = std::abs(liveMass - referenceMass) / denominator;
            if (cellRelativeError > report.worstCellRelativeError) {
                report.worstCellRelativeError = cellRelativeError;
                report.worstReservoirIndex = reservoirIndex;
                report.worstCellIndex = cellIndex;
            }
        }
        const double liveTotal = world::combined(liveTotalSum);
        const double referenceTotal = world::combined(referenceTotalSum);
        if (referenceTotal > 1.0 || liveTotal > 1.0) {
            const double globalError =
                std::abs(liveTotal - referenceTotal) / std::max({referenceTotal, liveTotal, 1.0});
            report.worstGlobalReservoirRelativeError = std::max(report.worstGlobalReservoirRelativeError, globalError);
        }
    }
    return report;
}

struct SyntheticColdImpactTargetBuffers {
    std::vector<float> coldSkinTemperatures;
    std::vector<double> solidusTemperatures;
    std::vector<double> liquidusTemperatures;
    std::vector<double> gravities;
    std::vector<double> densities;
    std::vector<double> specificHeats;
    std::vector<double> latentHeats;
    std::vector<double> cohesions;
    std::vector<double> lithosphereThicknesses;
    std::vector<double> fluidMobilities;
    std::vector<float> zeroFloats;

    explicit SyntheticColdImpactTargetBuffers(std::uint32_t cellCount)
        : coldSkinTemperatures(cellCount, 280.0F), solidusTemperatures(cellCount, 1350.0),
          liquidusTemperatures(cellCount, 1550.0), gravities(cellCount, 9.81), densities(cellCount, 2950.0),
          specificHeats(cellCount, 1200.0), latentHeats(cellCount, 5.0e5), cohesions(cellCount, 20.0e6),
          lithosphereThicknesses(cellCount, 40'000.0), fluidMobilities(cellCount, 0.0), zeroFloats(cellCount, 0.0F) {
    }

    [[nodiscard]] crustalImpacts::CrustalImpactEvolutionInputs makeInputs(
        double stepDurationSeconds, std::span<const crustalImpacts::PhysicalBolideImpactEvent> injectedBolides,
        history::CausalHistoryLedger* ledger, std::uint64_t runIdentifier) const noexcept {
        return crustalImpacts::CrustalImpactEvolutionInputs{
            .planetRadiusMeters = 6.371e6,
            .stepDurationSeconds = stepDurationSeconds,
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
            .historyLedger = ledger,
            .historyRunIdentifier = runIdentifier,
            .historyPublishSequence = 1U,
        };
    }
};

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

    const SyntheticColdImpactTargetBuffers targetBuffers(cellCount);
    history::CausalHistoryLedger ledger;
    ImpactCraterCatalog catalog{};
    catalog.bombardmentSeed = 0x123456789ABCDEF0ULL;
    const auto inputs =
        targetBuffers.makeInputs(1.0e6 * chronology::secondsPerJulianYear, injectedBolides, &ledger, 42U);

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
    CrustalProvenanceState epochState = makeSyntheticProvenanceState(2U, 0.0, 4.568 * billionYearSeconds);

    const std::array<double, 4U> injectionTimes{0.0, 50.0 * millionYearSeconds, 250.0 * millionYearSeconds,
                                                1.2 * billionYearSeconds};
    const std::array<double, 4U> injectionMasses{2.0e15, 3.0e15, 5.0e15, 4.0e15};
    double totalMass = 0.0;
    double weightedTime = 0.0;
    for (std::size_t index = 0U; index < injectionTimes.size(); ++index) {
        const std::uint32_t targetReservoir =
            (index % 2U == 0U) ? provenanceLowerCrustReservoirIndex : provenanceUpperCrustReservoirIndex;
        injectMantleExtractionProvenance(epochState, targetReservoir, 0U, injectionMasses[index],
                                         injectionTimes[index]);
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

    // 2. Exact cohort mass conservation (< 1e-13) across per-reservoir flux transport, subduction+arcs, and petrology.
    CrustalProvenanceState conservationState = makeSyntheticProvenanceState(6U, 0.0, 200.0 * millionYearSeconds);
    const std::array<double, 6U> initialLowerMasses{1.0e16, 2.0e16, 1.5e16, 3.0e16, 0.8e16, 1.2e16};
    for (std::uint32_t cell = 0U; cell < 6U; ++cell) {
        conservationState.reservoirs[provenanceLowerCrustReservoirIndex].extractionMassKilograms[cell] =
            initialLowerMasses[cell];
        synchronizeProvenanceCellSummary(conservationState, cell);
    }

    const std::vector<double> initialCohortZero{1.0e16, 1.0e16, 0.0, 0.5e16, 0.0, 0.0};
    const std::vector<double> initialCohortOne{0.0, 0.5e16, 1.5e16, 1.0e16, 0.8e16, 0.6e16};
    const std::uint32_t cohortZero = registerProvenanceCohort(conservationState, initialCohortZero);
    const std::uint32_t cohortOne = registerProvenanceCohort(conservationState, initialCohortOne);
    const double expectedMassZero = 2.5e16;
    const double expectedMassOne = 4.4e16;

    // Conservative flux step (2 incoming fluxes per cell max) on lowerCrust backed by ScratchArena.
    history::ScratchArena scratchArena(4096U);
    const std::vector<double> donorOutflows{3.0e15, 4.0e15, 0.0, 6.0e15, 0.0, 2.0e15};
    const std::vector<std::uint8_t> incomingCounts{1U, 1U, 1U, 0U, 1U, 0U};
    std::vector<ProvenanceIncomingCellFlux> incomingFluxes(12U);
    incomingFluxes[0U * 2U] = {.donorCellIndex = 5U, .massKilograms = 2.0e15};
    incomingFluxes[1U * 2U] = {.donorCellIndex = 0U, .massKilograms = 3.0e15};
    incomingFluxes[2U * 2U] = {.donorCellIndex = 1U, .massKilograms = 4.0e15};
    incomingFluxes[4U * 2U] = {.donorCellIndex = 3U, .massKilograms = 6.0e15};
    transportProvenanceReservoirAlongApprovedFluxes(conservationState, provenanceLowerCrustReservoirIndex,
                                                    donorOutflows, incomingCounts, incomingFluxes, 2U, nullptr,
                                                    &scratchArena);

    // Subduction + arc transfer from cell 1 lowerCrust (recycled + 2 arc targets into upperCrust/lowerCrust).
    ProvenanceSubductionArcTransfer subductionOne{
        .sourceCellIndex = 1U,
        .sourceLowerMassKilograms = 6.5e15,
        .sourceSurfaceCapMassKilograms = 0.0,
        .recycledToMantleMassKilograms = 5.0e15,
        .arcTargetCount = 2U,
    };
    subductionOne.arcTargetCells[0] = 3U;
    subductionOne.arcTargetCells[1] = 4U;
    subductionOne.arcTargetUpperMassesKilograms[0] = 0.8e15;
    subductionOne.arcTargetLowerMassesKilograms[1] = 0.7e15;
    const std::array<ProvenanceSubductionArcTransfer, 1U> subductionTransfers{subductionOne};
    applyProvenanceSubductionAndArcTransfers(conservationState, subductionTransfers, 200.0 * millionYearSeconds);

    // Petrology events: lower-crust metamorphism conversion + anatexis (lower -> upper) + delamination + ablation.
    const std::array<ProvenanceCellPetrologyEvent, 2U> petrologyEvents{{
        {.cellIndex = 3U,
         .lowerDelaminatedMassKilograms = 4.0e15,
         .lowerAblatedMassKilograms = 1.5e15,
         .lowerConvertedNonBuoyantMassKilograms = 3.0e15,
         .anatecticLowerToUpperMassKilograms = 2.0e15},
        {.cellIndex = 4U,
         .lowerDelaminatedMassKilograms = 1.0e15,
         .lowerAblatedMassKilograms = 0.5e15,
         .lowerConvertedNonBuoyantMassKilograms = 0.5e15,
         .anatecticLowerToUpperMassKilograms = 0.0},
    }};
    applyProvenancePetrologyEvents(conservationState, petrologyEvents, 200.0 * millionYearSeconds);

    const double accountedZero = computeCohortTotalAccountedMassKilograms(conservationState, cohortZero);
    const double accountedOne = computeCohortTotalAccountedMassKilograms(conservationState, cohortOne);
    const double relativeErrorZero = std::abs(accountedZero - expectedMassZero) / expectedMassZero;
    const double relativeErrorOne = std::abs(accountedOne - expectedMassOne) / expectedMassOne;
    requireSimulationCondition(failures,
                               relativeErrorZero < 1.0e-13 && relativeErrorOne < 1.0e-13 &&
                                   conservationState.truncatedTransferMassKilograms == 0.0 &&
                                   conservationState.subductedToMantleMassKilograms[cohortZero] > 0.0 &&
                                   conservationState.delaminatedToMantleMassKilograms[cohortZero] > 0.0 &&
                                   conservationState.ablatedMassKilograms[cohortZero] > 0.0 &&
                                   conservationState.petrologyConvertedNonBuoyantMassKilograms[cohortZero] > 0.0,
                               "CrustalProvenanceState conserves cohort mass to < 1e-13 across per-reservoir flux, "
                               "subduction, delamination, ablation, and petrology ledgers with zero truncation");
}

// H02: Astra's exact 3-cell counterexample in BOTH orders (lower-then-upper & upper-then-lower), second substep,
// explicit vertical lower->upper transfer, AND lastExposureTimeSeconds trace-admixture/outflow/burial/uncovering.
void checkPerLayerProvenanceZeroCrossLayerJumpingAndExposureSemantics(int& failures) {
    using namespace derivean::simulation::crustalSurface;
    history::ScratchArena scratchArena(4096U);

    const auto runOrderScenario = [&](bool lowerBeforeUpper) {
        // Cells A=0, B=1, C=2 each hold 100 kg total: 50 kg lowerCrust + 50 kg upperCrust.
        CrustalProvenanceState provenance = makeSyntheticProvenanceState(3U, 0.0, 100.0);
        for (std::uint32_t cell = 0U; cell < 3U; ++cell) {
            provenance.reservoirs[provenanceLowerCrustReservoirIndex].extractionMassKilograms[cell] = 50.0;
            provenance.reservoirs[provenanceUpperCrustReservoirIndex].extractionMassKilograms[cell] = 50.0;
            synchronizeProvenanceCellSummary(provenance, cell);
        }
        // Tag all 100 kg in A (50 kg lowerCrust + 50 kg upperCrust).
        const std::array<double, 3U> tagInA{100.0, 0.0, 0.0};
        const std::uint32_t cohortIdentifier = registerProvenanceCohort(provenance, tagInA);

        // Flux 1: move 50 kg lowerCrust A -> B.
        const std::array<double, 3U> lowerOutflows{50.0, 0.0, 0.0};
        const std::array<std::uint8_t, 3U> lowerIncomingCounts{0U, 1U, 0U};
        const std::array<ProvenanceIncomingCellFlux, 3U> lowerIncoming{
            ProvenanceIncomingCellFlux{},
            ProvenanceIncomingCellFlux{.donorCellIndex = 0U, .massKilograms = 50.0},
            ProvenanceIncomingCellFlux{},
        };

        // Flux 2: move 50 kg upperCrust B -> C.
        const std::array<double, 3U> upperOutflows{0.0, 50.0, 0.0};
        const std::array<std::uint8_t, 3U> upperIncomingCounts{0U, 0U, 1U};
        const std::array<ProvenanceIncomingCellFlux, 3U> upperIncoming{
            ProvenanceIncomingCellFlux{},
            ProvenanceIncomingCellFlux{},
            ProvenanceIncomingCellFlux{.donorCellIndex = 1U, .massKilograms = 50.0},
        };

        if (lowerBeforeUpper) {
            transportProvenanceReservoirAlongApprovedFluxes(provenance, provenanceLowerCrustReservoirIndex,
                                                            lowerOutflows, lowerIncomingCounts, lowerIncoming, 1U,
                                                            nullptr, &scratchArena);
            transportProvenanceReservoirAlongApprovedFluxes(provenance, provenanceUpperCrustReservoirIndex,
                                                            upperOutflows, upperIncomingCounts, upperIncoming, 1U,
                                                            nullptr, &scratchArena);
        } else {
            transportProvenanceReservoirAlongApprovedFluxes(provenance, provenanceUpperCrustReservoirIndex,
                                                            upperOutflows, upperIncomingCounts, upperIncoming, 1U,
                                                            nullptr, &scratchArena);
            transportProvenanceReservoirAlongApprovedFluxes(provenance, provenanceLowerCrustReservoirIndex,
                                                            lowerOutflows, lowerIncomingCounts, lowerIncoming, 1U,
                                                            nullptr, &scratchArena);
        }

        const double tagA = computeCellTotalCohortMassKilograms(provenance, cohortIdentifier, 0U);
        const double tagBLower = computeReservoirCellCohortMassKilograms(provenance, provenanceLowerCrustReservoirIndex,
                                                                         cohortIdentifier, 1U);
        const double tagBUpper = computeReservoirCellCohortMassKilograms(provenance, provenanceUpperCrustReservoirIndex,
                                                                         cohortIdentifier, 1U);
        const double tagC = computeCellTotalCohortMassKilograms(provenance, cohortIdentifier, 2U);

        // Second substep moving fresh untagged upperCrust B -> C must STILL deliver 0.0 kg of A's tag to C.
        injectMantleExtractionProvenance(provenance, provenanceUpperCrustReservoirIndex, 1U, 25.0, 100.0, false);
        const std::array<double, 3U> secondUpperOutflows{0.0, 25.0, 0.0};
        const std::array<ProvenanceIncomingCellFlux, 3U> secondUpperIncoming{
            ProvenanceIncomingCellFlux{},
            ProvenanceIncomingCellFlux{},
            ProvenanceIncomingCellFlux{.donorCellIndex = 1U, .massKilograms = 25.0},
        };
        transportProvenanceReservoirAlongApprovedFluxes(provenance, provenanceUpperCrustReservoirIndex,
                                                        secondUpperOutflows, upperIncomingCounts, secondUpperIncoming,
                                                        1U, nullptr, &scratchArena);
        const double tagCAfterSecondSubstep = computeCellTotalCohortMassKilograms(provenance, cohortIdentifier, 2U);

        // Explicit vertical transfer (anatexis: 25 kg lowerCrust -> upperCrust in B, where B lowerCrust holds 50 kg
        // tagged out of 100 kg total -> moves exact 12.5 kg of A's tag into B upperCrust), followed by 25 kg upper
        // B->C.
        const std::array<ProvenanceCellPetrologyEvent, 1U> verticalTransfer{{
            {.cellIndex = 1U, .anatecticLowerToUpperMassKilograms = 25.0},
        }};
        applyProvenancePetrologyEvents(provenance, verticalTransfer, 150.0);
        transportProvenanceReservoirAlongApprovedFluxes(provenance, provenanceUpperCrustReservoirIndex,
                                                        secondUpperOutflows, upperIncomingCounts, secondUpperIncoming,
                                                        1U, nullptr, &scratchArena);
        const double tagCAfterVerticalTransfer = computeCellTotalCohortMassKilograms(provenance, cohortIdentifier, 2U);
        const double totalConserved = computeCohortTotalAccountedMassKilograms(provenance, cohortIdentifier);

        return std::abs(tagA - 50.0) < 1.0e-12 && std::abs(tagBLower - 50.0) < 1.0e-12 &&
               std::abs(tagBUpper) < 1.0e-12 && tagC == 0.0 && tagCAfterSecondSubstep == 0.0 &&
               std::abs(tagCAfterVerticalTransfer - 12.5) < 1.0e-12 && std::abs(totalConserved - 100.0) < 1.0e-12 &&
               provenance.truncatedTransferMassKilograms == 0.0;
    };

    const bool lowerThenUpperPassed = runOrderScenario(true);
    const bool upperThenLowerPassed = runOrderScenario(false);
    requireSimulationCondition(
        failures, lowerThenUpperPassed && upperThenLowerPassed,
        "H02: Astra 3-cell test transfers 0.0 kg to C and exact 50.0 kg to B.lowerCrust in BOTH orders and across a "
        "second substep, moving tag to C (12.5 kg) only after explicit vertical lower->upper transfer");

    // Exposure-time semantics: trace 1e-8 kg admixture must NOT overwrite lastExposureTimeSeconds; complete outflow,
    // surfaceCap burial, and uncovering back to upperCrust must update deterministically.
    CrustalProvenanceState exposureState = makeSyntheticProvenanceState(2U, 0.0, 1000.0);
    injectMantleExtractionProvenance(exposureState, provenanceUpperCrustReservoirIndex, 0U, 100.0, 100.0, true);
    injectMantleExtractionProvenance(exposureState, provenanceUpperCrustReservoirIndex, 1U, 100.0, 500.0, true);

    const std::array<double, 2U> traceOutflow{0.0, 1.0e-8};
    const std::array<std::uint8_t, 2U> traceIncomingCount{1U, 0U};
    const std::array<ProvenanceIncomingCellFlux, 2U> traceIncoming{
        ProvenanceIncomingCellFlux{.donorCellIndex = 1U, .massKilograms = 1.0e-8},
        ProvenanceIncomingCellFlux{},
    };
    transportProvenanceReservoirAlongApprovedFluxes(exposureState, provenanceUpperCrustReservoirIndex, traceOutflow,
                                                    traceIncomingCount, traceIncoming, 1U, nullptr, &scratchArena);
    const double afterTraceAdmixtureExposure = exposureState.lastExposureTimeSeconds[0U];

    // Complete replacement of cell 0 upperCrust with cell 1 material -> exposure becomes 500.0 s.
    const double cell0UpperMass =
        exposureState.reservoirs[provenanceUpperCrustReservoirIndex].extractionMassKilograms[0U];
    const double cell1UpperMass =
        exposureState.reservoirs[provenanceUpperCrustReservoirIndex].extractionMassKilograms[1U];
    const std::array<double, 2U> fullReplacementOutflow{cell0UpperMass, cell1UpperMass};
    const std::array<std::uint8_t, 2U> fullReplacementCount{1U, 1U};
    const std::array<ProvenanceIncomingCellFlux, 2U> fullReplacementIncoming{
        ProvenanceIncomingCellFlux{.donorCellIndex = 1U, .massKilograms = cell1UpperMass},
        ProvenanceIncomingCellFlux{.donorCellIndex = 0U, .massKilograms = cell0UpperMass},
    };
    transportProvenanceReservoirAlongApprovedFluxes(exposureState, provenanceUpperCrustReservoirIndex,
                                                    fullReplacementOutflow, fullReplacementCount,
                                                    fullReplacementIncoming, 1U, nullptr, &scratchArena);
    const double afterCompleteOutflowExposure = exposureState.lastExposureTimeSeconds[0U];

    // Trace 1e-8 kg surfaceCap dusting at t = 900 s must NOT mask exposed upperCrust (still 500.0 s).
    injectMantleExtractionProvenance(exposureState, provenanceSurfaceCapReservoirIndex, 0U, 1.0e-8, 900.0, true);
    const double afterTraceSurfaceDustingExposure = exposureState.lastExposureTimeSeconds[0U];

    // Significant surfaceCap burial (20 kg at t = 900 s) updates exposure to 900.0 s.
    injectMantleExtractionProvenance(exposureState, provenanceSurfaceCapReservoirIndex, 0U, 20.0, 900.0, true);
    const double afterRealBurialExposure = exposureState.lastExposureTimeSeconds[0U];

    // Excavating/uncovering 100% of surfaceCap restores upperCrust exposure (500.0 s).
    ProvenanceMassParcel excavatedCap{};
    withdrawProvenanceFractionIntoParcel(exposureState, provenanceSurfaceCapReservoirIndex, 0U, 1.0, excavatedCap);
    const double afterUncoveringExposure = exposureState.lastExposureTimeSeconds[0U];

    requireSimulationCondition(
        failures,
        afterTraceAdmixtureExposure == 100.0 && afterCompleteOutflowExposure == 500.0 &&
            afterTraceSurfaceDustingExposure == 500.0 && afterRealBurialExposure == 900.0 &&
            afterUncoveringExposure == 500.0,
        "H02 exposure semantics: trace 1e-8 kg lateral or surfaceCap admixture does NOT overwrite "
        "lastExposureTimeSeconds, while complete outflow, real burial, and uncovering track exposed rock");
}

// H01: 2 steps of real surface evolution (deposit, advection, fluid basal return + condensation + deposition +
// pending mobile carry-over/resume + surfaceCap compaction + baked impact excavation/ejecta/accretion/melt) maintain
// exact cell-by-cell per-reservoir provenance parity (< 1e-4 float32 tolerance) with zero truncated transfers.
void checkProvenanceExactInventoryParityAcrossSurfacePhases(int& failures) {
    planetInitialization::PlanetInitializationConfiguration planetConfiguration{};
    planetConfiguration.seed = 42U;
    planetConfiguration.subdivisionLevel = 2U;
    planetConfiguration.radialLayerCount = 8U;
    auto initialized = planetInitialization::initializePlanet(planetConfiguration);
    requireSimulationCondition(failures, initialized.has_value(), "H01 planet initializes");
    if (!initialized) {
        return;
    }

    const auto laws = thermodynamics::defaultComponentLaws();
    const auto lookup = crustalSurface::buildSpeciesPropertyLookup(laws);
    const auto thermalConfiguration = thermalEvolution::makeDefaultThermalStepConfiguration();
    const auto initialSkins = thermalEvolution::computeColumnRadiatingSurfaceTemperaturesKelvin(
        *initialized->matter->fields, initialized->material, laws, time::ExactSeconds{0}, thermalConfiguration);
    auto initializedSurface = crustalSurface::initializeCrustalSurface(*initialized->matter->fields,
                                                                       initialized->material, laws, initialSkins);
    requireSimulationCondition(failures, initializedSurface.has_value(), "H01 crustal surface initializes");
    if (!initializedSurface) {
        return;
    }

    const std::uint32_t mantleLevel = initialized->matter->fields->grid->subdivisionLevel;
    const std::uint32_t surfaceLevel = crustalSurface::computeCrustalSurfaceSubdivisionLevel(mantleLevel);
    const auto hierarchy = sphericalMultigrid::acquireSphericalGridHierarchy(surfaceLevel);
    const auto mapping = sphericalMultigrid::acquireMantleToSurfaceGridMapping(mantleLevel, surfaceLevel);
    requireSimulationCondition(failures, hierarchy && mapping && !hierarchy->gridsByLevel.empty(),
                               "H01 Voronoi hierarchy and mapping acquire");
    if (!hierarchy || !mapping || hierarchy->gridsByLevel.empty()) {
        return;
    }
    const auto& surfaceGrid = *hierarchy->gridsByLevel.back();
    const std::uint32_t surfaceCellCount = surfaceGrid.totalCellCount;
    const std::uint32_t mantleColumnCount = initialized->matter->fields->grid->totalCellCount;

    crustalSurface::CrustalSurfaceState surfaceState = std::move(*initializedSurface);
    const auto basaltKey = static_cast<std::uint8_t>(thermodynamics::basaltComponent);
    const auto felsicKey = static_cast<std::uint8_t>(thermodynamics::felsicComponent);
    for (std::uint32_t cell = 0U; cell < surfaceCellCount; ++cell) {
        surfaceState.layerThicknessMeters[crustalSurface::lowerCrustLayerIndex][cell] = 12000.0F;
        surfaceState.layerPrimarySpeciesKeys[crustalSurface::lowerCrustLayerIndex][cell] = basaltKey;
        surfaceState.layerThicknessMeters[crustalSurface::upperCrustLayerIndex][cell] =
            (cell % 3U == 0U) ? 8000.0F : 2000.0F;
        surfaceState.layerPrimarySpeciesKeys[crustalSurface::upperCrustLayerIndex][cell] = felsicKey;
        surfaceState.layerThicknessMeters[crustalSurface::surfaceCapLayerIndex][cell] = 1500.0F;
        surfaceState.layerPrimarySpeciesKeys[crustalSurface::surfaceCapLayerIndex][cell] = basaltKey;
        surfaceState.surfaceSkinTemperatureKelvin[cell] = 265.0F;
    }
    surfaceState.provenanceState =
        crustalSurface::initializeCrustalProvenanceState(surfaceGrid, lookup, surfaceState, 0.0);

    // Tag all initial upperCrust mass as cohort 0 to verify exact conservation across all surface phases.
    std::vector<double> initialUpperCohort(surfaceCellCount, 0.0);
    world::CompensatedSum initialCohortSum{};
    for (std::uint32_t cell = 0U; cell < surfaceCellCount; ++cell) {
        const double upperMass =
            surfaceState.provenanceState.reservoirs[crustalSurface::provenanceUpperCrustReservoirIndex]
                .extractionMassKilograms[cell];
        initialUpperCohort[cell] = upperMass;
        world::accumulate(initialCohortSum, upperMass);
    }
    const std::uint32_t trackedCohort = crustalSurface::registerProvenanceCohortForReservoir(
        surfaceState.provenanceState, crustalSurface::provenanceUpperCrustReservoirIndex, initialUpperCohort);
    const double initialCohortMass = world::combined(initialCohortSum);

    const std::vector<core::Vector3Double> basalVelocities(mantleColumnCount,
                                                           core::Vector3Double{2.0e-10, -1.5e-10, 0.0});
    const std::vector<double> viscosities(mantleColumnCount, 1.0e20);
    const std::vector<double> shearThicknesses(mantleColumnCount, 1.0e5);
    const std::vector<double> conductiveCrust(mantleColumnCount, 45000.0);
    const std::vector<double> yieldStress(mantleColumnCount, 8.0e7);
    const std::vector<double> creepViscosity(mantleColumnCount, 2.0e22);
    const std::vector<double> fluidMobility(mantleColumnCount, 0.0);
    const std::vector<double> coldSkins(mantleColumnCount, 265.0);

    // Active differentiated crust increments + surface fluid source triggering basal return, volatile condensation,
    // solidified deposition, and surfaceCap compaction into lowerCrust/upperCrust.
    const std::vector<crustalSurface::ColumnCrustDifferentiationIncrement> crustIncrements{
        {.mantleColumnIndex = 0U,
         .targetLayerIndex = crustalSurface::lowerCrustLayerIndex,
         .productSpeciesKey = basaltKey,
         .productVolumeCubicMeters = 4.0e14},
        {.mantleColumnIndex = 1U,
         .targetLayerIndex = crustalSurface::upperCrustLayerIndex,
         .productSpeciesKey = felsicKey,
         .productVolumeCubicMeters = 2.0e14},
    };
    crustalSurface::SurfaceFluidSourceRecord activeFluidSource{};
    activeFluidSource.mantleColumnIndex = 2U;
    activeFluidSource.emergingFluidVolumeCubicMeters = 3.5e15;
    activeFluidSource.basalReturnFraction = 0.05;
    activeFluidSource.sourceFluidTemperatureKelvin = 1480.0;
    activeFluidSource.dominantFluidComponent = thermodynamics::basaltComponent;
    activeFluidSource.refractorySpeciesCount = 2U;
    activeFluidSource.refractorySpecies[0] = {.speciesKey = basaltKey, .volumeFraction = 0.7};
    activeFluidSource.refractorySpecies[1] = {.speciesKey = felsicKey, .volumeFraction = 0.3};
    activeFluidSource.condensableVolatileComponent = thermodynamics::waterComponent;
    activeFluidSource.exsolvedVolatileVolumeCubicMeters = 1.0e13;
    activeFluidSource.volatileCondensationTemperatureKelvin = 373.0;
    const std::vector<crustalSurface::SurfaceFluidSourceRecord> fluidSources{activeFluidSource};

    crustalSurface::CrustalSurfaceConfiguration surfaceConfiguration{};
    surfaceConfiguration.enablePlateSolver = true;
    surfaceConfiguration.enableStratigraphyAdvection = true;
    surfaceConfiguration.enableSurfaceFluidTransport = true;
    surfaceConfiguration.enableImpactBombardment = true;
    const double stepDurationSeconds = 1.0e6 * chronology::secondsPerJulianYear;
    core::WorkQueue workQueue(2U);

    double worstStepCellError = 0.0;
    double worstStepGlobalError = 0.0;
    bool surfaceCapCompactedAtLeastOnce = false;
    for (std::uint32_t step = 0U; step < 2U; ++step) {
        const crustalSurface::MantleColumnCouplingInputs couplingInputs{
            .basalVelocitiesMetersPerSecond = basalVelocities,
            .upperMantleViscositiesPascalSeconds = viscosities,
            .basalShearThicknessesMeters = shearThicknesses,
            .conductiveCrustThicknessesMeters = conductiveCrust,
            .intactYieldStressPascals = yieldStress,
            .lithosphereCreepViscositiesPascalSeconds = creepViscosity,
            .surfaceFluidMobilityFactors = fluidMobility,
            .columnRadiatingSurfaceTemperaturesKelvin = coldSkins,
            .surfaceFluidSources = fluidSources,
            .columnDifferentiatedCrustIncrements = crustIncrements,
        };
        auto evolved = crustalSurface::evolveCrustalSurface(*initialized->matter->fields, initialized->material, laws,
                                                            couplingInputs, stepDurationSeconds, surfaceConfiguration,
                                                            &surfaceState, {}, &workQueue);
        requireSimulationCondition(failures, evolved.has_value(), "H01 evolveCrustalSurface step succeeds");
        if (!evolved) {
            return;
        }
        surfaceState = std::move(evolved->state);
        if (evolved->totalEmplacedSurfaceFluidVolumeCubicMeters > 0.0) {
            surfaceCapCompactedAtLeastOnce = true;
        }
        const auto stepParity = measureProvenanceInventoryParity(surfaceGrid, lookup, surfaceState);
        worstStepCellError = std::max(worstStepCellError, stepParity.worstCellRelativeError);
        worstStepGlobalError = std::max(worstStepGlobalError, stepParity.worstGlobalReservoirRelativeError);
    }

    // Exercise pendingMobileSurfaceFluid carry-over & resume across 2 short fluid substeps (mobileSurfaceFluid
    // reservoir populated in substep 1, then resumed and solidified in substep 2).
    const std::vector<double> gravities(surfaceCellCount, 9.81);
    crustalSurface::SurfaceFluidSourceRecord pendingFluidSource{};
    pendingFluidSource.mantleColumnIndex = 3U;
    pendingFluidSource.emergingFluidVolumeCubicMeters = 4.0e14;
    pendingFluidSource.sourceFluidTemperatureKelvin = 1650.0;
    pendingFluidSource.liquidViscosityPascalSeconds = 10.0;
    pendingFluidSource.remainingCoolingDurationSeconds = 1.0e8;
    pendingFluidSource.dominantFluidComponent = thermodynamics::basaltComponent;
    pendingFluidSource.refractorySpeciesCount = 1U;
    pendingFluidSource.refractorySpecies[0] = {.speciesKey = basaltKey, .volumeFraction = 1.0};
    const std::array<crustalSurface::SurfaceFluidSourceRecord, 1U> pendingSources{pendingFluidSource};
    crustalSurface::CrustalSurfaceConfiguration cappedFluidConfiguration = surfaceConfiguration;
    cappedFluidConfiguration.maximumSurfaceFluidTransportSubsteps = 1U;
    const auto shortFluidSummary =
        crustalSurface::evolveSurfaceFluidTransport(surfaceGrid, *mapping, lookup, pendingSources, gravities, 1.0e8,
                                                    cappedFluidConfiguration, surfaceState, false, &workQueue);
    const auto postPendingParity = measureProvenanceInventoryParity(surfaceGrid, lookup, surfaceState);
    const auto resumedFluidSummary = crustalSurface::evolveSurfaceFluidTransport(
        surfaceGrid, *mapping, lookup, {}, gravities, 1.0e9, surfaceConfiguration, surfaceState, false, &workQueue);
    const auto postResumeParity = measureProvenanceInventoryParity(surfaceGrid, lookup, surfaceState);

    // Exercise baked impact basin excavation -> rim ejecta + bolide accretion + surfaceCap/subsurface impact melt.
    const std::uint32_t impactCenterCell = 5U;
    crustalImpacts::BakedCraterStratigraphyTransfer bakedBasin{};
    bakedBasin.cells.push_back(crustalImpacts::BakedCraterCellTransfer{
        .cellIndex = impactCenterCell,
        .targetElevationDeltaMeters = -2500.0,
        .excavationThicknessDemandMeters = 6000.0,
        .ejectaDepositWeight = 0.0,
    });
    const std::uint8_t rimNeighborCount = surfaceGrid.cellPolygonVertexCounts[impactCenterCell];
    for (std::uint8_t slot = 0U; slot < rimNeighborCount; ++slot) {
        bakedBasin.cells.push_back(crustalImpacts::BakedCraterCellTransfer{
            .cellIndex = surfaceGrid.cellNeighborIndices[impactCenterCell][slot],
            .targetElevationDeltaMeters = 400.0,
            .excavationThicknessDemandMeters = 0.0,
            .ejectaDepositWeight = 1.0,
        });
    }
    const double centerCellArea = surfaceState.planetRadiusMeters * surfaceState.planetRadiusMeters *
                                  surfaceGrid.cellSolidAnglesSteradians[impactCenterCell];
    crustalImpacts::CrustalImpactSurfaceFeedback explicitImpactFeedback{};
    explicitImpactFeedback.bakedCraterTransfers.push_back(std::move(bakedBasin));
    explicitImpactFeedback.bolideAccretionDeposits.push_back(crustalImpacts::BolideAccretionDeposit{
        .projectileSpeciesKey = static_cast<std::uint8_t>(thermodynamics::forsteriteComponent),
        .accretedMassKilograms = 3300.0 * 350.0 * centerCellArea,
        .accretedVolumeCubicMeters = 350.0 * centerCellArea,
        .cells = {{.cellIndex = impactCenterCell, .thicknessMeters = 350.0}},
    });
    explicitImpactFeedback.cellImpactMeltThicknessMeters.assign(surfaceCellCount, 0.0F);
    explicitImpactFeedback.cellImpactMeltThicknessMeters[impactCenterCell] = 1800.0F;
    explicitImpactFeedback.stepDurationSeconds = stepDurationSeconds;
    explicitImpactFeedback.hasAnyStratigraphyOrReliefChange = true;
    explicitImpactFeedback.hasAnyThermalOrMeltChange = true;

    const std::vector<double> mantleDensities(surfaceCellCount, lookup.defaultMantleDensityKilogramsPerCubicMeter);
    crustalSurface::applyImpactSurfaceFeedback(surfaceGrid, lookup, mantleDensities, explicitImpactFeedback,
                                               surfaceState);
    static_cast<void>(crustalSurface::compactSurfaceCapStratigraphy(lookup, surfaceState, &workQueue));
    const auto postImpactParity = measureProvenanceInventoryParity(surfaceGrid, lookup, surfaceState);

    const double worstCellError =
        std::max({worstStepCellError, postPendingParity.worstCellRelativeError, postResumeParity.worstCellRelativeError,
                  postImpactParity.worstCellRelativeError});
    const double worstGlobalError = std::max({worstStepGlobalError, postPendingParity.worstGlobalReservoirRelativeError,
                                              postResumeParity.worstGlobalReservoirRelativeError,
                                              postImpactParity.worstGlobalReservoirRelativeError});
    const double finalCohortMass =
        crustalSurface::computeCohortTotalAccountedMassKilograms(surfaceState.provenanceState, trackedCohort);
    const double cohortRelativeError = std::abs(finalCohortMass - initialCohortMass) / std::max(initialCohortMass, 1.0);

    if (currentTest.verbose) {
        std::printf("[H01 Parity] worstCellErr=%.3e worstGlobalErr=%.3e truncatedKg=%.3e cohortErr=%.3e "
                    "pendingVol=%.3e->%.3e\n",
                    worstCellError, worstGlobalError, surfaceState.provenanceState.truncatedTransferMassKilograms,
                    cohortRelativeError, shortFluidSummary.unfinishedMobileFluidVolumeCubicMeters,
                    resumedFluidSummary.unfinishedMobileFluidVolumeCubicMeters);
    }

    requireSimulationCondition(
        failures,
        surfaceCapCompactedAtLeastOnce && shortFluidSummary.unfinishedMobileFluidVolumeCubicMeters > 0.0 &&
            resumedFluidSummary.unfinishedMobileFluidVolumeCubicMeters == 0.0 && worstCellError < 1.0e-4 &&
            worstGlobalError < 1.0e-4 && surfaceState.provenanceState.truncatedTransferMassKilograms == 0.0 &&
            cohortRelativeError < 1.0e-13,
        "H01: Per-layer CrustalProvenanceState matches physical layer inventory cell-by-cell (< 1e-4) across 2 "
        "surface steps, pending mobile fluid carry-over/resume, compaction, and baked impacts with zero truncation");
}

// H03: Astra's exact 2-layer column unit test verifying zero false conversion at birth, exact 10 kg conversion
// accounting while cohort remains conserved in crust, and zero false conversion from mixing foreign dense rock.
void checkContinentCohortTwoLayerColumnAccounting(int& failures) {
    using namespace derivean::simulation::crustalSurface;
    const auto laws = thermodynamics::defaultComponentLaws();
    const auto lookup = buildSpeciesPropertyLookup(laws);
    const auto hierarchy = sphericalMultigrid::acquireSphericalGridHierarchy(0U);
    requireSimulationCondition(failures, hierarchy && !hierarchy->gridsByLevel.empty(),
                               "H03 Voronoi L=0 grid acquires");
    if (!hierarchy || hierarchy->gridsByLevel.empty()) {
        return;
    }
    const auto& surfaceGrid = *hierarchy->gridsByLevel.back();
    const std::uint32_t cellCount = surfaceGrid.totalCellCount;
    const auto basaltKey = static_cast<std::uint8_t>(thermodynamics::basaltComponent);
    const auto felsicKey = static_cast<std::uint8_t>(thermodynamics::felsicComponent);
    const auto eclogiteKey = static_cast<std::uint8_t>(thermodynamics::eclogiteComponent);
    const auto mantleKey = static_cast<std::uint8_t>(thermodynamics::forsteriteComponent);

    // Build a known 2-layer column in cell 0: > 5 km buoyant felsic upperCrust over dense eclogite lowerCrust on a
    // valid planet radius (>= 1.0 m).
    const double felsicDensity = speciesReferenceDensity(lookup, felsicKey);
    const double eclogiteDensity = speciesReferenceDensity(lookup, eclogiteKey);
    const double targetUpperThicknessMeters = 10'000.0;
    const double targetLowerThicknessMeters = 15'000.0;
    const double syntheticRadiusMeters = 1000.0;
    const double targetCellArea =
        syntheticRadiusMeters * syntheticRadiusMeters * surfaceGrid.cellSolidAnglesSteradians[0U];
    const double expectedInitialUpperMassKilograms = felsicDensity * targetUpperThicknessMeters * targetCellArea;

    CrustalSurfaceState state{};
    state.subdivisionLevel = surfaceGrid.subdivisionLevel;
    state.mantleSubdivisionLevel = 0U;
    state.cellCount = cellCount;
    state.planetRadiusMeters = syntheticRadiusMeters;
    for (std::uint32_t layer = 0U; layer < crustalStratigraphyLayerCount; ++layer) {
        state.layerThicknessMeters[layer].assign(cellCount, 0.0F);
        state.layerPrimarySpeciesKeys[layer].assign(cellCount, mantleKey);
        state.layerSecondarySpeciesKeys[layer].assign(cellCount, 0U);
        state.layerSecondaryFractionBytes[layer].assign(cellCount, 0U);
        state.layerBoundWaterMassPerSquareMeter[layer].assign(cellCount, 0.0F);
    }
    state.layerThicknessMeters[lowerCrustLayerIndex][0U] = static_cast<float>(targetLowerThicknessMeters);
    state.layerPrimarySpeciesKeys[lowerCrustLayerIndex][0U] = eclogiteKey;
    state.layerThicknessMeters[upperCrustLayerIndex][0U] = static_cast<float>(targetUpperThicknessMeters);
    state.layerPrimarySpeciesKeys[upperCrustLayerIndex][0U] = felsicKey;
    state.layerPrimarySpeciesKeys[surfaceCapLayerIndex][0U] = basaltKey;
    state.provenanceState = initializeCrustalProvenanceState(surfaceGrid, lookup, state, 100.0);

    // 1. Tag strictly buoyant upperCrust cohort -> at birth: 0.0 kg converted, 0.0 kg dense stock, 100% live buoyant.
    ContinentCohortTrackingSession session{};
    session.taggingMode = CohortTaggingMode::BuoyantUpperCrustOnly;
    tagTopBuoyantContinentCohorts(surfaceGrid, lookup, state, session);
    const auto birthRows = evaluateContinentCohortFateRows(surfaceGrid, lookup, state, session);
    requireSimulationCondition(failures, birthRows.size() == 1U, "H03 tags 1 buoyant 2-layer column cohort");
    if (birthRows.size() != 1U) {
        return;
    }
    const auto& birthRow = birthRows[0U];
    const double initialCohortMass = birthRow.initialMassKilograms;
    const bool birthClean =
        std::abs(initialCohortMass - expectedInitialUpperMassKilograms) / expectedInitialUpperMassKilograms < 1.0e-6 &&
        std::abs(birthRow.liveBuoyantCrustMassKilograms - initialCohortMass) < 1.0e-6 &&
        birthRow.liveDenseNonBuoyantStockMassKilograms == 0.0 &&
        birthRow.cumulativePetrologyConvertedNonBuoyantMassKilograms == 0.0 &&
        std::abs(birthRow.residualMassKilograms) < 1.0e-6;

    // 2. Mix foreign dense eclogite into cell 0 lowerCrust: original buoyant cohort MUST show 0.0 kg converted AND
    //    0.0 kg dense stock!
    const double foreignDenseMassKilograms = 0.5 * expectedInitialUpperMassKilograms;
    const double foreignDenseThickness = foreignDenseMassKilograms / (eclogiteDensity * targetCellArea);
    state.layerThicknessMeters[lowerCrustLayerIndex][0U] =
        static_cast<float>(targetLowerThicknessMeters + foreignDenseThickness);
    injectMantleExtractionProvenance(state.provenanceState, provenanceLowerCrustReservoirIndex, 0U,
                                     foreignDenseMassKilograms, 200.0, false);
    const auto afterForeignMixRows = evaluateContinentCohortFateRows(surfaceGrid, lookup, state, session);
    const bool foreignMixIsolated =
        afterForeignMixRows.size() == 1U &&
        afterForeignMixRows[0U].cumulativePetrologyConvertedNonBuoyantMassKilograms == 0.0 &&
        afterForeignMixRows[0U].liveDenseNonBuoyantStockMassKilograms == 0.0 &&
        std::abs(afterForeignMixRows[0U].liveBuoyantCrustMassKilograms - initialCohortMass) < 1.0e-6 &&
        std::abs(afterForeignMixRows[0U].residualMassKilograms) < 1.0e-6;

    // 3. Apply actual petrologic conversion of exact 10.0 kg in upperCrust: cumulative conversion == 10.0 kg while
    //    entire initial cohort remains conserved in crust (zero exits, zero double-counting, residual == 0).
    const double convertedMassKilograms = 10.0;
    const double remainingFelsicThickness =
        (initialCohortMass - convertedMassKilograms) / (felsicDensity * targetCellArea);
    const double convertedDenseThickness = convertedMassKilograms / (eclogiteDensity * targetCellArea);
    const std::array<SpeciesThicknessContribution, 2U> convertedUpperSpecies{{
        {.speciesKey = felsicKey, .thicknessMeters = remainingFelsicThickness},
        {.speciesKey = eclogiteKey, .thicknessMeters = convertedDenseThickness},
    }};
    std::vector<StratigraphyCellSpeciesUpdate> upperUpdates{};
    commitLayerSpeciesComposition(state, upperCrustLayerIndex, 0U, convertedUpperSpecies, upperUpdates, false);
    applyStratigraphyMultiSpeciesUpdates(state.layerMultiSpeciesInventories[upperCrustLayerIndex],
                                         std::span<const StratigraphyCellSpeciesUpdate>(upperUpdates));
    const std::array<ProvenanceCellPetrologyEvent, 1U> conversionEvents{{
        {.cellIndex = 0U, .upperConvertedNonBuoyantMassKilograms = convertedMassKilograms},
    }};
    applyProvenancePetrologyEvents(state.provenanceState, conversionEvents, 300.0);

    const auto afterConversionRows = evaluateContinentCohortFateRows(surfaceGrid, lookup, state, session);
    const bool conversionExact =
        afterConversionRows.size() == 1U &&
        std::abs(afterConversionRows[0U].cumulativePetrologyConvertedNonBuoyantMassKilograms - 10.0) < 1.0e-9 &&
        afterConversionRows[0U].subductedMassKilograms == 0.0 &&
        afterConversionRows[0U].delaminatedMassKilograms == 0.0 &&
        afterConversionRows[0U].ablatedMassKilograms == 0.0 &&
        std::abs(afterConversionRows[0U].residualMassKilograms) / initialCohortMass < 1.0e-13 &&
        std::abs(computeCohortTotalAccountedMassKilograms(state.provenanceState, 0U) - initialCohortMass) /
                initialCohortMass <
            1.0e-13;

    requireSimulationCondition(
        failures, birthClean && foreignMixIsolated && conversionExact,
        "H03: 2-layer column diagnostic reports 0.0 kg converted at birth, ignores foreign dense admixture, and "
        "reports exact 10.0 kg cumulative conversion while keeping 100% of cohort conserved in crust");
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
                double cellMass = surfaceState.provenanceState.extractionMassKilograms[cellIndex];
                if (!(cellMass > 0.0)) {
                    crustalSurface::injectMantleExtractionProvenance(surfaceState.provenanceState,
                                                                     crustalSurface::provenanceLowerCrustReservoirIndex,
                                                                     cellIndex, 1.0e14, 0.0, false);
                    cellMass = surfaceState.provenanceState.extractionMassKilograms[cellIndex];
                }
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

void checkDeepTimeImpactsSubSecondPrecisionAndAtomicRollback(int& failures) {
    using namespace derivean::simulation::crustalImpacts;
    const auto hierarchy = sphericalMultigrid::acquireSphericalGridHierarchy(2U);
    if (!hierarchy || hierarchy->gridsByLevel.empty()) {
        requireSimulationCondition(failures, false, "H09 crustal impacts Voronoi L=2 grid acquires");
        return;
    }
    const auto& surfaceGrid = *hierarchy->gridsByLevel.back();
    const std::uint32_t cellCount = surfaceGrid.totalCellCount;

    const double projectileDiameterMeters = 650.0;
    const double projectileDensity = 3300.0;
    const double projectileMass = projectileDensity * (std::numbers::pi / 6.0) * projectileDiameterMeters *
                                  projectileDiameterMeters * projectileDiameterMeters;
    const double impactSpeed = 18'000.0;
    const double kineticEnergy = 0.5 * projectileMass * impactSpeed * impactSpeed;
    const std::array<PhysicalBolideImpactEvent, 2U> subSecondBolides{{
        PhysicalBolideImpactEvent{
            .impactTimeSeconds = 100.125,
            .impactDirectionUnit = surfaceGrid.cellDirections[0U],
            .projectileMassKilograms = projectileMass,
            .projectileDensityKilogramsPerCubicMeter = projectileDensity,
            .projectileSpeciesKey = static_cast<std::uint8_t>(thermodynamics::forsteriteComponent),
            .impactSpeedMetersPerSecond = impactSpeed,
            .impactAngleRadians = 0.25 * std::numbers::pi,
            .impactAzimuthRadians = 0.0,
            .kineticEnergyJoules = kineticEnergy,
        },
        PhysicalBolideImpactEvent{
            .impactTimeSeconds = 100.625,
            .impactDirectionUnit = surfaceGrid.cellDirections[1U % cellCount],
            .projectileMassKilograms = projectileMass,
            .projectileDensityKilogramsPerCubicMeter = projectileDensity,
            .projectileSpeciesKey = static_cast<std::uint8_t>(thermodynamics::forsteriteComponent),
            .impactSpeedMetersPerSecond = impactSpeed,
            .impactAngleRadians = 0.25 * std::numbers::pi,
            .impactAzimuthRadians = 0.0,
            .kineticEnergyJoules = kineticEnergy,
        },
    }};

    const SyntheticColdImpactTargetBuffers targetBuffers(cellCount);
    const auto makeInputs = [&](history::CausalHistoryLedger* ledger) {
        return targetBuffers.makeInputs(1'000.0, subSecondBolides, ledger, 55U);
    };

    // 1. Sub-second ExactSeconds precision & unified diameter/depth CraterFormation payload.
    history::CausalHistoryLedger fullLedger;
    ImpactCraterCatalog cleanCatalog{};
    static_cast<void>(evolveCrustalImpacts(surfaceGrid, makeInputs(&fullLedger), cleanCatalog));
    const auto* firstBolideEvent = fullLedger.findEventByIdentifier(1U);
    const auto* firstCraterEvent = fullLedger.findEventByIdentifier(2U);
    const auto* secondBolideEvent = fullLedger.findEventByIdentifier(3U);
    const bool subSecondAndUnifiedPassed =
        fullLedger.totalEventCount() == 4U && firstBolideEvent != nullptr && firstCraterEvent != nullptr &&
        secondBolideEvent != nullptr &&
        firstBolideEvent->position.exactTimeSeconds == time::ExactSeconds::fromNormalized(100, 1U, 8U) &&
        secondBolideEvent->position.exactTimeSeconds == time::ExactSeconds::fromNormalized(100, 5U, 8U) &&
        firstBolideEvent->position.exactTimeSeconds < secondBolideEvent->position.exactTimeSeconds &&
        (secondBolideEvent->position.exactTimeSeconds - firstBolideEvent->position.exactTimeSeconds) ==
            time::ExactSeconds{1U, 2U} &&
        !cleanCatalog.macroCraters.empty() &&
        std::abs(firstCraterEvent->primaryQuantity -
                 2.0 * static_cast<double>(cleanCatalog.macroCraters[0].rimRadiusMeters)) < 1.0e-3 &&
        std::abs(firstCraterEvent->secondaryQuantity -
                 static_cast<double>(cleanCatalog.macroCraters[0].excavationDepthMeters)) < 1.0e-3;
    requireSimulationCondition(failures, subSecondAndUnifiedPassed,
                               "H09 Deep-Time evolveCrustalImpacts preserves sub-second ExactSeconds spacing and "
                               "unified (rimDiameterMeters, excavationDepthMeters) payload");

    // 2. Child write failure (ledger capacity = 1) throws and rolls back parent BolideEntry & craterBirthRecords.
    history::CausalHistoryLedger childCapLedger(1U);
    ImpactCraterCatalog childCapCatalog{};
    bool childFailureThrew = false;
    try {
        static_cast<void>(evolveCrustalImpacts(surfaceGrid, makeInputs(&childCapLedger), childCapCatalog));
    } catch (const std::runtime_error&) {
        childFailureThrew = true;
    }
    requireSimulationCondition(failures,
                               childFailureThrew && childCapLedger.totalEventCount() == 0U &&
                                   childCapCatalog.craterBirthRecords.empty() &&
                                   childCapCatalog.cumulativeBolideCount == 0U,
                               "H09 Deep-Time evolveCrustalImpacts rolls back atomically on child recordEvent failure "
                               "with zero partial orphans");

    // 3. Payload catalog append failure (craterBirthRecords cap = 0) throws and rolls back history ledger atomically.
    history::CausalHistoryLedger payloadFailLedger;
    ImpactCraterCatalog payloadCapCatalog{};
    payloadCapCatalog.craterBirthRecords = decltype(payloadCapCatalog.craterBirthRecords)(0U);
    bool payloadFailureThrew = false;
    try {
        static_cast<void>(evolveCrustalImpacts(surfaceGrid, makeInputs(&payloadFailLedger), payloadCapCatalog));
    } catch (const std::runtime_error&) {
        payloadFailureThrew = true;
    }
    requireSimulationCondition(failures,
                               payloadFailureThrew && payloadFailLedger.totalEventCount() == 0U &&
                                   payloadCapCatalog.cumulativeBolideCount == 0U,
                               "H09 Deep-Time evolveCrustalImpacts rolls back atomically on craterBirthRecords append "
                               "failure with zero partial orphans");
}

} // namespace

int runHistoryCoreTests() {
    int failures = 0;
    checkPagedAndScratchArenas(failures);
    checkPagedHistoryChannelAndCausalLedger(failures);
    checkImpactCraterCatalogRetainsOverNineThousandCraters(failures);
    checkProvenanceEpochShiftAndCohortConservation(failures);
    checkPerLayerProvenanceZeroCrossLayerJumpingAndExposureSemantics(failures);
    checkProvenanceExactInventoryParityAcrossSurfacePhases(failures);
    checkContinentCohortTwoLayerColumnAccounting(failures);
    checkSeed42ObserverIndependence(failures);
    checkDeepTimeImpactsSubSecondPrecisionAndAtomicRollback(failures);
    return failures;
}

} // namespace derivean::simulation::test
