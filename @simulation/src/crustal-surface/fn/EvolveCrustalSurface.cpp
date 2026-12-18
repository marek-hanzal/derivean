// Cohesive crustal surface evolution orchestrator (~662 lines): coordinates PhysicsStage-gated thin-shell plate
// motion, conservative stratigraphy advection and petrology, surface fluid transport, and physical bolide bombardment
// feedback with Sinkhorn-conserved 2D->3D bolide mass and shock thermal energy aggregation (CEB-26).
#include "crustal-surface/fn/EvolveCrustalSurface.hpp"

#include "crustal-impacts/fn/EvolveCrustalImpacts.hpp"
#include "crustal-impacts/fn/GenerateBolideImpactStream.hpp"
#include "crustal-surface/constant/CratonicKeelConstants.hpp"
#include "crustal-surface/fn/AdvectCrustalStratigraphy.hpp"
#include "crustal-surface/fn/ApplyImpactSurfaceFeedback.hpp"
#include "crustal-surface/fn/BuildThinShellPlateOperator.hpp"
#include "crustal-surface/fn/ColumnRecycledCrustAggregation.hpp"
#include "crustal-surface/fn/CrustalHydrationHelpers.hpp"
#include "crustal-surface/fn/CrustalStratigraphyHelpers.hpp"
#include "crustal-surface/fn/EvolveSurfaceFluidTransport.hpp"
#include "crustal-surface/fn/InitializeCrustalSurface.hpp"
#include "crustal-surface/fn/PopulateThinShellInputs.hpp"
#include "crustal-surface/fn/SolveViscoPlasticPlateMotion.hpp"
#include "crustal-surface/fn/StratigraphyMultiSpeciesInventory.hpp"
#include "crustal-surface/fn/TransportCrustalProvenance.hpp"
#include "gravity/constant/NewtonianGravitationalConstant.hpp"
#include "matter/fn/MaterialFields.hpp"
#include "matter/fn/MaterialTotals.hpp"
#include "spherical-multigrid/fn/AcquireSphericalGridHierarchy.hpp"
#include "thermodynamics/constant/ComponentKeys.hpp"
#include "work-queue/service/WorkQueue.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <vector>

namespace derivean::simulation::crustalSurface {
namespace {

struct CellTargetImpactProperties {
    std::vector<double> solidusTemperatureKelvin;
    std::vector<double> liquidusTemperatureKelvin;
    std::vector<double> rockDensityKilogramsPerCubicMeter;
    std::vector<double> specificHeatJoulesPerKilogramKelvin;
    std::vector<double> latentHeatJoulesPerKilogram;
    std::vector<double> cohesionPascals;
};

// Resolves each cell's topmost non-volatile structural rock EOS properties via mass-weighted multi-species
// averaging strictly from EOS metadata in parallel (with EOS default-mantle fallback rather than hardcoded basalt).
[[nodiscard]] CellTargetImpactProperties resolveCellTargetImpactProperties(const CrustalSurfaceState& state,
                                                                           const SpeciesPropertyLookup& lookup,
                                                                           core::WorkQueue* workQueue) {
    const std::uint32_t cellCount = state.cellCount;
    CellTargetImpactProperties properties{};
    properties.solidusTemperatureKelvin.resize(cellCount);
    properties.liquidusTemperatureKelvin.resize(cellCount);
    properties.rockDensityKilogramsPerCubicMeter.resize(cellCount);
    properties.specificHeatJoulesPerKilogramKelvin.resize(cellCount);
    properties.latentHeatJoulesPerKilogram.resize(cellCount);
    properties.cohesionPascals.resize(cellCount);

    const thermodynamics::MaterialEquationOfState* fallbackEquation =
        (lookup.defaultMantleSpeciesKey < maximumIndexedSpeciesKey) ? lookup.equations[lookup.defaultMantleSpeciesKey]
                                                                    : nullptr;
    if (fallbackEquation == nullptr) {
        for (std::uint32_t key = 1U; key < maximumIndexedSpeciesKey; ++key) {
            if (lookup.equations[key] != nullptr) {
                fallbackEquation = lookup.equations[key];
                break;
            }
        }
    }
    const double defaultSolidusKelvin =
        fallbackEquation != nullptr ? std::max(fallbackEquation->solidus.referenceTemperatureKelvin, 200.0) : 1370.0;
    const double defaultLiquidusKelvin =
        fallbackEquation != nullptr
            ? (fallbackEquation->liquidus.has_value()
                   ? std::max(fallbackEquation->liquidus->referenceTemperatureKelvin, defaultSolidusKelvin)
                   : (defaultSolidusKelvin + std::max(fallbackEquation->meltingBandKelvin, 50.0)))
            : 2000.0;
    const double defaultRockDensity = fallbackEquation != nullptr
                                          ? std::max(fallbackEquation->referenceDensityKilogramsPerCubicMeter, 500.0)
                                          : lookup.defaultMantleDensityKilogramsPerCubicMeter;
    const double defaultSpecificHeat =
        fallbackEquation != nullptr ? std::max(fallbackEquation->specificHeatCapacityJoulesPerKilogramKelvin, 100.0)
                                    : 1200.0;
    const double defaultLatentHeat =
        fallbackEquation != nullptr ? std::max(fallbackEquation->latentHeatOfFusionJoulesPerKilogram, 0.0) : 4.5e5;
    const double defaultCohesion =
        fallbackEquation != nullptr ? std::max(fallbackEquation->cohesionPascals, 1.0e5) : 20.0e6;

    constexpr std::size_t chunkSize = 4096U;
    const std::size_t chunkCount =
        std::max<std::size_t>(1U, (static_cast<std::size_t>(cellCount) + chunkSize - 1U) / chunkSize);
    const auto resolveChunk = [&](std::size_t chunkIndex) noexcept {
        const auto beginCell = static_cast<std::uint32_t>(chunkIndex * chunkSize);
        const auto endCell = static_cast<std::uint32_t>(
            std::min<std::size_t>(static_cast<std::size_t>(beginCell) + chunkSize, cellCount));
        std::array<std::size_t, crustalStratigraphyLayerCount> layerCursors{};
        for (std::uint32_t layerIndex = 0U; layerIndex < crustalStratigraphyLayerCount; ++layerIndex) {
            layerCursors[layerIndex] = findStratigraphyInventoryCursorStart(
                state.layerMultiSpeciesInventories[layerIndex].cellIndices, beginCell);
        }
        std::array<SpeciesThicknessContribution, maximumIndexedSpeciesKey> speciesEntries{};

        for (std::uint32_t cellIndex = beginCell; cellIndex < endCell; ++cellIndex) {
            std::array<std::uint32_t, crustalStratigraphyLayerCount> layerSlots{};
            for (std::uint32_t layerIndex = 0U; layerIndex < crustalStratigraphyLayerCount; ++layerIndex) {
                layerSlots[layerIndex] = advanceStratigraphyInventoryCursor(
                    state.layerMultiSpeciesInventories[layerIndex].cellIndices, layerCursors[layerIndex], cellIndex);
            }

            double solidusKelvin = defaultSolidusKelvin;
            double liquidusKelvin = defaultLiquidusKelvin;
            double rockDensity = defaultRockDensity;
            double specificHeat = defaultSpecificHeat;
            double latentHeat = defaultLatentHeat;
            double cohesion = defaultCohesion;
            for (int layer = static_cast<int>(crustalStratigraphyLayerCount) - 1; layer >= 0; --layer) {
                const auto layerIndex = static_cast<std::uint32_t>(layer);
                const float thickness = state.layerThicknessMeters[layerIndex][cellIndex];
                if (layerIndex != basementLayerIndex && !(thickness > 1.0F)) {
                    continue;
                }
                const std::uint32_t entryCount = readLayerSpeciesThicknesses(
                    state, layerIndex, cellIndex, speciesEntries, layerSlots[layerIndex], true);
                double totalThickness = 0.0;
                double totalMassPerSquareMeter = 0.0;
                double weightedSolidus = 0.0;
                double weightedLiquidus = 0.0;
                double weightedSpecificHeat = 0.0;
                double weightedLatentHeat = 0.0;
                double weightedCohesion = 0.0;
                for (std::uint32_t slot = 0U; slot < entryCount; ++slot) {
                    const std::uint8_t key = speciesEntries[slot].speciesKey;
                    const double speciesThickness = speciesEntries[slot].thicknessMeters;
                    if (key == 0U || key >= maximumIndexedSpeciesKey || lookup.equations[key] == nullptr ||
                        !(speciesThickness > 0.0)) {
                        continue;
                    }
                    const auto& equation = *lookup.equations[key];
                    if (layerIndex != basementLayerIndex &&
                        (equation.conservedChemicalFamily == thermodynamics::volatileChemicalFamily ||
                         equation.conservedChemicalFamily == thermodynamics::hydrousChemicalFamily ||
                         equation.volatileCondensationTemperatureKelvin > 0.0)) {
                        continue;
                    }
                    const double speciesDensity = std::max(equation.referenceDensityKilogramsPerCubicMeter, 500.0);
                    const double speciesMassPerArea = speciesThickness * speciesDensity;
                    const double speciesSolidus = std::max(equation.solidus.referenceTemperatureKelvin, 200.0);
                    const double speciesLiquidus =
                        equation.liquidus.has_value()
                            ? std::max(equation.liquidus->referenceTemperatureKelvin, speciesSolidus)
                            : (speciesSolidus + std::max(equation.meltingBandKelvin, 50.0));
                    totalThickness += speciesThickness;
                    totalMassPerSquareMeter += speciesMassPerArea;
                    weightedSolidus += speciesMassPerArea * speciesSolidus;
                    weightedLiquidus += speciesMassPerArea * speciesLiquidus;
                    weightedSpecificHeat +=
                        speciesMassPerArea * std::max(equation.specificHeatCapacityJoulesPerKilogramKelvin, 100.0);
                    weightedLatentHeat +=
                        speciesMassPerArea * std::max(equation.latentHeatOfFusionJoulesPerKilogram, 0.0);
                    weightedCohesion += speciesMassPerArea * std::max(equation.cohesionPascals, 1.0e5);
                }
                if (totalThickness > 0.0 && totalMassPerSquareMeter > 0.0) {
                    const double inverseMass = 1.0 / totalMassPerSquareMeter;
                    solidusKelvin = weightedSolidus * inverseMass;
                    liquidusKelvin = std::max(weightedLiquidus * inverseMass, solidusKelvin);
                    rockDensity = totalMassPerSquareMeter / totalThickness;
                    specificHeat = weightedSpecificHeat * inverseMass;
                    latentHeat = weightedLatentHeat * inverseMass;
                    cohesion = weightedCohesion * inverseMass;
                    break;
                }
            }
            properties.solidusTemperatureKelvin[cellIndex] = solidusKelvin;
            properties.liquidusTemperatureKelvin[cellIndex] = liquidusKelvin;
            properties.rockDensityKilogramsPerCubicMeter[cellIndex] = rockDensity;
            properties.specificHeatJoulesPerKilogramKelvin[cellIndex] = specificHeat;
            properties.latentHeatJoulesPerKilogram[cellIndex] = latentHeat;
            properties.cohesionPascals[cellIndex] = cohesion;
        }
    };
    if (workQueue != nullptr && chunkCount >= 2U) {
        workQueue->runBatch(chunkCount, resolveChunk);
    } else {
        for (std::size_t chunkIndex = 0U; chunkIndex < chunkCount; ++chunkIndex) {
            resolveChunk(chunkIndex);
        }
    }
    return properties;
}

} // namespace

std::expected<CrustalSurfaceResult, std::string> evolveCrustalSurface(
    const world::MaterialFields& fields, std::span<const thermodynamics::ThermodynamicState> states,
    std::span<const thermodynamics::ComponentLaw> laws, const MantleColumnCouplingInputs& mantleInputs,
    double durationSeconds, const CrustalSurfaceConfiguration& configuration, const CrustalSurfaceState* priorState,
    std::stop_token cancellation, core::WorkQueue* workQueue) {
    if (!fields.grid || fields.radialLayerCount == 0U || states.size() != world::cellCount(fields)) {
        return std::unexpected("Crustal surface evolution requires consistent material fields and states");
    }
    const std::uint32_t mantleLevel = fields.grid->subdivisionLevel;
    const std::uint32_t surfaceLevel = computeCrustalSurfaceSubdivisionLevel(mantleLevel);
    const auto hierarchy = sphericalMultigrid::acquireSphericalGridHierarchy(surfaceLevel);
    const auto mapping = sphericalMultigrid::acquireMantleToSurfaceGridMapping(mantleLevel, surfaceLevel);
    if (!hierarchy || !mapping || hierarchy->gridsByLevel.empty()) {
        return std::unexpected("Crustal surface evolution failed to acquire Voronoi grid hierarchy");
    }

    const auto& surfaceGrid = *hierarchy->gridsByLevel.back();
    const SpeciesPropertyLookup lookup = buildSpeciesPropertyLookup(laws);

    CrustalSurfaceState workingState{};
    if (priorState != nullptr && priorState->subdivisionLevel == surfaceLevel &&
        priorState->mantleSubdivisionLevel == mantleLevel && priorState->cellCount == surfaceGrid.totalCellCount) {
        workingState = *priorState;
    } else {
        auto initialized =
            initializeCrustalSurface(fields, states, laws, mantleInputs.columnRadiatingSurfaceTemperaturesKelvin);
        if (!initialized) {
            return std::unexpected(std::move(initialized.error()));
        }
        workingState = std::move(*initialized);
    }
    workingState.revision = fields.revision;
    if (workingState.thermalLithosphereThicknessMeters.size() != surfaceGrid.totalCellCount) {
        workingState.thermalLithosphereThicknessMeters.resize(surfaceGrid.totalCellCount, 0.0F);
        for (std::uint32_t cellIndex = 0U; cellIndex < surfaceGrid.totalCellCount; ++cellIndex) {
            const auto& stencilColumns = mapping->barycentricMantleColumns[cellIndex];
            const auto& stencilWeights = mapping->barycentricMantleWeights[cellIndex];
            double initialThickness = 0.0;
            for (std::size_t corner = 0U; corner < 3U; ++corner) {
                initialThickness +=
                    stencilWeights[corner] * mantleInputs.conductiveCrustThicknessesMeters[stencilColumns[corner]];
            }
            workingState.thermalLithosphereThicknessMeters[cellIndex] =
                static_cast<float>(std::max(initialThickness, 0.0));
        }
    }
    if (workingState.depletedMantleKeelThicknessMeters.size() != surfaceGrid.totalCellCount) {
        workingState.depletedMantleKeelThicknessMeters.assign(surfaceGrid.totalCellCount, 0.0F);
    }
    ensureLayerBoundWaterStorageInitialized(workingState, surfaceGrid.totalCellCount);
    if (workingState.subductedSlabNegativeBuoyancyKilogramsPerSquareMeter.size() != surfaceGrid.totalCellCount) {
        workingState.subductedSlabNegativeBuoyancyKilogramsPerSquareMeter.assign(surfaceGrid.totalCellCount, 0.0F);
    }
    if (workingState.subductedSlabPullDirectionEast.size() != surfaceGrid.totalCellCount) {
        workingState.subductedSlabPullDirectionEast.assign(surfaceGrid.totalCellCount, 0.0F);
    }
    if (workingState.subductedSlabPullDirectionNorth.size() != surfaceGrid.totalCellCount) {
        workingState.subductedSlabPullDirectionNorth.assign(surfaceGrid.totalCellCount, 0.0F);
    }

    const bool stageThermalActive = planetInitialization::isThermalEvolutionEnabled(configuration.physicsStage);
    const bool stageMantleConvectionActive =
        planetInitialization::isMantleConvectionEnabled(configuration.physicsStage);
    const bool stagePrimaryMeltActive = planetInitialization::isPrimaryMeltEnabled(configuration.physicsStage);
    const bool effectivePlateSolver =
        configuration.enablePlateSolver && planetInitialization::isThinShellPlatesEnabled(configuration.physicsStage);
    const bool effectiveStratigraphy = configuration.enableStratigraphyAdvection && stagePrimaryMeltActive;
    const bool effectiveSurfaceFluid = configuration.enableSurfaceFluidTransport && stagePrimaryMeltActive;
    const bool effectiveImpactBombardment = configuration.enableImpactBombardment &&
                                            planetInitialization::isCrustalImpactsEnabled(configuration.physicsStage);

    CrustalSurfaceResult result{};
    if (!stageThermalActive) {
        std::ranges::fill(workingState.plateVelocityEastMetersPerSecond, 0.0F);
        std::ranges::fill(workingState.plateVelocityNorthMetersPerSecond, 0.0F);
        std::ranges::fill(workingState.strainRateInvariantPerSecond, 0.0F);
        if (!workingState.surfaceElevationMeters.empty()) {
            const auto [minimumIterator, maximumIterator] =
                std::ranges::minmax_element(workingState.surfaceElevationMeters);
            result.peakSurfaceReliefMeters =
                std::max(0.0, static_cast<double>(*maximumIterator) - static_cast<double>(*minimumIterator));
        }
        result.state = std::move(workingState);
        return result;
    }

    // Decay prior-step residual surface fluid heat flux using actual EOS surface-cap thermal properties and refresh
    // surfaceSkinTemperatureKelvin BEFORE populating thin-shell rheology inputs, plate motion, or stratigraphy so
    // stale prior volcanic skin heat cannot perturb step-n crustalThermalSolidity or rock metamorphism.
    if (durationSeconds > 0.0) {
        decayResidualSurfaceFluidHeatFlux(lookup, durationSeconds, workingState, workQueue);
    }
    (void)refreshSurfaceSkinTemperaturesAndAggregateColumns(mantleInputs.columnRadiatingSurfaceTemperaturesKelvin,
                                                            workingState, &lookup, workQueue);

    ThinShellCellInputs thinShellInputs{};
    std::vector<double> upperMantleTemperatures;
    std::vector<double> upperMantleDensities;
    std::vector<double> dynamicTopography;
    std::vector<double> mantleDynamicTopography;
    std::vector<double> thermalSubsidenceMetersPerThicknessMeter;
    std::vector<double> upperMantleHorizontalDivergences;
    std::vector<double> thermalLithosphereThicknesses;
    std::vector<double> thermalNegativeBuoyancyMass;
    std::vector<double> thermalNegativeBuoyancyPerThicknessMeter;
    std::vector<double> localThermalKeelSurvival;
    std::vector<double> keelIsopycnicUpliftMetersPerKeelMeter;
    populateThinShellInputs(surfaceGrid, *mapping, fields, states, lookup, mantleInputs, workingState, configuration,
                            thinShellInputs, upperMantleTemperatures, upperMantleDensities, dynamicTopography,
                            thermalLithosphereThicknesses, &thermalNegativeBuoyancyMass, workQueue,
                            &mantleDynamicTopography, &thermalSubsidenceMetersPerThicknessMeter,
                            &upperMantleHorizontalDivergences, &thermalNegativeBuoyancyPerThicknessMeter,
                            &localThermalKeelSurvival, &keelIsopycnicUpliftMetersPerKeelMeter);
    thinShellInputs.freeSurfaceStabilizationDurationSeconds = std::max(durationSeconds, 0.0);

    if (effectivePlateSolver) {
        auto plateResult = solveViscoPlasticPlateMotion(surfaceGrid, thinShellInputs, durationSeconds, configuration,
                                                        workingState, cancellation, workQueue);
        if (!plateResult) {
            return std::unexpected(std::move(plateResult.error()));
        }
        result.platenessMetric = plateResult->platenessMetric;
        result.rigidInteriorAreaFraction = plateResult->rigidInteriorAreaFraction;
        result.maximumPlateSpeedMetersPerSecond = plateResult->maximumPlateSpeedMetersPerSecond;
        result.finalNonlinearResidual = plateResult->finalRelativeNonlinearResidual;
        result.picardIterationsCompleted = plateResult->picardIterationsCompleted;
        result.totalLinearSolverIterations = plateResult->totalLinearSolverIterations;
        result.preconditionerRebuildCount = plateResult->preconditionerRebuildCount;
        result.nonPositivePreconditionerEventCount = plateResult->nonPositivePreconditionerEventCount;
        result.solverConverged = plateResult->solverConverged;
        result.solverFailed = plateResult->solverFailed;
    } else {
        std::ranges::fill(workingState.plateVelocityEastMetersPerSecond, 0.0F);
        std::ranges::fill(workingState.plateVelocityNorthMetersPerSecond, 0.0F);
        std::ranges::fill(workingState.strainRateInvariantPerSecond, 0.0F);
    }

    if (durationSeconds > 0.0 && isCrustalProvenanceActive(workingState.provenanceState, surfaceGrid.totalCellCount)) {
        workingState.provenanceState.currentElapsedSeconds += durationSeconds;
    }

    std::vector<float> stepSubductedCrustFraction;
    std::vector<float> stepSeafloorCreationFraction;
    if (effectiveStratigraphy) {
        const StratigraphyEvolutionInputs stratigraphyInputs{
            .surfaceGravityMetersPerSecondSquared = thinShellInputs.surfaceGravityMetersPerSecondSquared,
            .lithosphereThicknessMeters = thermalLithosphereThicknesses,
            .asthenosphereViscosityPascalSeconds = thinShellInputs.asthenosphereViscosityPascalSeconds,
            .upperMantleTemperatureKelvin = upperMantleTemperatures,
            .upperMantleDensityKilogramsPerCubicMeter = upperMantleDensities,
            .dynamicTopographyMeters = dynamicTopography,
            .columnDifferentiatedCrustIncrements = mantleInputs.columnDifferentiatedCrustIncrements,
            .thermalNegativeBuoyancyMassPerSquareMeter = thermalNegativeBuoyancyMass,
            .thermalNegativeBuoyancyPerThicknessMeter = thermalNegativeBuoyancyPerThicknessMeter,
            .fluidMobilityFactors = thinShellInputs.fluidMobilityFactors,
            .upperMantleHorizontalDivergencesPerSecond = upperMantleHorizontalDivergences,
            .localThermalKeelSurvivalFactors = localThermalKeelSurvival,
        };
        std::vector<double> trenchFlexuralDrawdownMeters;
        const bool recomposedEndOfStepThermalSubsidence = !mantleDynamicTopography.empty();
        StratigraphicPetrologySummary petrologySummary = evolveCrustalStratigraphy(
            surfaceGrid, *mapping, lookup, stratigraphyInputs, durationSeconds, configuration, workingState, workQueue,
            &trenchFlexuralDrawdownMeters, !recomposedEndOfStepThermalSubsidence);
        if (recomposedEndOfStepThermalSubsidence) {
            const std::uint32_t coarseToFineSmoothingPasses = surfaceLevel > mantleLevel ? 6U : 0U;
            composeZeroMeanDynamicTopographyMeters(
                surfaceGrid, mantleDynamicTopography, thermalSubsidenceMetersPerThicknessMeter,
                workingState.thermalLithosphereThicknessMeters, coarseToFineSmoothingPasses, dynamicTopography,
                workQueue, keelIsopycnicUpliftMetersPerKeelMeter, workingState.depletedMantleKeelThicknessMeters);
        }
        if (trenchFlexuralDrawdownMeters.size() == dynamicTopography.size()) {
            for (std::size_t cellIndex = 0U; cellIndex < dynamicTopography.size(); ++cellIndex) {
                dynamicTopography[cellIndex] += trenchFlexuralDrawdownMeters[cellIndex];
            }
        }
        if (recomposedEndOfStepThermalSubsidence) {
            refreshCrustalAiryElevations(surfaceGrid, lookup, upperMantleDensities, dynamicTopography, workingState,
                                         workQueue);
        }
        stepSubductedCrustFraction = std::move(petrologySummary.cellSubductedCrustFraction);
        stepSeafloorCreationFraction = std::move(petrologySummary.cellSeafloorCreationFraction);
        result.delaminatedCrustVolumeCubicMeters = petrologySummary.delaminatedCrustVolumeCubicMeters;
        result.delaminatedCrustMassKilograms = petrologySummary.delaminatedCrustMassKilograms;
        result.thermallyAblatedCrustVolumeCubicMeters = petrologySummary.thermallyAblatedCrustVolumeCubicMeters;
        result.thermallyAblatedCrustMassKilograms = petrologySummary.thermallyAblatedCrustMassKilograms;
        result.subductedCrustVolumeCubicMeters = petrologySummary.subductedCrustVolumeCubicMeters;
        result.subductedCrustMassKilograms = petrologySummary.subductedCrustMassKilograms;
        result.subductionMantleRecycledVolumeCubicMeters = petrologySummary.subductionMantleRecycledVolumeCubicMeters;
        result.subductionMantleRecycledMassKilograms = petrologySummary.subductionMantleRecycledMassKilograms;
        result.arcEmplacedCrustVolumeCubicMeters = petrologySummary.arcEmplacedCrustVolumeCubicMeters;
        result.arcEmplacedCrustMassKilograms = petrologySummary.arcEmplacedCrustMassKilograms;
        result.degassedWaterMassKilograms = petrologySummary.degassedWaterMassKilograms;
        result.mantleRecycledWaterMassKilograms = petrologySummary.mantleRecycledWaterMassKilograms;
        result.accretedRidgeBasaltVolumeCubicMeters = petrologySummary.accretedRidgeBasaltVolumeCubicMeters;
        result.accretedRidgeBasaltMassKilograms = petrologySummary.accretedRidgeBasaltMassKilograms;
        result.channelFlowTransportedVolumeCubicMeters = petrologySummary.channelFlowTransportedVolumeCubicMeters;
        result.channelFlowAttemptedActiveStep = petrologySummary.channelFlowAttemptedActiveStep;
        result.channelFlowKktSignViolationCount = petrologySummary.channelFlowKktSignViolationCount;
        result.channelFlowDonorClampSubstepCount = petrologySummary.channelFlowDonorClampSubstepCount;
        result.channelFlowAiryOvershootSubstepCount = petrologySummary.channelFlowAiryOvershootSubstepCount;
        result.channelFlowUnconvergedSubstepCount = petrologySummary.channelFlowUnconvergedSubstepCount;
        result.activeSubductionTrenchCellCount = petrologySummary.activeSubductionTrenchCellCount;
        result.activeVolcanicArcCellCount = petrologySummary.activeVolcanicArcCellCount;
        result.arcFluxFiftyPercentAreaFraction = petrologySummary.arcFluxFiftyPercentAreaFraction;
        result.arcFluxNinetyPercentAreaFraction = petrologySummary.arcFluxNinetyPercentAreaFraction;
        result.columnColdSlabThermalDeficitJoules = petrologySummary.columnColdSlabThermalDeficitJoules;
        result.columnRecycledRootMasses = petrologySummary.columnRecycledRootMasses;
        result.columnSubductionRecycledMasses = petrologySummary.columnSubductionRecycledMasses;
        result.columnRidgeAccretedBasaltMassKilograms = petrologySummary.columnRidgeAccretedBasaltMassKilograms;
    } else if (stageMantleConvectionActive) {
        refreshCrustalAiryElevations(surfaceGrid, lookup, upperMantleDensities, dynamicTopography, workingState,
                                     workQueue);
    }

    std::vector<float> stepDepositedFluidThicknessMeters(workingState.cellCount, 0.0F);
    if (effectiveSurfaceFluid) {
        const std::vector<float> priorEmplacedThicknessMeters = workingState.emplacedSurfaceFluidThicknessMeters;
        const auto fluidSummary =
            evolveSurfaceFluidTransport(surfaceGrid, *mapping, lookup, mantleInputs.surfaceFluidSources,
                                        thinShellInputs.surfaceGravityMetersPerSecondSquared, durationSeconds,
                                        configuration, workingState, false, workQueue);
        result.totalEmplacedSurfaceFluidVolumeCubicMeters = fluidSummary.totalEmplacedFluidVolumeCubicMeters;
        result.surfaceFluidVolumeConservationRelativeError = fluidSummary.relativeVolumeConservationError;
        result.unfinishedSurfaceFluidVolumeCubicMeters = fluidSummary.unfinishedMobileFluidVolumeCubicMeters;
        result.unfinishedSurfaceFluidSpreadDurationSeconds = fluidSummary.unfinishedSpreadDurationSeconds;
        result.totalRequestedVolatileVolumeCubicMeters = fluidSummary.totalRequestedVolatileVolumeCubicMeters;
        result.totalCondensedVolatileVolumeCubicMeters = fluidSummary.totalCondensedVolatileVolumeCubicMeters;
        result.totalUncondensedVolatileVolumeCubicMeters = fluidSummary.totalUncondensedVolatileVolumeCubicMeters;
        for (std::uint32_t cellIndex = 0U; cellIndex < workingState.cellCount; ++cellIndex) {
            const float deltaMeters =
                workingState.emplacedSurfaceFluidThicknessMeters[cellIndex] - priorEmplacedThicknessMeters[cellIndex];
            stepDepositedFluidThicknessMeters[cellIndex] = std::max(deltaMeters, 0.0F);
        }
        if (fluidSummary.wettedCellCount > 0U || fluidSummary.totalCondensedVolatileVolumeCubicMeters > 0.0 ||
            fluidSummary.anySurfaceCapCompacted || !workingState.pendingMobileSurfaceFluid.cells.empty()) {
            refreshCrustalAiryElevations(surfaceGrid, lookup, upperMantleDensities, dynamicTopography, workingState,
                                         workQueue);
        }
    } else if (stagePrimaryMeltActive && compactSurfaceCapStratigraphy(lookup, workingState, workQueue)) {
        refreshCrustalAiryElevations(surfaceGrid, lookup, upperMantleDensities, dynamicTopography, workingState,
                                     workQueue);
    }

    (void)refreshSurfaceSkinTemperaturesAndAggregateColumns(mantleInputs.columnRadiatingSurfaceTemperaturesKelvin,
                                                            workingState, &lookup, workQueue);

    if (effectiveImpactBombardment && durationSeconds > 0.0) {
        if (workingState.impactCatalog.bombardmentSeed == 0U) {
            workingState.impactCatalog = crustalImpacts::initializeImpactCraterCatalog(fields, surfaceGrid);
        }
        const CellTargetImpactProperties targetProperties =
            resolveCellTargetImpactProperties(workingState, lookup, workQueue);
        const double totalPlanetMassKilograms = world::componentMassKilograms(fields.components);
        const double escapeVelocityMetersPerSecond =
            std::sqrt((2.0 * gravity::newtonianGravitationalConstantCubicMetersPerKilogramSecondSquared *
                       std::max(totalPlanetMassKilograms, 1.0)) /
                      std::max(workingState.planetRadiusMeters, 1.0));
        // Evaluate post-advection lithosphere thickness from updated thermal lid, depleted keel, and crustal column
        // so bolide crater relaxation and O'Neill through-lithosphere cracking see same-step ridge/cooling updates.
        std::vector<double> postAdvectionLithosphereThicknessMeters(workingState.cellCount, 0.0);
        const bool hasUpdatedThermalLithosphere =
            workingState.thermalLithosphereThicknessMeters.size() == workingState.cellCount;
        const bool hasUpdatedDepletedKeel =
            workingState.depletedMantleKeelThicknessMeters.size() == workingState.cellCount;
        const bool hasKeelSurvival = localThermalKeelSurvival.size() == workingState.cellCount;
        const bool hasFluidMobility = thinShellInputs.fluidMobilityFactors.size() == workingState.cellCount;
        constexpr double minimumLithosphereThicknessMeters = 4000.0;
        for (std::uint32_t cellIndex = 0U; cellIndex < workingState.cellCount; ++cellIndex) {
            const double solidCoherence =
                hasFluidMobility ? std::clamp(1.0 - thinShellInputs.fluidMobilityFactors[cellIndex], 0.0, 1.0) : 1.0;
            const double thermalBaseMeters =
                hasUpdatedThermalLithosphere
                    ? (solidCoherence *
                       std::max(static_cast<double>(workingState.thermalLithosphereThicknessMeters[cellIndex]), 0.0))
                    : thinShellInputs.lithosphereThicknessMeters[cellIndex];
            const double keelMeters =
                hasUpdatedDepletedKeel
                    ? (std::clamp(static_cast<double>(workingState.depletedMantleKeelThicknessMeters[cellIndex]), 0.0,
                                  maximumDepletedMantleKeelThicknessMeters) *
                       solidCoherence *
                       (hasKeelSurvival ? std::clamp(localThermalKeelSurvival[cellIndex], 0.0, 1.0) : 1.0))
                    : 0.0;
            const double crustalColumnMeters = computeCellTotalCrustalThicknessMeters(workingState, cellIndex);
            postAdvectionLithosphereThicknessMeters[cellIndex] =
                std::max({thermalBaseMeters + keelMeters, crustalColumnMeters, minimumLithosphereThicknessMeters});
        }
        const crustalImpacts::CrustalImpactEvolutionInputs impactInputs{
            .planetRadiusMeters = workingState.planetRadiusMeters,
            .stepDurationSeconds = durationSeconds,
            .escapeVelocityMetersPerSecond = escapeVelocityMetersPerSecond,
            .bolideSpeciesCatalog = crustalImpacts::resolveBolideSpeciesCatalog(laws),
            .surfaceSkinTemperatureKelvin = workingState.surfaceSkinTemperatureKelvin,
            .structuralCrustSolidusTemperatureKelvin = targetProperties.solidusTemperatureKelvin,
            .structuralCrustLiquidusTemperatureKelvin = targetProperties.liquidusTemperatureKelvin,
            .surfaceGravityMetersPerSecondSquared = thinShellInputs.surfaceGravityMetersPerSecondSquared,
            .targetRockDensityKilogramsPerCubicMeter = targetProperties.rockDensityKilogramsPerCubicMeter,
            .targetSpecificHeatJoulesPerKilogramKelvin = targetProperties.specificHeatJoulesPerKilogramKelvin,
            .targetLatentHeatJoulesPerKilogram = targetProperties.latentHeatJoulesPerKilogram,
            .targetCohesionPascals = targetProperties.cohesionPascals,
            .lithosphereYieldStressPascals = thinShellInputs.intactYieldStressPascals,
            .lithosphereThicknessMeters = postAdvectionLithosphereThicknessMeters,
            .surfaceFluidMobilityFactors = thinShellInputs.fluidMobilityFactors,
            .plateVelocityEastMetersPerSecond = workingState.plateVelocityEastMetersPerSecond,
            .plateVelocityNorthMetersPerSecond = workingState.plateVelocityNorthMetersPerSecond,
            .strainRateInvariantPerSecond = workingState.strainRateInvariantPerSecond,
            .plasticDamage = workingState.plasticDamage,
            .stepDepositedSurfaceFluidThicknessMeters = stepDepositedFluidThicknessMeters,
            .stepSubductedCrustFraction = stepSubductedCrustFraction,
            .stepSeafloorCreationFraction = stepSeafloorCreationFraction,
            .historyLedger = mantleInputs.historyLedger,
            .historyRunIdentifier = mantleInputs.historyRunIdentifier,
            .historyPublishSequence = mantleInputs.historyPublishSequence,
        };
        crustalImpacts::CrustalImpactSurfaceFeedback impactFeedback{};
        const auto impactSummary = crustalImpacts::evolveCrustalImpacts(
            surfaceGrid, impactInputs, workingState.impactCatalog, &impactFeedback, workQueue);
        applyImpactSurfaceFeedback(surfaceGrid, lookup, upperMantleDensities, impactFeedback, workingState);

        if (impactFeedback.hasAnyStratigraphyOrReliefChange || impactSummary.newlyBakedBasinCount > 0U ||
            impactSummary.evictedAndBakedMacroCraterCount > 0U) {
            (void)compactSurfaceCapStratigraphy(lookup, workingState, workQueue);
            refreshCrustalAiryElevations(surfaceGrid, lookup, upperMantleDensities, dynamicTopography, workingState,
                                         workQueue);
        }
        if (impactFeedback.hasAnyThermalOrMeltChange) {
            (void)refreshSurfaceSkinTemperaturesAndAggregateColumns(
                mantleInputs.columnRadiatingSurfaceTemperaturesKelvin, workingState, &lookup, workQueue);
        }

        // CEB-26: Conservatively aggregate delivered bolide species mass and shock thermal energy onto 3D L_mantle
        // columns using Sinkhorn area-preserving weights in O(cellCount + mantleColumnCount * species) time and memory.
        const bool hasAreaPreservingWeights = mapping->barycentricMantleColumns.size() == workingState.cellCount &&
                                              mapping->areaPreservingMantleWeights.size() == workingState.cellCount;
        const bool hasParentColumnFallback = mapping->parentMantleColumnBySurfaceCell.size() == workingState.cellCount;
        if (mapping->mantleColumnCount > 0U && (hasAreaPreservingWeights || hasParentColumnFallback)) {
            const std::uint32_t mantleColumnCount = mapping->mantleColumnCount;
            if (!impactFeedback.bolideAccretionDeposits.empty()) {
                const double radiusSquared = workingState.planetRadiusMeters * workingState.planetRadiusMeters;
                std::array<std::uint8_t, maximumIndexedSpeciesKey> speciesToSlot{};
                speciesToSlot.fill(0xFFU);
                std::vector<std::uint8_t> activeSpeciesKeys;
                std::vector<double> cellSpeciesMassKilograms;
                for (const auto& deposit : impactFeedback.bolideAccretionDeposits) {
                    if (deposit.projectileSpeciesKey == 0U ||
                        deposit.projectileSpeciesKey >= maximumIndexedSpeciesKey ||
                        !(deposit.accretedMassKilograms > 0.0) || !std::isfinite(deposit.accretedMassKilograms) ||
                        deposit.cells.empty()) {
                        continue;
                    }
                    std::uint8_t speciesSlot = speciesToSlot[deposit.projectileSpeciesKey];
                    if (speciesSlot == 0xFFU) {
                        speciesSlot = static_cast<std::uint8_t>(activeSpeciesKeys.size());
                        speciesToSlot[deposit.projectileSpeciesKey] = speciesSlot;
                        activeSpeciesKeys.push_back(deposit.projectileSpeciesKey);
                        cellSpeciesMassKilograms.resize(
                            activeSpeciesKeys.size() * static_cast<std::size_t>(workingState.cellCount), 0.0);
                    }
                    world::CompensatedSum footprintVolumeSum{};
                    for (const auto& cellDeposit : deposit.cells) {
                        if (cellDeposit.cellIndex < workingState.cellCount && cellDeposit.thicknessMeters > 0.0) {
                            const double cellArea =
                                radiusSquared * surfaceGrid.cellSolidAnglesSteradians[cellDeposit.cellIndex];
                            world::accumulate(footprintVolumeSum, cellDeposit.thicknessMeters * cellArea);
                        }
                    }
                    const double totalFootprintVolume = world::combined(footprintVolumeSum);
                    if (!(totalFootprintVolume > 0.0)) {
                        continue;
                    }
                    const double inverseFootprintVolume = 1.0 / totalFootprintVolume;
                    const std::size_t cellSlotOffset =
                        static_cast<std::size_t>(speciesSlot) * static_cast<std::size_t>(workingState.cellCount);
                    for (const auto& cellDeposit : deposit.cells) {
                        if (cellDeposit.cellIndex >= workingState.cellCount || !(cellDeposit.thicknessMeters > 0.0)) {
                            continue;
                        }
                        const double cellArea =
                            radiusSquared * surfaceGrid.cellSolidAnglesSteradians[cellDeposit.cellIndex];
                        const double cellMassKilograms =
                            deposit.accretedMassKilograms *
                            ((cellDeposit.thicknessMeters * cellArea) * inverseFootprintVolume);
                        cellSpeciesMassKilograms[cellSlotOffset + cellDeposit.cellIndex] += cellMassKilograms;
                    }
                }
                if (!activeSpeciesKeys.empty()) {
                    std::vector<world::CompensatedSum> columnSpeciesMassSums(
                        activeSpeciesKeys.size() * static_cast<std::size_t>(mantleColumnCount));
                    for (std::size_t speciesSlot = 0U; speciesSlot < activeSpeciesKeys.size(); ++speciesSlot) {
                        const std::size_t cellSlotOffset =
                            speciesSlot * static_cast<std::size_t>(workingState.cellCount);
                        const std::size_t columnSlotOffset = speciesSlot * static_cast<std::size_t>(mantleColumnCount);
                        for (std::uint32_t cellIndex = 0U; cellIndex < workingState.cellCount; ++cellIndex) {
                            const double cellMassKilograms = cellSpeciesMassKilograms[cellSlotOffset + cellIndex];
                            if (!(cellMassKilograms > 0.0)) {
                                continue;
                            }
                            distributeSurfaceCellQuantityToMantleColumns(
                                *mapping, cellIndex, cellMassKilograms, hasAreaPreservingWeights,
                                hasParentColumnFallback, [&](std::uint32_t mantleColumn, double columnMass) {
                                    world::accumulate(columnSpeciesMassSums[columnSlotOffset + mantleColumn],
                                                      columnMass);
                                });
                        }
                    }
                    std::vector<std::uint8_t> sortedSpeciesOrder = activeSpeciesKeys;
                    std::ranges::sort(sortedSpeciesOrder);
                    result.columnImpactorAccretedMasses.reserve(static_cast<std::size_t>(mantleColumnCount) *
                                                                sortedSpeciesOrder.size());
                    for (std::uint32_t columnIndex = 0U; columnIndex < mantleColumnCount; ++columnIndex) {
                        for (const std::uint8_t speciesKey : sortedSpeciesOrder) {
                            const std::size_t columnSlotOffset = static_cast<std::size_t>(speciesToSlot[speciesKey]) *
                                                                 static_cast<std::size_t>(mantleColumnCount);
                            const double massKilograms =
                                world::combined(columnSpeciesMassSums[columnSlotOffset + columnIndex]);
                            if (massKilograms > 0.0) {
                                result.columnImpactorAccretedMasses.push_back(ColumnRecycledCrustMass{
                                    .mantleColumnIndex = columnIndex,
                                    .speciesKey = speciesKey,
                                    .massKilograms = massKilograms,
                                });
                            }
                        }
                    }
                }
            }
            if (impactFeedback.cellShockThermalEnergyJoules.size() == workingState.cellCount) {
                std::vector<world::CompensatedSum> columnEnergySums(mantleColumnCount);
                bool hasAnyEnergy = false;
                for (std::uint32_t cellIndex = 0U; cellIndex < workingState.cellCount; ++cellIndex) {
                    const double cellEnergyJoules = impactFeedback.cellShockThermalEnergyJoules[cellIndex];
                    if (!(cellEnergyJoules > 0.0) || !std::isfinite(cellEnergyJoules)) {
                        continue;
                    }
                    distributeSurfaceCellQuantityToMantleColumns(
                        *mapping, cellIndex, cellEnergyJoules, hasAreaPreservingWeights, hasParentColumnFallback,
                        [&](std::uint32_t mantleColumn, double columnEnergy) {
                            world::accumulate(columnEnergySums[mantleColumn], columnEnergy);
                            hasAnyEnergy = true;
                        });
                }
                if (hasAnyEnergy) {
                    result.columnImpactShockThermalEnergyJoules.resize(mantleColumnCount, 0.0);
                    for (std::uint32_t columnIndex = 0U; columnIndex < mantleColumnCount; ++columnIndex) {
                        result.columnImpactShockThermalEnergyJoules[columnIndex] =
                            world::combined(columnEnergySums[columnIndex]);
                    }
                }
            }
        }

        result.survivingMacroCraterCount = impactSummary.survivingMacroCraterCount;
        result.newlyBakedBasinCount = impactSummary.newlyBakedBasinCount;
        result.stepBolideCount = impactSummary.stepBolideCount;
        result.stepImpactorAccretedMassKilograms = impactSummary.stepImpactorAccretedMassKilograms;
        result.stepImpactorDeliveredKineticEnergyJoules = impactSummary.stepImpactorDeliveredKineticEnergyJoules;
        result.stepImpactorShockThermalEnergyJoules = impactFeedback.deliveredShockThermalEnergyJoules;
        result.stepImpactMeltVolumeCubicMeters = impactSummary.stepImpactMeltVolumeCubicMeters;
        result.meanImpactFluencePerSquareKilometer = impactSummary.meanImpactFluencePerSquareKilometer;
    }

    if (!workingState.surfaceElevationMeters.empty()) {
        const auto [minimumIterator, maximumIterator] =
            std::ranges::minmax_element(workingState.surfaceElevationMeters);
        result.peakSurfaceReliefMeters =
            std::max(0.0, static_cast<double>(*maximumIterator) - static_cast<double>(*minimumIterator));
    }
    result.state = std::move(workingState);
    return result;
}

} // namespace derivean::simulation::crustalSurface
