// Cohesive crustal surface evolution orchestrator (337 lines): coordinates thin-shell plate motion, conservative
// stratigraphy advection and petrology, surface fluid transport, and physical bolide bombardment feedback.
#include "crustal-surface/fn/EvolveCrustalSurface.hpp"

#include "crustal-impacts/fn/EvolveCrustalImpacts.hpp"
#include "crustal-impacts/fn/GenerateBolideImpactStream.hpp"
#include "crustal-surface/fn/AdvectCrustalStratigraphy.hpp"
#include "crustal-surface/fn/ApplyImpactSurfaceFeedback.hpp"
#include "crustal-surface/fn/BuildThinShellPlateOperator.hpp"
#include "crustal-surface/fn/CrustalStratigraphyHelpers.hpp"
#include "crustal-surface/fn/EvolveSurfaceFluidTransport.hpp"
#include "crustal-surface/fn/InitializeCrustalSurface.hpp"
#include "crustal-surface/fn/PopulateThinShellInputs.hpp"
#include "crustal-surface/fn/SolveViscoPlasticPlateMotion.hpp"
#include "gravity/constant/NewtonianGravitationalConstant.hpp"
#include "matter/fn/MaterialFields.hpp"
#include "matter/fn/MaterialTotals.hpp"
#include "spherical-multigrid/fn/AcquireSphericalGridHierarchy.hpp"
#include "work-queue/service/WorkQueue.hpp"

#include <algorithm>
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

// Resolves each cell's topmost non-volatile structural rock EOS properties strictly from metadata in parallel.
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

    constexpr std::size_t chunkSize = 4096U;
    const std::size_t chunkCount =
        std::max<std::size_t>(1U, (static_cast<std::size_t>(cellCount) + chunkSize - 1U) / chunkSize);
    const auto resolveChunk = [&](std::size_t chunkIndex) noexcept {
        const auto beginCell = static_cast<std::uint32_t>(chunkIndex * chunkSize);
        const auto endCell = static_cast<std::uint32_t>(
            std::min<std::size_t>(static_cast<std::size_t>(beginCell) + chunkSize, cellCount));
        for (std::uint32_t cellIndex = beginCell; cellIndex < endCell; ++cellIndex) {
            double solidusKelvin = 1320.0;
            double liquidusKelvin = 1520.0;
            double rockDensity = 2950.0;
            double specificHeat = 1250.0;
            double latentHeat = 5.5e5;
            double cohesion = 20.0e6;
            for (int layer = static_cast<int>(crustalStratigraphyLayerCount) - 1; layer >= 0; --layer) {
                const auto layerIndex = static_cast<std::uint32_t>(layer);
                const float thickness = state.layerThicknessMeters[layerIndex][cellIndex];
                if (layerIndex != basementLayerIndex && !(thickness > 1.0F)) {
                    continue;
                }
                const std::uint8_t primaryKey = state.layerPrimarySpeciesKeys[layerIndex][cellIndex];
                if (primaryKey >= maximumIndexedSpeciesKey || lookup.equations[primaryKey] == nullptr) {
                    continue;
                }
                const auto& equation = *lookup.equations[primaryKey];
                if (equation.volatileCondensationTemperatureKelvin > 0.0 && layerIndex != basementLayerIndex) {
                    continue;
                }
                solidusKelvin = std::max(equation.solidus.referenceTemperatureKelvin, 500.0);
                liquidusKelvin = equation.liquidus.has_value()
                                     ? std::max(equation.liquidus->referenceTemperatureKelvin, solidusKelvin)
                                     : (solidusKelvin + std::max(equation.meltingBandKelvin, 50.0));
                rockDensity = std::max(equation.referenceDensityKilogramsPerCubicMeter, 500.0);
                specificHeat = std::max(equation.specificHeatCapacityJoulesPerKilogramKelvin, 100.0);
                latentHeat = std::max(equation.latentHeatOfFusionJoulesPerKilogram, 0.0);
                cohesion = std::max(equation.cohesionPascals, 1.0e5);
                break;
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
    if (workingState.subductedSlabNegativeBuoyancyKilogramsPerSquareMeter.size() != surfaceGrid.totalCellCount) {
        workingState.subductedSlabNegativeBuoyancyKilogramsPerSquareMeter.assign(surfaceGrid.totalCellCount, 0.0F);
    }
    if (workingState.subductedSlabPullDirectionEast.size() != surfaceGrid.totalCellCount) {
        workingState.subductedSlabPullDirectionEast.assign(surfaceGrid.totalCellCount, 0.0F);
    }
    if (workingState.subductedSlabPullDirectionNorth.size() != surfaceGrid.totalCellCount) {
        workingState.subductedSlabPullDirectionNorth.assign(surfaceGrid.totalCellCount, 0.0F);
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
    std::vector<double> thermalLithosphereThicknesses;
    std::vector<double> thermalNegativeBuoyancyMass;
    populateThinShellInputs(surfaceGrid, *mapping, fields, states, lookup, mantleInputs, workingState, configuration,
                            thinShellInputs, upperMantleTemperatures, upperMantleDensities, dynamicTopography,
                            thermalLithosphereThicknesses, &thermalNegativeBuoyancyMass, workQueue);
    thinShellInputs.freeSurfaceStabilizationDurationSeconds = std::max(durationSeconds, 0.0);

    CrustalSurfaceResult result{};
    if (configuration.enablePlateSolver) {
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
    }

    if (configuration.enableStratigraphyAdvection) {
        const StratigraphyEvolutionInputs stratigraphyInputs{
            .surfaceGravityMetersPerSecondSquared = thinShellInputs.surfaceGravityMetersPerSecondSquared,
            .lithosphereThicknessMeters = thermalLithosphereThicknesses,
            .asthenosphereViscosityPascalSeconds = thinShellInputs.asthenosphereViscosityPascalSeconds,
            .upperMantleTemperatureKelvin = upperMantleTemperatures,
            .upperMantleDensityKilogramsPerCubicMeter = upperMantleDensities,
            .dynamicTopographyMeters = dynamicTopography,
            .columnDifferentiatedCrustIncrements = mantleInputs.columnDifferentiatedCrustIncrements,
            .thermalNegativeBuoyancyMassPerSquareMeter = thermalNegativeBuoyancyMass,
            .fluidMobilityFactors = thinShellInputs.fluidMobilityFactors,
        };
        std::vector<double> trenchFlexuralDrawdownMeters;
        const StratigraphicPetrologySummary petrologySummary =
            evolveCrustalStratigraphy(surfaceGrid, *mapping, lookup, stratigraphyInputs, durationSeconds, configuration,
                                      workingState, workQueue, &trenchFlexuralDrawdownMeters);
        if (trenchFlexuralDrawdownMeters.size() == dynamicTopography.size()) {
            for (std::size_t cellIndex = 0U; cellIndex < dynamicTopography.size(); ++cellIndex) {
                dynamicTopography[cellIndex] += trenchFlexuralDrawdownMeters[cellIndex];
            }
        }
        result.delaminatedCrustVolumeCubicMeters = petrologySummary.delaminatedCrustVolumeCubicMeters;
        result.delaminatedCrustMassKilograms = petrologySummary.delaminatedCrustMassKilograms;
        result.thermallyAblatedCrustVolumeCubicMeters = petrologySummary.thermallyAblatedCrustVolumeCubicMeters;
        result.thermallyAblatedCrustMassKilograms = petrologySummary.thermallyAblatedCrustMassKilograms;
        result.subductedCrustVolumeCubicMeters = petrologySummary.subductedCrustVolumeCubicMeters;
        result.subductedCrustMassKilograms = petrologySummary.subductedCrustMassKilograms;
        result.arcEmplacedCrustVolumeCubicMeters = petrologySummary.arcEmplacedCrustVolumeCubicMeters;
        result.arcEmplacedCrustMassKilograms = petrologySummary.arcEmplacedCrustMassKilograms;
        result.channelFlowTransportedVolumeCubicMeters = petrologySummary.channelFlowTransportedVolumeCubicMeters;
        result.activeSubductionTrenchCellCount = petrologySummary.activeSubductionTrenchCellCount;
        result.activeVolcanicArcCellCount = petrologySummary.activeVolcanicArcCellCount;
        result.arcFluxFiftyPercentAreaFraction = petrologySummary.arcFluxFiftyPercentAreaFraction;
        result.arcFluxNinetyPercentAreaFraction = petrologySummary.arcFluxNinetyPercentAreaFraction;
    }

    std::vector<float> stepDepositedFluidThicknessMeters(workingState.cellCount, 0.0F);
    if (configuration.enableSurfaceFluidTransport) {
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
    } else if (compactSurfaceCapStratigraphy(lookup, workingState, workQueue)) {
        refreshCrustalAiryElevations(surfaceGrid, lookup, upperMantleDensities, dynamicTopography, workingState,
                                     workQueue);
    }

    (void)refreshSurfaceSkinTemperaturesAndAggregateColumns(mantleInputs.columnRadiatingSurfaceTemperaturesKelvin,
                                                            workingState, &lookup, workQueue);

    if (configuration.enableImpactBombardment && durationSeconds > 0.0) {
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
            .lithosphereThicknessMeters = thinShellInputs.lithosphereThicknessMeters,
            .plateVelocityEastMetersPerSecond = workingState.plateVelocityEastMetersPerSecond,
            .plateVelocityNorthMetersPerSecond = workingState.plateVelocityNorthMetersPerSecond,
            .strainRateInvariantPerSecond = workingState.strainRateInvariantPerSecond,
            .plasticDamage = workingState.plasticDamage,
            .stepDepositedSurfaceFluidThicknessMeters = stepDepositedFluidThicknessMeters,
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

        result.survivingMacroCraterCount = impactSummary.survivingMacroCraterCount;
        result.newlyBakedBasinCount = impactSummary.newlyBakedBasinCount;
        result.stepBolideCount = impactSummary.stepBolideCount;
        result.stepImpactorAccretedMassKilograms = impactSummary.stepImpactorAccretedMassKilograms;
        result.stepImpactorDeliveredKineticEnergyJoules = impactSummary.stepImpactorDeliveredKineticEnergyJoules;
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
