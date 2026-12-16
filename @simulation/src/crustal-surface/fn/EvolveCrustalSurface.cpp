#include "crustal-surface/fn/EvolveCrustalSurface.hpp"

#include "crustal-impacts/fn/EvolveCrustalImpacts.hpp"
#include "crustal-surface/fn/AdvectCrustalStratigraphy.hpp"
#include "crustal-surface/fn/BuildThinShellPlateOperator.hpp"
#include "crustal-surface/fn/CrustalStratigraphyHelpers.hpp"
#include "crustal-surface/fn/EvolveSurfaceFluidTransport.hpp"
#include "crustal-surface/fn/InitializeCrustalSurface.hpp"
#include "crustal-surface/fn/PopulateThinShellInputs.hpp"
#include "crustal-surface/fn/SolveViscoPlasticPlateMotion.hpp"
#include "matter/fn/MaterialFields.hpp"
#include "spherical-multigrid/fn/AcquireSphericalGridHierarchy.hpp"

#include <algorithm>
#include <cmath>
#include <vector>

namespace derivean::simulation::crustalSurface {
namespace {

// Resolves each cell's topmost non-volatile structural rock solidus strictly from EOS metadata (zero species checks).
[[nodiscard]] std::vector<double> computeCellStructuralCrustSolidusKelvin(const CrustalSurfaceState& state,
                                                                          const SpeciesPropertyLookup& lookup) {
    const std::uint32_t cellCount = state.cellCount;
    std::vector<double> solidusTemperaturesKelvin(cellCount, 1320.0);
    for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        double selectedSolidusKelvin = 1320.0;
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
            selectedSolidusKelvin = std::max(equation.solidus.referenceTemperatureKelvin, 500.0);
            break;
        }
        solidusTemperaturesKelvin[cellIndex] = selectedSolidusKelvin;
    }
    return solidusTemperaturesKelvin;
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

    ThinShellCellInputs thinShellInputs{};
    std::vector<double> upperMantleTemperatures;
    std::vector<double> upperMantleDensities;
    std::vector<double> dynamicTopography;
    populateThinShellInputs(surfaceGrid, *mapping, fields, states, lookup, mantleInputs, workingState, thinShellInputs,
                            upperMantleTemperatures, upperMantleDensities, dynamicTopography, workQueue);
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
        result.picardIterationsCompleted = plateResult->picardIterationsCompleted;
        result.totalLinearSolverIterations = plateResult->totalLinearSolverIterations;
    }

    // Decay prior-step residual surface fluid heat flux using actual EOS surface-cap thermal properties and refresh
    // surfaceSkinTemperatureKelvin BEFORE stratigraphic metamorphism reads it so stale prior flux cannot perturb rock
    // metamorphism or crustal anatexis.
    if (durationSeconds > 0.0) {
        decayResidualSurfaceFluidHeatFlux(lookup, durationSeconds, workingState);
    }
    (void)refreshSurfaceSkinTemperaturesAndAggregateColumns(mantleInputs.columnRadiatingSurfaceTemperaturesKelvin,
                                                            workingState, &lookup);

    if (configuration.enableStratigraphyAdvection) {
        const StratigraphyEvolutionInputs stratigraphyInputs{
            .surfaceGravityMetersPerSecondSquared = thinShellInputs.surfaceGravityMetersPerSecondSquared,
            .lithosphereThicknessMeters = thinShellInputs.lithosphereThicknessMeters,
            .asthenosphereViscosityPascalSeconds = thinShellInputs.asthenosphereViscosityPascalSeconds,
            .upperMantleTemperatureKelvin = upperMantleTemperatures,
            .upperMantleDensityKilogramsPerCubicMeter = upperMantleDensities,
            .dynamicTopographyMeters = dynamicTopography,
            .columnDifferentiatedCrustIncrements = mantleInputs.columnDifferentiatedCrustIncrements,
        };
        const StratigraphicPetrologySummary petrologySummary = evolveCrustalStratigraphy(
            surfaceGrid, *mapping, lookup, stratigraphyInputs, durationSeconds, configuration, workingState, workQueue);
        result.delaminatedCrustVolumeCubicMeters = petrologySummary.delaminatedCrustVolumeCubicMeters;
        result.delaminatedCrustMassKilograms = petrologySummary.delaminatedCrustMassKilograms;
        result.thermallyAblatedCrustVolumeCubicMeters = petrologySummary.thermallyAblatedCrustVolumeCubicMeters;
        result.thermallyAblatedCrustMassKilograms = petrologySummary.thermallyAblatedCrustMassKilograms;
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
    } else if (compactSurfaceCapStratigraphy(lookup, workingState)) {
        refreshCrustalAiryElevations(surfaceGrid, lookup, upperMantleDensities, dynamicTopography, workingState,
                                     workQueue);
    }

    (void)refreshSurfaceSkinTemperaturesAndAggregateColumns(mantleInputs.columnRadiatingSurfaceTemperaturesKelvin,
                                                            workingState, &lookup);

    if (configuration.enableImpactBombardment && durationSeconds > 0.0) {
        if (workingState.impactCatalog.bombardmentSeed == 0U) {
            workingState.impactCatalog = crustalImpacts::initializeImpactCraterCatalog(fields, workingState.cellCount);
        }
        const std::vector<double> cellSolidusTemperaturesKelvin =
            computeCellStructuralCrustSolidusKelvin(workingState, lookup);
        const crustalImpacts::CrustalImpactEvolutionInputs impactInputs{
            .planetRadiusMeters = workingState.planetRadiusMeters,
            .stepDurationSeconds = durationSeconds,
            .surfaceSkinTemperatureKelvin = workingState.surfaceSkinTemperatureKelvin,
            .structuralCrustSolidusTemperatureKelvin = cellSolidusTemperaturesKelvin,
            .surfaceGravityMetersPerSecondSquared = thinShellInputs.surfaceGravityMetersPerSecondSquared,
            .plateVelocityEastMetersPerSecond = workingState.plateVelocityEastMetersPerSecond,
            .plateVelocityNorthMetersPerSecond = workingState.plateVelocityNorthMetersPerSecond,
            .strainRateInvariantPerSecond = workingState.strainRateInvariantPerSecond,
            .plasticDamage = workingState.plasticDamage,
            .stepDepositedSurfaceFluidThicknessMeters = stepDepositedFluidThicknessMeters,
        };
        const auto impactSummary =
            crustalImpacts::evolveCrustalImpacts(surfaceGrid, impactInputs, workingState.impactCatalog);
        result.survivingMacroCraterCount = impactSummary.survivingMacroCraterCount;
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
