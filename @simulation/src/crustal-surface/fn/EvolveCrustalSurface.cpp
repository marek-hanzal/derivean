#include "crustal-surface/fn/EvolveCrustalSurface.hpp"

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

    if (configuration.enableStratigraphyAdvection) {
        const StratigraphyEvolutionInputs stratigraphyInputs{
            .surfaceGravityMetersPerSecondSquared = thinShellInputs.surfaceGravityMetersPerSecondSquared,
            .lithosphereThicknessMeters = thinShellInputs.lithosphereThicknessMeters,
            .asthenosphereViscosityPascalSeconds = thinShellInputs.asthenosphereViscosityPascalSeconds,
            .upperMantleTemperatureKelvin = upperMantleTemperatures,
            .upperMantleDensityKilogramsPerCubicMeter = upperMantleDensities,
            .dynamicTopographyMeters = dynamicTopography,
            .columnNewLowerCrustThicknessMeters = mantleInputs.columnNewLowerCrustThicknessMeters,
            .columnNewLowerCrustSpeciesKeys = mantleInputs.columnNewLowerCrustSpeciesKeys,
            .columnNewUpperCrustThicknessMeters = mantleInputs.columnNewUpperCrustThicknessMeters,
            .columnNewUpperCrustSpeciesKeys = mantleInputs.columnNewUpperCrustSpeciesKeys,
        };
        evolveCrustalStratigraphy(surfaceGrid, *mapping, lookup, stratigraphyInputs, durationSeconds, configuration,
                                  workingState, workQueue);
    }

    if (configuration.enableSurfaceFluidTransport) {
        const auto fluidSummary = evolveSurfaceFluidTransport(
            surfaceGrid, *mapping, lookup, mantleInputs.surfaceFluidSources,
            thinShellInputs.surfaceGravityMetersPerSecondSquared, durationSeconds, configuration, workingState);
        result.totalEmplacedSurfaceFluidVolumeCubicMeters = fluidSummary.totalEmplacedFluidVolumeCubicMeters;
        result.surfaceFluidVolumeConservationRelativeError = fluidSummary.relativeVolumeConservationError;
        result.totalCondensedVolatileVolumeCubicMeters = fluidSummary.totalCondensedVolatileVolumeCubicMeters;
        if (fluidSummary.wettedCellCount > 0U || fluidSummary.totalCondensedVolatileVolumeCubicMeters > 0.0) {
            refreshCrustalAiryElevations(surfaceGrid, lookup, upperMantleDensities, dynamicTopography, workingState,
                                         workQueue);
        }
    }

    (void)refreshSurfaceSkinTemperaturesAndAggregateColumns(mantleInputs.columnRadiatingSurfaceTemperaturesKelvin,
                                                            workingState);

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
