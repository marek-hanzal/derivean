#include "regional-crust-cascade/fn/SolveStageAMacroTile.hpp"

#include "regional-crust-cascade/constant/RegionalCrustCascadeConstants.hpp"
#include "regional-crust-cascade/fn/ApplyStageABrittleShearLocalization.hpp"
#include "regional-crust-cascade/fn/FocusActiveFluidConduits.hpp"
#include "regional-crust-cascade/fn/InitializeStageAMacroTile.hpp"
#include "regional-crust-cascade/fn/RedistributeSurfaceFluidEdifices.hpp"
#include "regional-crust-cascade/fn/SplatTileImpactCraters.hpp"
#include "regional-crust-cascade/fn/StepConservativeDryHillslope.hpp"
#include "regional-crust-cascade/fn/StepConservativeGravityCurrent.hpp"
#include "regional-crust-cascade/fn/StepStageATectonicFlexure.hpp"

#include <algorithm>
#include <cstddef>
#include <vector>

namespace derivean::engine::regionalCrustCascade {
namespace {

constexpr std::uint32_t sideCells = regionalTileTotalSideCells;
constexpr std::size_t totalCells = regionalTileTotalCellCount;

template <typename Body> void runRowBatches(core::WorkQueue* workQueue, Body&& body) {
    constexpr std::uint32_t rowsPerBatch = 16U;
    const std::size_t batchCount = (static_cast<std::size_t>(sideCells) + rowsPerBatch - 1U) / rowsPerBatch;
    if (workQueue != nullptr && batchCount > 1U) {
        workQueue->runBatch(batchCount, [&](std::size_t batchIndex) noexcept {
            const std::uint32_t beginRow = static_cast<std::uint32_t>(batchIndex * rowsPerBatch);
            const std::uint32_t endRow = std::min(beginRow + rowsPerBatch, sideCells);
            body(beginRow, endRow);
        });
    } else {
        body(0U, sideCells);
    }
}

} // namespace

RegionalCrustTile solveStageAMacroTile(const RegionalCrustSourceView& sourceView, const RegionalCrustTileKey& tileKey,
                                       std::uint32_t faceGridResolution, core::WorkQueue* workQueue) {
    RegionalCrustTile tile{};
    tile.key = tileKey;
    tile.faceGridResolution = faceGridResolution;
    tile.planetRadiusMeters = sourceView.planetRadiusMeters;
    if (sourceView.surfaceGrid == nullptr || faceGridResolution == 0U) {
        tile.isTriviallyFlat = true;
        return tile;
    }

    StageAKinematicFields kinematic{};
    const auto initialization =
        initializeStageAMacroTile(sourceView, tileKey, faceGridResolution, tile, kinematic, workQueue);

    const auto craters = splatTileImpactCraters(sourceView, tileKey.faceIndex, tileKey.tileX, tileKey.tileY,
                                                faceGridResolution, initialization.unitDirections,
                                                initialization.touchedVoronoiCells, true, 0U, 1U, workQueue);

    // Zero-cost short-circuit on flat molten ocean / uniform sphere (exact 0.000000000 m perturbation).
    if (initialization.maximumPlasticDamage == 0.0f && initialization.maximumStrainRatePerSecond == 0.0f &&
        initialization.maximumEmplacedFluidMeters == 0.0f &&
        (initialization.maximumBaseElevationMeters - initialization.minimumBaseElevationMeters) < 1.0e-3 &&
        craters.appliedCraterCount == 0U) {
        tile.isTriviallyFlat = true;
        tile.minimumElevationMeters = static_cast<float>(initialization.minimumBaseElevationMeters);
        tile.maximumElevationMeters = static_cast<float>(initialization.maximumBaseElevationMeters);
        tile.principalAxisU.assign(totalCells, 1.0f);
        tile.principalAxisV.assign(totalCells, 0.0f);
        tile.principalAnisotropy.assign(totalCells, 0.0f);
        tile.tectonicConvergence.assign(totalCells, 0.0f);
        return tile;
    }

    // Compute regional tectonic stress orientation on pre-crater L_surface topography (stencil radius 1).
    computeStageATectonicStressField(tile.elevationMeters, kinematic, tile.principalAxisU, tile.principalAxisV,
                                     tile.principalAnisotropy, tile.tectonicConvergence, workQueue);

    // Strictly conservative finite-volume brittle shear localization & fault-block escarpment throw (radius 1).
    applyStageABrittleShearLocalization(sourceView, initialization.unitDirections, initialization.touchedVoronoiCells,
                                        kinematic, tile, workQueue);

    // Conserved-volume localized buoyant-fluid edifices (shields, fissure ridges, steep domes + drained conduits).
    const bool hasLocalizedFluid = redistributeSurfaceFluidEdifices(
        sourceView, initialization.unitDirections, initialization.touchedVoronoiCells, kinematic, tile, workQueue);

    // Exact Stefan-Boltzmann glowing thermal conduit focusing without double-counting fluid topography.
    applyActiveFluidConduitLocalization(sourceView, initialization.unitDirections, initialization.touchedVoronoiCells,
                                        kinematic.spacingU, kinematic.spacingV, tile.principalAxisU,
                                        tile.principalAxisV, tile, false);

    if (craters.appliedCraterCount > 0U) {
        tile.hasAnyEjecta = craters.hasAnyEjecta;
        runRowBatches(workQueue, [&](std::uint32_t beginRow, std::uint32_t endRow) noexcept {
            for (std::uint32_t row = beginRow; row < endRow; ++row) {
                const std::size_t rowOffset = static_cast<std::size_t>(row) * sideCells;
                for (std::uint32_t column = 0U; column < sideCells; ++column) {
                    const std::size_t cellIndex = rowOffset + column;
                    tile.elevationMeters[cellIndex] += craters.elevationDeltaMeters[cellIndex];
                    tile.exhumationDepthMeters[cellIndex] += craters.excavationDepthMeters[cellIndex];
                    const float baseDamage = tile.rockDamage[cellIndex];
                    tile.rockDamage[cellIndex] = std::clamp(
                        baseDamage + (1.0f - baseDamage) * craters.brecciaDamageBoost[cellIndex], 0.0f, 1.0f);
                    tile.ejectaOpacity[cellIndex] = craters.ejectaOpacity[cellIndex];
                    tile.ejectaExhumationDepthMeters[cellIndex] =
                        tile.exhumationDepthMeters[cellIndex] + craters.excavatedEjectaStrataDepthMeters[cellIndex];
                }
            }
        });
    }

    // Synchronous 12-iteration continuum solve + 3 conservative gravity-current steps (total stencil radius
    // = 1 + 1 + 12 + 3 = 17 <= 20 -> exact < 1 mm tile seams across Stage A and parent-child Stage B).
    std::vector<float> deflection(totalCells, 0.0f);
    std::vector<float> bendingMoment(totalCells, 0.0f);
    std::vector<float> nextDamage(totalCells, 0.0f);
    std::vector<float> nextDeflection(totalCells, 0.0f);
    std::vector<float> nextMoment(totalCells, 0.0f);
    std::vector<float> deltaDeflection(totalCells, 0.0f);
    ConservativeHillslopeScratch hillslopeScratch{};
    const bool hasDamage =
        initialization.maximumPlasticDamage > 0.0f || initialization.maximumStrainRatePerSecond > 0.0f;
    const bool hasFluid = hasLocalizedFluid || initialization.maximumEmplacedFluidMeters > 0.1f;

    const ConservativeHillslopeParameters hillslopeParameters{
        .sideCells = sideCells,
        .baseDiffusivityStepSquareMeters = 1'600.0f,
        .talusReferenceThicknessMeters = 4.0f,
        .intactSlopeHeadroom = 0.72f,
        .jointAnisotropyStrength = 0.45f,
        .zeroExteriorBoundaryFlux = false,
    };

    const double gravityMetersPerSecondSquared =
        (sourceView.impactCatalog != nullptr && sourceView.impactCatalog->referenceGravityMetersPerSecondSquared > 0.1)
            ? std::clamp(sourceView.impactCatalog->referenceGravityMetersPerSecondSquared, 0.1, 100.0)
            : 9.81;

    for (std::uint32_t iteration = 0U; iteration < stageASolverIterationCount; ++iteration) {
        if (hasDamage) {
            stepStageAFlexuralAndDamageLocalization(kinematic, tile.principalAxisU, tile.principalAxisV,
                                                    tile.tectonicConvergence, tile.elevationMeters, tile.rockDamage,
                                                    deflection, bendingMoment, nextDamage, nextDeflection, nextMoment,
                                                    deltaDeflection, workQueue);
        }
        stepConservativeRoeringDryHillslope(
            hillslopeParameters, kinematic.spacingU, kinematic.spacingV, kinematic.cellArea, tile.rockDamage,
            tile.caprockCompetence, tile.principalAxisU, tile.principalAxisV, tile.principalAnisotropy,
            tile.elevationMeters, tile.talusThicknessMeters, tile.exhumationDepthMeters, hillslopeScratch, workQueue);
        if (hasDamage) {
            tile.rockDamage.swap(nextDamage);
            runRowBatches(workQueue, [&](std::uint32_t beginRow, std::uint32_t endRow) noexcept {
                for (std::uint32_t row = beginRow; row < endRow; ++row) {
                    const std::size_t rowOffset = static_cast<std::size_t>(row) * sideCells;
                    for (std::uint32_t column = 0U; column < sideCells; ++column) {
                        tile.elevationMeters[rowOffset + column] += deltaDeflection[rowOffset + column];
                    }
                }
            });
        }
        if (hasFluid && (iteration == 2U || iteration == 6U || iteration == 10U)) {
            stepConservativeSurfaceFluidGravityCurrent(
                sideCells, gravityMetersPerSecondSquared, 420.0, kinematic.spacingU, kinematic.spacingV,
                kinematic.cellArea, kinematic.fluidDensityKilogramsPerCubicMeter, kinematic.fluidViscosityPascalSeconds,
                tile.elevationMeters, tile.emplacedFluidThicknessMeters, hillslopeScratch, workQueue);
        }
    }

    auto [minimumIterator, maximumIterator] = std::ranges::minmax_element(tile.elevationMeters);
    tile.minimumElevationMeters = *minimumIterator;
    tile.maximumElevationMeters = *maximumIterator;
    return tile;
}

} // namespace derivean::engine::regionalCrustCascade
