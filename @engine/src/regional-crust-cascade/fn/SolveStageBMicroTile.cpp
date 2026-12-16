#include "regional-crust-cascade/fn/SolveStageBMicroTile.hpp"

#include "crustal-impacts/constant/ImpactScalingConstants.hpp"
#include "regional-crust-cascade/constant/RegionalCrustCascadeConstants.hpp"
#include "regional-crust-cascade/fn/FocusActiveFluidConduits.hpp"
#include "regional-crust-cascade/fn/SplatTileImpactCraters.hpp"
#include "regional-crust-cascade/fn/StepConservativeDryHillslope.hpp"
#include "regional-crust-cascade/fn/StepConservativeGravityCurrent.hpp"
#include "regional-crust-cascade/fn/StepStageBConjugateJointing.hpp"
#include "regional-crust-cascade/fn/UpsampleStageAToStageB.hpp"

#include <algorithm>
#include <cstddef>
#include <vector>

namespace derivean::engine::regionalCrustCascade {
namespace {

constexpr std::uint32_t sideCells = regionalTileTotalSideCells;
constexpr std::size_t totalCells = regionalTileTotalCellCount;

template <typename Body> void runStageBRowBatches(core::WorkQueue* workQueue, Body&& body) {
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

RegionalCrustTile solveStageBMicroTile(const RegionalCrustSourceView& sourceView,
                                       const RegionalCrustTile& parentStageATile, const RegionalCrustTileKey& tileKey,
                                       std::uint32_t stageBGridResolution, core::WorkQueue* workQueue) {
    RegionalCrustTile tile{};
    tile.key = tileKey;
    tile.faceGridResolution = stageBGridResolution;
    tile.planetRadiusMeters = sourceView.planetRadiusMeters;
    if (sourceView.surfaceGrid == nullptr || stageBGridResolution == 0U ||
        parentStageATile.elevationMeters.size() != totalCells) {
        tile.isTriviallyFlat = true;
        return tile;
    }

    const bool hasPotentialMesoscaleCraters =
        sourceView.impactCatalog != nullptr && sourceView.impactSpatialIndex != nullptr &&
        sourceView.impactSpatialIndex->hasAnyActiveCraters &&
        sourceView.impactCatalog->cellImpactFluencePerSquareKilometer.size() == sourceView.surfaceGrid->totalCellCount;
    if (parentStageATile.isTriviallyFlat && !hasPotentialMesoscaleCraters) {
        tile.isTriviallyFlat = true;
        tile.minimumElevationMeters = parentStageATile.minimumElevationMeters;
        tile.maximumElevationMeters = parentStageATile.maximumElevationMeters;
        tile.elevationMeters.assign(totalCells, parentStageATile.minimumElevationMeters);
        tile.rockDamage.assign(totalCells, 0.0f);
        tile.talusThicknessMeters.assign(totalCells, 0.0f);
        tile.exhumationDepthMeters.assign(totalCells, 0.0f);
        tile.caprockCompetence.assign(totalCells, 0.75f);
        tile.ejectaOpacity.assign(totalCells, 0.0f);
        tile.ejectaExhumationDepthMeters.assign(totalCells, 0.0f);
        return tile;
    }

    auto upsampled = upsampleStageAToStageB(sourceView, parentStageATile, tileKey, stageBGridResolution,
                                            hasPotentialMesoscaleCraters, tile, workQueue);

    // Splat ONLY mesoscale bands 1-3 (40 m - 1,200 m; macro + Band 0 live in parent Stage A).
    const auto craters = splatTileImpactCraters(
        sourceView, tileKey.faceIndex, tileKey.tileX, tileKey.tileY, stageBGridResolution, upsampled.unitDirections,
        upsampled.touchedVoronoiCells, false, 1U, simulation::crustalImpacts::mesoscaleBandCount, workQueue);
    if (parentStageATile.isTriviallyFlat && craters.appliedCraterCount == 0U) {
        tile.isTriviallyFlat = true;
        tile.minimumElevationMeters = parentStageATile.minimumElevationMeters;
        tile.maximumElevationMeters = parentStageATile.maximumElevationMeters;
        return tile;
    }

    if (craters.appliedCraterCount > 0U) {
        tile.hasAnyEjecta = tile.hasAnyEjecta || craters.hasAnyEjecta;
        runStageBRowBatches(workQueue, [&](std::uint32_t beginRow, std::uint32_t endRow) noexcept {
            for (std::uint32_t row = beginRow; row < endRow; ++row) {
                const std::size_t rowOffset = static_cast<std::size_t>(row) * sideCells;
                for (std::uint32_t column = 0U; column < sideCells; ++column) {
                    const std::size_t cellIndex = rowOffset + column;
                    tile.elevationMeters[cellIndex] += craters.elevationDeltaMeters[cellIndex];
                    tile.exhumationDepthMeters[cellIndex] += craters.excavationDepthMeters[cellIndex];
                    const float baseDamage = tile.rockDamage[cellIndex];
                    tile.rockDamage[cellIndex] = std::clamp(
                        baseDamage + (1.0f - baseDamage) * craters.brecciaDamageBoost[cellIndex], 0.0f, 1.0f);
                    const float newEjecta = craters.ejectaOpacity[cellIndex];
                    if (newEjecta > 0.0f) {
                        const float oldEjecta = tile.ejectaOpacity[cellIndex];
                        const float combinedOpacity =
                            std::clamp(oldEjecta + (1.0f - oldEjecta) * newEjecta, 0.0f, 1.0f);
                        const float newDepth =
                            tile.exhumationDepthMeters[cellIndex] + craters.excavatedEjectaStrataDepthMeters[cellIndex];
                        const float blendWeight = newEjecta / std::max(oldEjecta + newEjecta, 1.0e-5f);
                        tile.ejectaExhumationDepthMeters[cellIndex] =
                            tile.ejectaExhumationDepthMeters[cellIndex] * (1.0f - blendWeight) + newDepth * blendWeight;
                        tile.ejectaOpacity[cellIndex] = combinedOpacity;
                    }
                }
            }
        });
    }

    // Synchronous 14-iteration micro-scale brittle jointing + differential stratigraphic cliff benches + strictly
    // mass-conserving Roering (1999) dry rockfall + optional 4-step gravity-current lobe evolution
    // (total stencil radius <= 18 <= 22 -> exact < 1 mm tile seams).
    const std::vector<float> initialDamage = tile.rockDamage;
    std::vector<float> jointDamage(totalCells, 0.0f);
    for (std::size_t cellIndex = 0U; cellIndex < totalCells; ++cellIndex) {
        jointDamage[cellIndex] = 0.25f * initialDamage[cellIndex];
    }
    std::vector<float> nextJointDamage(totalCells, 0.0f);
    std::vector<float> effectiveDamage = tile.rockDamage;
    std::vector<float> effectiveCompetence = tile.caprockCompetence;
    ConservativeHillslopeScratch hillslopeScratch{};

    const ConservativeHillslopeParameters hillslopeParameters{
        .sideCells = sideCells,
        .baseDiffusivityStepSquareMeters = 42.0f,
        .talusReferenceThicknessMeters = 1.6f,
        .intactSlopeHeadroom = 1.35f,
        .jointAnisotropyStrength = 0.85f,
        .zeroExteriorBoundaryFlux = false,
    };

    const double gravityMetersPerSecondSquared =
        (sourceView.impactCatalog != nullptr && sourceView.impactCatalog->referenceGravityMetersPerSecondSquared > 0.1)
            ? std::clamp(sourceView.impactCatalog->referenceGravityMetersPerSecondSquared, 0.1, 100.0)
            : 9.81;

    for (std::uint32_t iteration = 0U; iteration < stageBSolverIterationCount; ++iteration) {
        stepStageBConjugateJointingAndStratigraphy(
            upsampled.spacingU, upsampled.spacingV, upsampled.cellArea, upsampled.principalAxisU,
            upsampled.principalAxisV, upsampled.principalAnisotropy, tile.elevationMeters, tile.talusThicknessMeters,
            initialDamage, upsampled.stratigraphy, jointDamage, nextJointDamage, effectiveDamage, effectiveCompetence,
            workQueue);
        stepConservativeRoeringDryHillslope(
            hillslopeParameters, upsampled.spacingU, upsampled.spacingV, upsampled.cellArea, tile.rockDamage,
            tile.caprockCompetence, upsampled.principalAxisU, upsampled.principalAxisV, upsampled.principalAnisotropy,
            tile.elevationMeters, tile.talusThicknessMeters, tile.exhumationDepthMeters, hillslopeScratch, workQueue);
        jointDamage.swap(nextJointDamage);
        tile.rockDamage.swap(effectiveDamage);
        tile.caprockCompetence.swap(effectiveCompetence);
        if (upsampled.hasEmplacedFluid &&
            (iteration == 2U || iteration == 6U || iteration == 10U || iteration == 13U)) {
            stepConservativeSurfaceFluidGravityCurrent(
                sideCells, gravityMetersPerSecondSquared, 45.0, upsampled.spacingU, upsampled.spacingV,
                upsampled.cellArea, upsampled.fluidDensityKilogramsPerCubicMeter, upsampled.fluidViscosityPascalSeconds,
                tile.elevationMeters, upsampled.emplacedFluidThicknessMeters, hillslopeScratch, workQueue);
        }
    }

    if (upsampled.stratigraphy.horizonElevationMeters.size() == totalCells) {
        runStageBRowBatches(workQueue, [&](std::uint32_t beginRow, std::uint32_t endRow) noexcept {
            for (std::uint32_t row = beginRow; row < endRow; ++row) {
                const std::size_t rowOffset = static_cast<std::size_t>(row) * sideCells;
                for (std::uint32_t column = 0U; column < sideCells; ++column) {
                    const std::size_t cellIndex = rowOffset + column;
                    const float horizonCut = std::max(0.0f, upsampled.stratigraphy.horizonElevationMeters[cellIndex] -
                                                                tile.elevationMeters[cellIndex]);
                    tile.exhumationDepthMeters[cellIndex] = std::max(tile.exhumationDepthMeters[cellIndex], horizonCut);
                }
            }
        });
    }

    applyActiveFluidConduitLocalization(sourceView, upsampled.unitDirections, upsampled.touchedVoronoiCells,
                                        upsampled.spacingU, upsampled.spacingV, upsampled.principalAxisU,
                                        upsampled.principalAxisV, tile, &parentStageATile);

    auto [minimumIterator, maximumIterator] = std::ranges::minmax_element(tile.elevationMeters);
    tile.minimumElevationMeters = *minimumIterator;
    tile.maximumElevationMeters = *maximumIterator;
    return tile;
}

} // namespace derivean::engine::regionalCrustCascade
