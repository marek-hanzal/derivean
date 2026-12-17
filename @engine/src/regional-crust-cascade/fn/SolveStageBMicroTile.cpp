#include "regional-crust-cascade/fn/SolveStageBMicroTile.hpp"

#include "crustal-impacts/constant/ImpactScalingConstants.hpp"
#include "regional-crust-cascade/constant/RegionalCrustCascadeConstants.hpp"
#include "regional-crust-cascade/fn/ApplyStageBBrittleScarpSharpening.hpp"
#include "regional-crust-cascade/fn/ApplyTwoLayerCraterDelta.hpp"
#include "regional-crust-cascade/fn/FocusActiveFluidConduits.hpp"
#include "regional-crust-cascade/fn/RegionalTileSolverHelpers.hpp"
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
        populateTriviallyFlatChildTile(parentStageATile, tile);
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

    applyTwoLayerCraterSplatToTile(craters, tile, true, workQueue);

    // Strictly conservative finite-volume brittle scarp localization sharpening band-limited Stage A ramps into crisp
    // intact bedrock cliffs (stencil radius 2; total Stage B radius = 2 + 14 + 4 = 20 <= 22 -> exact < 0.5 mm seams).
    applyStageBBrittleScarpSharpening(sourceView, upsampled.unitDirections, upsampled.spacingU, upsampled.spacingV,
                                      upsampled.cellArea, upsampled.rockCohesionPascals, tile, workQueue);

    // Synchronous 14-iteration micro-scale brittle jointing + differential stratigraphic cliff benches + strictly
    // mass-conserving two-layer Culmann/Roering + optional 4-step thermo-viscous gravity-current crusting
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

    const double gravityMetersPerSecondSquared =
        (sourceView.impactCatalog != nullptr && sourceView.impactCatalog->referenceGravityMetersPerSecondSquared > 0.1)
            ? std::clamp(sourceView.impactCatalog->referenceGravityMetersPerSecondSquared, 0.1, 100.0)
            : 9.81;

    const ConservativeHillslopeParameters hillslopeParameters{
        .sideCells = sideCells,
        .baseDiffusivityStepSquareMeters = 42.0f,
        .granularReferenceThicknessMeters = 1.6f,
        .intactSlopeHeadroom = 1.35f,
        .jointAnisotropyStrength = 0.85f,
        .gravityMetersPerSecondSquared = static_cast<float>(gravityMetersPerSecondSquared),
        .rockDensityKilogramsPerCubicMeter = static_cast<float>(referenceIntactRockDensityKilogramsPerCubicMeter),
        .referenceLaboratoryCohesionPascals = upsampled.referenceRockCohesionPascals,
        .maximumCulmannScarpWalkCells = 2U,
        .zeroExteriorBoundaryFlux = false,
    };

    std::vector<float> fluidTemperatureKelvin;
    ThermoViscousSolidificationState solidification{};
    if (upsampled.hasEmplacedFluid) {
        solidification = prepareTileThermoViscousSolidification(
            tile, upsampled.referenceAmbientSkinKelvin, upsampled.referenceSolidusKelvin,
            upsampled.referenceLiquidusKelvin, upsampled.referenceThermalEmissivity, 180.0, fluidTemperatureKelvin);
    }

    const auto precomputedJointing = buildStageBJointingPrecomputedFactors(upsampled.spacingU, upsampled.spacingV,
                                                                           upsampled.rockCohesionPascals, workQueue);

    for (std::uint32_t iteration = 0U; iteration < stageBSolverIterationCount; ++iteration) {
        stepStageBConjugateJointingAndStratigraphy(
            upsampled.spacingU, upsampled.spacingV, upsampled.cellArea, tile.principalAxisU, tile.principalAxisV,
            tile.principalAnisotropy, tile.elevationMeters, tile.granularThicknessMeters, initialDamage,
            upsampled.stratigraphy, jointDamage, nextJointDamage, effectiveDamage, effectiveCompetence, workQueue,
            upsampled.rockCohesionPascals, &precomputedJointing);
        stepConservativeRoeringDryHillslope(
            hillslopeParameters, upsampled.spacingU, upsampled.spacingV, upsampled.cellArea, tile.rockDamage,
            tile.caprockCompetence, tile.principalAxisU, tile.principalAxisV, tile.principalAnisotropy,
            tile.intactElevationMeters, tile.granularThicknessMeters, tile.elevationMeters, tile.exhumationDepthMeters,
            hillslopeScratch, workQueue, upsampled.rockCohesionPascals, tile.impactBrecciaDamage);
        jointDamage.swap(nextJointDamage);
        tile.rockDamage.swap(effectiveDamage);
        tile.caprockCompetence.swap(effectiveCompetence);
        if (upsampled.hasEmplacedFluid &&
            (iteration == 2U || iteration == 6U || iteration == 10U || iteration == 13U)) {
            stepConservativeSurfaceFluidGravityCurrent(
                sideCells, gravityMetersPerSecondSquared, 45.0, upsampled.spacingU, upsampled.spacingV,
                upsampled.cellArea, upsampled.fluidDensityKilogramsPerCubicMeter, upsampled.fluidViscosityPascalSeconds,
                tile.elevationMeters, tile.emplacedFluidThicknessMeters, hillslopeScratch, workQueue, &solidification);
        }
    }

    if (upsampled.hasEmplacedFluid) {
        finalizeTileFluidAndQuenchedFlags(tile, true);
    }

    if (upsampled.stratigraphy.horizonElevationMeters.size() == totalCells) {
        runRegionalTileRowBatches(sideCells, workQueue, [&](std::uint32_t beginRow, std::uint32_t endRow) noexcept {
            for (std::uint32_t row = beginRow; row < endRow; ++row) {
                const std::size_t rowOffset = static_cast<std::size_t>(row) * sideCells;
                for (std::uint32_t column = 0U; column < sideCells; ++column) {
                    const std::size_t cellIndex = rowOffset + column;
                    const float horizonCut = std::max(0.0f, upsampled.stratigraphy.horizonElevationMeters[cellIndex] -
                                                                tile.intactElevationMeters[cellIndex]);
                    tile.exhumationDepthMeters[cellIndex] = std::max(tile.exhumationDepthMeters[cellIndex], horizonCut);
                }
            }
        });
    }

    applyActiveFluidConduitLocalization(sourceView, upsampled.unitDirections, upsampled.touchedVoronoiCells,
                                        upsampled.spacingU, upsampled.spacingV, tile.principalAxisU,
                                        tile.principalAxisV, tile, &parentStageATile);

    auto [minimumIterator, maximumIterator] = std::ranges::minmax_element(tile.elevationMeters);
    tile.minimumElevationMeters = *minimumIterator;
    tile.maximumElevationMeters = *maximumIterator;
    return tile;
}

} // namespace derivean::engine::regionalCrustCascade
