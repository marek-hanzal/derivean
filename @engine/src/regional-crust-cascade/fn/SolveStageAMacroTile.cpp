#include "regional-crust-cascade/fn/SolveStageAMacroTile.hpp"

#include "regional-crust-cascade/constant/RegionalCrustCascadeConstants.hpp"
#include "regional-crust-cascade/fn/ApplyStageABrittleShearLocalization.hpp"
#include "regional-crust-cascade/fn/ApplyTwoLayerCraterDelta.hpp"
#include "regional-crust-cascade/fn/EvaluateCrustalFabricHeterogeneity.hpp"
#include "regional-crust-cascade/fn/FocusActiveFluidConduits.hpp"
#include "regional-crust-cascade/fn/InitializeStageAMacroTile.hpp"
#include "regional-crust-cascade/fn/RedistributeSurfaceFluidEdifices.hpp"
#include "regional-crust-cascade/fn/RegionalTileSolverHelpers.hpp"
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

    // Modulate input rock-mass cohesion and flexural yield scale with world-fixed pre-existing crustal fabric
    // heterogeneity (+/- 31%) BEFORE running brittle localization, flexure, and Culmann cliff stability.
    const CrustalFabricBasisSet fabricBasis = buildCrustalFabricBasisSet(resolveRegionalCrustFabricSeed(sourceView));
    runRegionalTileRowBatches(sideCells, workQueue, [&](std::uint32_t beginRow, std::uint32_t endRow) noexcept {
        for (std::uint32_t row = beginRow; row < endRow; ++row) {
            const std::size_t rowOffset = static_cast<std::size_t>(row) * sideCells;
            for (std::uint32_t column = 0U; column < sideCells; ++column) {
                const std::size_t cellIndex = rowOffset + column;
                const float cohesionMultiplier = static_cast<float>(evaluateStageACrustalCohesionMultiplier(
                    fabricBasis, initialization.unitDirections[cellIndex], sourceView.planetRadiusMeters));
                kinematic.rockCohesionPascals[cellIndex] *= cohesionMultiplier;
                kinematic.flexuralYieldScale[cellIndex] *= (0.85f + 0.15f * cohesionMultiplier);
            }
        }
    });

    // Compute regional tectonic stress orientation on pre-crater L_surface topography (stencil radius 1).
    computeStageATectonicStressField(tile.elevationMeters, kinematic, tile.principalAxisU, tile.principalAxisV,
                                     tile.principalAnisotropy, tile.tectonicConvergence, workQueue);

    // Strictly conservative finite-volume brittle shear localization & fault-block escarpment throw (radius 1).
    applyStageABrittleShearLocalization(sourceView, initialization.unitDirections, initialization.touchedVoronoiCells,
                                        kinematic, tile, workQueue);

    // Conserved-volume field-driven mobile fluid redistribution along curved fractures & valleys.
    const bool hasLocalizedFluid = redistributeSurfaceFluidEdifices(
        sourceView, initialization.unitDirections, initialization.touchedVoronoiCells, kinematic, tile, workQueue);

    // Pre-crater conservative thin-plate biharmonic flexure & damage localization (3 steps * radius 2 = 6 cells):
    // keeps tectonic flexure strictly isolated from impact craters so crater rims never distort into cones.
    const bool hasDamage =
        initialization.maximumPlasticDamage > 0.0f || initialization.maximumStrainRatePerSecond > 0.0f;
    if (hasDamage) {
        std::vector<float> deflection(totalCells, 0.0f);
        std::vector<float> bendingMoment(totalCells, 0.0f);
        std::vector<float> nextDamage(totalCells, 0.0f);
        std::vector<float> nextDeflection(totalCells, 0.0f);
        std::vector<float> nextMoment(totalCells, 0.0f);
        std::vector<float> deltaDeflection(totalCells, 0.0f);
        constexpr std::uint32_t stageAFlexuralIterationCount = 3U;
        for (std::uint32_t flexureIteration = 0U; flexureIteration < stageAFlexuralIterationCount; ++flexureIteration) {
            stepStageAFlexuralAndDamageLocalization(kinematic, tile.principalAxisU, tile.principalAxisV,
                                                    tile.tectonicConvergence, tile.elevationMeters, tile.rockDamage,
                                                    deflection, bendingMoment, nextDamage, nextDeflection, nextMoment,
                                                    deltaDeflection, workQueue);
            tile.rockDamage.swap(nextDamage);
            runRegionalTileRowBatches(sideCells, workQueue, [&](std::uint32_t beginRow, std::uint32_t endRow) noexcept {
                for (std::uint32_t row = beginRow; row < endRow; ++row) {
                    const std::size_t rowOffset = static_cast<std::size_t>(row) * sideCells;
                    for (std::uint32_t column = 0U; column < sideCells; ++column) {
                        const float delta = deltaDeflection[rowOffset + column];
                        tile.intactElevationMeters[rowOffset + column] += delta;
                        tile.elevationMeters[rowOffset + column] += delta;
                    }
                }
            });
        }
    }

    applyTwoLayerCraterSplatToTile(craters, tile, false, workQueue);

    // Synchronous 9-iteration two-layer dry hillslope + 5 thermo-viscous gravity-current steps (total stencil
    // radius = 1 stress + 1 brittle + 6 biharmonic + 9 hillslope + 5 fluid = 22 <= 24 -> exact < 0.5 mm seams).
    ConservativeHillslopeScratch hillslopeScratch{};
    const bool hasFluid = hasLocalizedFluid || initialization.maximumEmplacedFluidMeters > 0.1f;

    const double gravityMetersPerSecondSquared =
        (sourceView.impactCatalog != nullptr && sourceView.impactCatalog->referenceGravityMetersPerSecondSquared > 0.1)
            ? std::clamp(sourceView.impactCatalog->referenceGravityMetersPerSecondSquared, 0.1, 100.0)
            : 9.81;

    const ConservativeHillslopeParameters hillslopeParameters{
        .sideCells = sideCells,
        .baseDiffusivityStepSquareMeters = 1'600.0f,
        .granularReferenceThicknessMeters = 4.0f,
        .intactSlopeHeadroom = 0.72f,
        .jointAnisotropyStrength = 0.45f,
        .gravityMetersPerSecondSquared = static_cast<float>(gravityMetersPerSecondSquared),
        .rockDensityKilogramsPerCubicMeter = static_cast<float>(referenceIntactRockDensityKilogramsPerCubicMeter),
        .referenceLaboratoryCohesionPascals = initialization.referenceRockCohesionPascals,
        .maximumCulmannScarpWalkCells = 1U,
        .zeroExteriorBoundaryFlux = false,
    };

    std::vector<float> fluidTemperatureKelvin;
    ThermoViscousSolidificationState solidification{};
    if (hasFluid) {
        solidification = prepareTileThermoViscousSolidification(
            tile, initialization.referenceAmbientSkinKelvin, initialization.referenceSolidusKelvin,
            initialization.referenceLiquidusKelvin, initialization.referenceThermalEmissivity, 240.0,
            fluidTemperatureKelvin);
    }

    constexpr std::uint32_t stageADryHillslopeIterationCount = 9U;
    for (std::uint32_t iteration = 0U; iteration < stageADryHillslopeIterationCount; ++iteration) {
        stepConservativeRoeringDryHillslope(
            hillslopeParameters, kinematic.spacingU, kinematic.spacingV, kinematic.cellArea, tile.rockDamage,
            tile.caprockCompetence, tile.principalAxisU, tile.principalAxisV, tile.principalAnisotropy,
            tile.intactElevationMeters, tile.granularThicknessMeters, tile.elevationMeters, tile.exhumationDepthMeters,
            hillslopeScratch, workQueue, kinematic.rockCohesionPascals, tile.impactBrecciaDamage);
        if (hasFluid && (iteration % 2U == 0U)) {
            stepConservativeSurfaceFluidGravityCurrent(
                sideCells, gravityMetersPerSecondSquared, 540.0, kinematic.spacingU, kinematic.spacingV,
                kinematic.cellArea, kinematic.fluidDensityKilogramsPerCubicMeter, kinematic.fluidViscosityPascalSeconds,
                tile.elevationMeters, tile.emplacedFluidThicknessMeters, hillslopeScratch, workQueue, &solidification);
        }
    }

    if (hasFluid) {
        finalizeTileFluidAndQuenchedFlags(tile, false);
    }

    // Continuous Stefan-Boltzmann basin-hugging conduit localization with volume-conserving hydrostatic pool leveling.
    applyActiveFluidConduitLocalization(sourceView, initialization.unitDirections, initialization.touchedVoronoiCells,
                                        kinematic.spacingU, kinematic.spacingV, tile.principalAxisU,
                                        tile.principalAxisV, tile);

    auto [minimumIterator, maximumIterator] = std::ranges::minmax_element(tile.elevationMeters);
    tile.minimumElevationMeters = *minimumIterator;
    tile.maximumElevationMeters = *maximumIterator;
    return tile;
}

} // namespace derivean::engine::regionalCrustCascade
