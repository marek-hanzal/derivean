#include "regional-crust-cascade/fn/SolveStageCOutcropTile.hpp"

#include "regional-crust-cascade/constant/RegionalCrustCascadeConstants.hpp"
#include "regional-crust-cascade/fn/ApplyStageCThermalContractionJointing.hpp"
#include "regional-crust-cascade/fn/ApplyTwoLayerCraterDelta.hpp"
#include "regional-crust-cascade/fn/FocusLocalThermalMicroChannels.hpp"
#include "regional-crust-cascade/fn/RegionalTileSolverHelpers.hpp"
#include "regional-crust-cascade/fn/SplatTileImpactCraters.hpp"
#include "regional-crust-cascade/fn/StepConservativeDryHillslope.hpp"
#include "regional-crust-cascade/fn/StepConservativeGravityCurrent.hpp"
#include "regional-crust-cascade/fn/UpsampleStageBToStageC.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <vector>

namespace derivean::engine::regionalCrustCascade {
namespace {

constexpr std::uint32_t sideCells = regionalTileTotalSideCells;
constexpr std::size_t totalCells = regionalTileTotalCellCount;

} // namespace

RegionalCrustTile solveStageCOutcropTile(const RegionalCrustSourceView& sourceView,
                                         const RegionalCrustTile& parentStageBTile, const RegionalCrustTileKey& tileKey,
                                         std::uint32_t stageCGridResolution, core::WorkQueue* workQueue) {
    RegionalCrustTile tile{};
    tile.key = tileKey;
    tile.faceGridResolution = stageCGridResolution;
    tile.planetRadiusMeters = sourceView.planetRadiusMeters;
    if (sourceView.surfaceGrid == nullptr || stageCGridResolution == 0U ||
        parentStageBTile.elevationMeters.size() != totalCells) {
        tile.isTriviallyFlat = true;
        return tile;
    }

    const bool hasPotentialMicroCraters =
        sourceView.impactCatalog != nullptr && sourceView.impactSpatialIndex != nullptr &&
        sourceView.impactSpatialIndex->hasAnyActiveCraters &&
        sourceView.impactCatalog->cellImpactFluencePerSquareKilometer.size() == sourceView.surfaceGrid->totalCellCount;
    if (parentStageBTile.isTriviallyFlat && !hasPotentialMicroCraters) {
        populateTriviallyFlatChildTile(parentStageBTile, tile);
        return tile;
    }

    auto upsampled =
        upsampleStageBToStageC(sourceView, parentStageBTile, tileKey, stageCGridResolution, tile, workQueue);

    const float maximumCornerFluence =
        std::max({tile.cornerImpactFluencePerSquareKilometer[0U], tile.cornerImpactFluencePerSquareKilometer[1U],
                  tile.cornerImpactFluencePerSquareKilometer[2U], tile.cornerImpactFluencePerSquareKilometer[3U]});

    // Splat ONLY Stage C sub-40 m micro-impact bands (14-40 m and 4.5-14 m; macro + 40 m-4 km live in Stage A/B).
    TileCraterSplatResult microCraters{};
    if (hasPotentialMicroCraters && maximumCornerFluence > 0.0f) {
        microCraters = splatTileImpactCraters(sourceView, tileKey.faceIndex, tileKey.tileX, tileKey.tileY,
                                              stageCGridResolution, upsampled.unitDirections,
                                              upsampled.touchedVoronoiCells, false, 0U, 0U, workQueue, true);
    }

    if (parentStageBTile.isTriviallyFlat && microCraters.appliedCraterCount == 0U && !(maximumCornerFluence > 0.0f)) {
        tile.isTriviallyFlat = true;
        tile.minimumElevationMeters = parentStageBTile.minimumElevationMeters;
        tile.maximumElevationMeters = parentStageBTile.maximumElevationMeters;
        return tile;
    }

    // 1. Goehring, Mahadevan & Morris (2009) / Budkewitsch & Robin (1994) thermal contraction polygonal jointing.
    applyStageCThermalContractionJointing(upsampled.spacingU, upsampled.spacingV, tile, workQueue);

    // 2. Conservative two-layer micro-impact crater emplacement (suppressed over active molten fluid sheets).
    if (microCraters.appliedCraterCount > 0U) {
        if (upsampled.hasEmplacedFluid && tile.emplacedFluidThicknessMeters.size() == totalCells) {
            for (std::size_t cellIndex = 0U; cellIndex < totalCells; ++cellIndex) {
                if (tile.emplacedFluidThicknessMeters[cellIndex] > 0.02f) {
                    microCraters.elevationDeltaMeters[cellIndex] = 0.0f;
                    microCraters.excavationDepthMeters[cellIndex] = 0.0f;
                    microCraters.ejectaOpacity[cellIndex] = 0.0f;
                    microCraters.brecciaDamageBoost[cellIndex] = 0.0f;
                    microCraters.wallTalusFraction[cellIndex] = 0.0f;
                }
            }
        }
        applyTwoLayerCraterSplatToTile(microCraters, tile, true, workQueue);
    }

    // 3. Synchronous 10-iteration two-layer Culmann/Hoek-Brown + Roering granular sorting plus optional 2-step
    //    thermo-viscous solidification crusting (total stencil radius <= 12 + 2 thermal = 14 <= 22 -> < 1 mm seams).
    ConservativeHillslopeScratch hillslopeScratch{};
    const double gravityMetersPerSecondSquared =
        (sourceView.impactCatalog != nullptr && sourceView.impactCatalog->referenceGravityMetersPerSecondSquared > 0.1)
            ? std::clamp(sourceView.impactCatalog->referenceGravityMetersPerSecondSquared, 0.1, 100.0)
            : 9.81;
    const ConservativeHillslopeParameters hillslopeParameters{
        .sideCells = sideCells,
        .baseDiffusivityStepSquareMeters = 1.4f,
        .granularReferenceThicknessMeters = 0.45f,
        .intactSlopeHeadroom = 1.50f,
        .jointAnisotropyStrength = 0.60f,
        .gravityMetersPerSecondSquared = static_cast<float>(gravityMetersPerSecondSquared),
        .rockDensityKilogramsPerCubicMeter = static_cast<float>(referenceIntactRockDensityKilogramsPerCubicMeter),
        .referenceLaboratoryCohesionPascals = upsampled.referenceRockCohesionPascals,
        .zeroExteriorBoundaryFlux = false,
    };

    std::vector<float> fluidTemperatureKelvin;
    ThermoViscousSolidificationState solidification{};
    if (upsampled.hasEmplacedFluid) {
        solidification = prepareTileThermoViscousSolidification(
            tile, upsampled.referenceAmbientSkinKelvin, upsampled.referenceSolidusKelvin,
            upsampled.referenceLiquidusKelvin, upsampled.referenceThermalEmissivity, 120.0, fluidTemperatureKelvin);
    }

    for (std::uint32_t iteration = 0U; iteration < stageCSolverIterationCount; ++iteration) {
        stepConservativeRoeringDryHillslope(
            hillslopeParameters, upsampled.spacingU, upsampled.spacingV, upsampled.cellArea, tile.rockDamage,
            tile.caprockCompetence, tile.principalAxisU, tile.principalAxisV, tile.principalAnisotropy,
            tile.intactElevationMeters, tile.granularThicknessMeters, tile.elevationMeters, tile.exhumationDepthMeters,
            hillslopeScratch, workQueue, upsampled.rockCohesionPascals);
        if (upsampled.hasEmplacedFluid && (iteration == 4U || iteration == 9U)) {
            stepConservativeSurfaceFluidGravityCurrent(
                sideCells, gravityMetersPerSecondSquared, 10.0, upsampled.spacingU, upsampled.spacingV,
                upsampled.cellArea, upsampled.fluidDensityKilogramsPerCubicMeter, upsampled.fluidViscosityPascalSeconds,
                tile.elevationMeters, tile.emplacedFluidThicknessMeters, hillslopeScratch, workQueue, &solidification);
        }
    }

    if (upsampled.hasEmplacedFluid) {
        finalizeTileFluidAndQuenchedFlags(tile, true);
    }

    // 4. Exact Stefan-Boltzmann power-conserving radiant channel refinement onto 2 m outcrop troughs & fractures.
    if (upsampled.hasActiveRadiantConduit) {
        focusThermalPowerIntoLocalValleysAndFractures(upsampled.spacingU, upsampled.spacingV, tile,
                                                      upsampled.radiantFourthPowerExcessKelvin,
                                                      upsampled.radiantWeightedAmbientFourthKelvin);
        tile.radiantTemperatureOverrideKelvin.assign(totalCells, 0.0f);
        tile.hasActiveFluidConduit = true;
        for (std::size_t cellIndex = 0U; cellIndex < totalCells; ++cellIndex) {
            const double excessFourth = upsampled.radiantFourthPowerExcessKelvin[cellIndex];
            if (excessFourth > 1.0e-3) {
                const double ambientFourth = upsampled.radiantWeightedAmbientFourthKelvin[cellIndex] / excessFourth;
                tile.radiantTemperatureOverrideKelvin[cellIndex] =
                    static_cast<float>(std::pow(ambientFourth + excessFourth, 0.25));
            }
        }
    }

    // Include conservative +/- 3.0 m envelope for Stage C sub-2m outcrop pits & angular boulders.
    auto [minimumIterator, maximumIterator] = std::ranges::minmax_element(tile.elevationMeters);
    tile.minimumElevationMeters = *minimumIterator - 3.0f;
    tile.maximumElevationMeters = *maximumIterator + 3.0f;
    return tile;
}

} // namespace derivean::engine::regionalCrustCascade
