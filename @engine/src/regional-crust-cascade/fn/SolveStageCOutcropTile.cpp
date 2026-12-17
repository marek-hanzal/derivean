#include "regional-crust-cascade/fn/SolveStageCOutcropTile.hpp"

#include "regional-crust-cascade/constant/RegionalCrustCascadeConstants.hpp"
#include "regional-crust-cascade/fn/ApplyStageCThermalContractionJointing.hpp"
#include "regional-crust-cascade/fn/ApplyTwoLayerCraterDelta.hpp"
#include "regional-crust-cascade/fn/EvaluateStageCOutcropMicroRelief.hpp"
#include "regional-crust-cascade/fn/FocusLocalThermalMicroChannels.hpp"
#include "regional-crust-cascade/fn/RegionalTileSolverHelpers.hpp"
#include "regional-crust-cascade/fn/SampleRegionalCrustTile.hpp"
#include "regional-crust-cascade/fn/SolveStageCOverhangCavities.hpp"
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
constexpr std::uint32_t parentCellsPerChildCore = regionalTileCoreSideCells / stageCSubdivisionsPerStageB;

// Aligns Stage C active conduit liquid-pool surfaces directly to the parent Stage B monotone bicubic hydrostatic
// elevation so bicubic-intact vs bilinear-fluid upsampling never introduces submerged crater bumps inside a flat
// molten lake while preserving exact < 0.5 mm Stage C tile seams and intact + granular + mobileFluid == elevation.
void alignStageCHydrostaticLiquidPoolSurface(const RegionalCrustTile& parentStageBTile,
                                             const RegionalCrustTileKey& tileKey, RegionalCrustTile& tileInOut,
                                             core::WorkQueue* workQueue) {
    if (parentStageBTile.elevationMeters.size() != totalCells ||
        tileInOut.emplacedFluidThicknessMeters.size() != totalCells ||
        tileInOut.intactElevationMeters.size() != totalCells ||
        tileInOut.granularThicknessMeters.size() != totalCells || tileInOut.elevationMeters.size() != totalCells) {
        return;
    }
    const std::uint32_t childOffsetX = tileKey.tileX % stageCSubdivisionsPerStageB;
    const std::uint32_t childOffsetY = tileKey.tileY % stageCSubdivisionsPerStageB;
    const double parentBaseOffsetX =
        static_cast<double>(regionalTileHaloCells) + static_cast<double>(childOffsetX * parentCellsPerChildCore) - 0.5;
    const double parentBaseOffsetY =
        static_cast<double>(regionalTileHaloCells) + static_cast<double>(childOffsetY * parentCellsPerChildCore) - 0.5;
    constexpr double subdivisionDouble = static_cast<double>(stageCSubdivisionsPerStageB);

    runRegionalTileRowBatches(sideCells, workQueue, [&](std::uint32_t beginRow, std::uint32_t endRow) noexcept {
        for (std::uint32_t row = beginRow; row < endRow; ++row) {
            const double parentY =
                parentBaseOffsetY +
                (static_cast<double>(row) - static_cast<double>(regionalTileHaloCells) + 0.5) / subdivisionDouble;
            const int baseY = static_cast<int>(std::floor(parentY));
            const float fractionY = static_cast<float>(parentY - static_cast<double>(baseY));
            const std::size_t rowOffset = static_cast<std::size_t>(row) * sideCells;
            for (std::uint32_t column = 0U; column < sideCells; ++column) {
                const std::size_t cellIndex = rowOffset + column;
                const float fluidMeters = tileInOut.emplacedFluidThicknessMeters[cellIndex];
                if (!(fluidMeters > 0.005f)) {
                    continue;
                }
                const float liquidMask = smoothRampZeroOne(fluidMeters, 0.005f, 0.08f);
                const double parentX = parentBaseOffsetX + (static_cast<double>(column) -
                                                            static_cast<double>(regionalTileHaloCells) + 0.5) /
                                                               subdivisionDouble;
                const int baseX = static_cast<int>(std::floor(parentX));
                const float fractionX = static_cast<float>(parentX - static_cast<double>(baseX));
                const float parentSurfaceElevation =
                    sampleMonotoneBicubicGrid(parentStageBTile.elevationMeters, baseX, baseY, fractionX, fractionY);
                const float currentElevation = tileInOut.elevationMeters[cellIndex];
                const float targetElevation =
                    currentElevation + liquidMask * (parentSurfaceElevation - currentElevation);
                const float granularMeters = tileInOut.granularThicknessMeters[cellIndex];
                const float minimumFluidMeters = std::min(fluidMeters, 0.05f * liquidMask);
                const float intactBedMeters = tileInOut.intactElevationMeters[cellIndex];
                const float adjustedFluidMeters =
                    std::max(minimumFluidMeters, targetElevation - intactBedMeters - granularMeters);
                tileInOut.emplacedFluidThicknessMeters[cellIndex] = adjustedFluidMeters;
                tileInOut.intactElevationMeters[cellIndex] = targetElevation - granularMeters - adjustedFluidMeters;
                tileInOut.elevationMeters[cellIndex] = targetElevation;
            }
        }
    });
}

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

    // 2. Conservative two-layer micro-impact crater emplacement (smoothly submerged over active molten pools).
    if (microCraters.appliedCraterCount > 0U) {
        if (upsampled.hasEmplacedFluid && tile.emplacedFluidThicknessMeters.size() == totalCells) {
            for (std::size_t cellIndex = 0U; cellIndex < totalCells; ++cellIndex) {
                const float fluidMeters = tile.emplacedFluidThicknessMeters[cellIndex];
                if (fluidMeters > 0.005f) {
                    const float dryFactor = 1.0f - smoothRampZeroOne(fluidMeters, 0.005f, 0.08f);
                    microCraters.elevationDeltaMeters[cellIndex] *= dryFactor;
                    microCraters.excavationDepthMeters[cellIndex] *= dryFactor;
                    microCraters.ejectaOpacity[cellIndex] *= dryFactor;
                    microCraters.brecciaDamageBoost[cellIndex] *= dryFactor;
                    microCraters.wallTalusFraction[cellIndex] *= dryFactor;
                }
            }
        }
        applyTwoLayerCraterSplatToTile(microCraters, tile, true, workQueue);
    }

    if (upsampled.hasEmplacedFluid && upsampled.hasActiveRadiantConduit) {
        alignStageCHydrostaticLiquidPoolSurface(parentStageBTile, tileKey, tile, workQueue);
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
        .maximumCulmannScarpWalkCells = 3U,
        .zeroExteriorBoundaryFlux = false,
    };

    std::vector<float> fluidTemperatureKelvin;
    ThermoViscousSolidificationState solidification{};
    if (upsampled.hasEmplacedFluid) {
        // Active subsurface-fed conduit pools remain thermally sustained from below during Stage C outcrop refinement.
        const double stageCCoolingSeconds = upsampled.hasActiveRadiantConduit ? 15.0 : 120.0;
        solidification = prepareTileThermoViscousSolidification(
            tile, upsampled.referenceAmbientSkinKelvin, upsampled.referenceSolidusKelvin,
            upsampled.referenceLiquidusKelvin, upsampled.referenceThermalEmissivity, stageCCoolingSeconds,
            fluidTemperatureKelvin);
    }

    for (std::uint32_t iteration = 0U; iteration < stageCSolverIterationCount; ++iteration) {
        stepConservativeRoeringDryHillslope(
            hillslopeParameters, upsampled.spacingU, upsampled.spacingV, upsampled.cellArea, tile.rockDamage,
            tile.caprockCompetence, tile.principalAxisU, tile.principalAxisV, tile.principalAnisotropy,
            tile.intactElevationMeters, tile.granularThicknessMeters, tile.elevationMeters, tile.exhumationDepthMeters,
            hillslopeScratch, workQueue, upsampled.rockCohesionPascals, tile.impactBrecciaDamage);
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

    // 5. Physically anchored 3D voxel fault overhangs (inclined Anderson thrust undercuts & open conjugate fissures)
    //    strictly on steep damaged dry intact bedrock cliffs (zero floating roofs, zero allocation on smooth tiles).
    solveStageCOverhangCavities(sourceView, upsampled.unitDirections, upsampled.spacingU, upsampled.spacingV, tile,
                                workQueue);

    // Include conservative +/- 3.0 m envelope for Stage C sub-2m outcrop pits & angular boulders.
    auto [minimumIterator, maximumIterator] = std::ranges::minmax_element(tile.elevationMeters);
    tile.minimumElevationMeters = *minimumIterator - 3.0f;
    tile.maximumElevationMeters = *maximumIterator + 3.0f;
    if (tile.hasOverhangCavities && tile.overhangRoofElevationMeters.size() == totalCells) {
        const auto roofMaximumIterator = std::ranges::max_element(tile.overhangRoofElevationMeters);
        tile.maximumElevationMeters = std::max(tile.maximumElevationMeters, *roofMaximumIterator + 3.0f);
    }
    return tile;
}

} // namespace derivean::engine::regionalCrustCascade
