// Cohesive single-owner Stage B -> Stage C 8:1 upsampler (~336 lines): upsamples Stage B two-layer elevation,
// fluid, thermal, and stratigraphic fields onto the 304x304 Stage C grid with world-fixed 4-corner EOS metadata.
#include "regional-crust-cascade/fn/UpsampleStageBToStageC.hpp"

#include "crustal-impacts/fn/CubeSphereTileProjection.hpp"
#include "crustal-impacts/fn/MaterialCoordinateMapping.hpp"
#include "regional-crust-cascade/constant/RegionalCrustCascadeConstants.hpp"
#include "regional-crust-cascade/fn/ReadRegionalCrustSourceCell.hpp"
#include "regional-crust-cascade/fn/RegionalCubeSphereAddressing.hpp"
#include "regional-crust-cascade/fn/RegionalTileSolverHelpers.hpp"
#include "regional-crust-cascade/fn/SampleRegionalCrustTile.hpp"
#include "voronoi-sphere/location/fn/LocateDelaunayCell.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <limits>
#include <utility>

namespace derivean::engine::regionalCrustCascade {
namespace {

constexpr std::uint32_t sideCells = regionalTileTotalSideCells;
constexpr std::size_t totalCells = regionalTileTotalCellCount;
constexpr std::uint32_t parentCellsPerChildCore = regionalTileCoreSideCells / stageCSubdivisionsPerStageB;

struct StageCCornerMetadata {
    float impactFluencePerSquareKilometer = 0.0f;
    float thermalContractionRatio = 0.0f;
    std::uint32_t surfaceGenerationId = 0U;
    float rockCohesionPascals = static_cast<float>(referenceIntactLaboratoryCohesionPascals);
    float fluidDensityKilogramsPerCubicMeter = 2'950.0f;
    float fluidViscosityPascalSeconds = 100.0f;
    float solidusKelvin = 1'320.0f;
    float liquidusKelvin = 1'520.0f;
    float ambientSkinKelvin = 280.0f;
    float thermalEmissivity = 0.92f;
};

[[nodiscard]] double computeFourthPower(double value) noexcept {
    const double squared = value * value;
    return squared * squared;
}

[[nodiscard]] StageCCornerMetadata evaluateStageCCornerMetadata(
    const RegionalCrustSourceView& sourceView, const simulation::crustalSurface::SpeciesPropertyLookup& speciesLookup,
    const core::Vector3Double& unitDirection, std::uint32_t& triangleHintInOut,
    std::vector<std::uint32_t>& touchedVoronoiCellsOut) {
    StageCCornerMetadata result{};
    const auto& surfaceGrid = *sourceView.surfaceGrid;
    const auto location =
        world::voronoiSphere::locateDelaunayBarycentricWithHint(surfaceGrid, unitDirection, triangleHintInOut);
    const std::array<ExtractedSourceCellFields, 3U> vertices{
        readRegionalCrustSourceCell(sourceView, speciesLookup, location.vertexCellIndices[0U]),
        readRegionalCrustSourceCell(sourceView, speciesLookup, location.vertexCellIndices[1U]),
        readRegionalCrustSourceCell(sourceView, speciesLookup, location.vertexCellIndices[2U]),
    };
    for (const std::uint32_t vertexIndex : location.vertexCellIndices) {
        touchedVoronoiCellsOut.push_back(vertexIndex);
    }

    const float weight0 = static_cast<float>(location.barycentricWeights[0U]);
    const float weight1 = static_cast<float>(location.barycentricWeights[1U]);
    const float weight2 = static_cast<float>(location.barycentricWeights[2U]);
    const auto blend = [&](float value0, float value1, float value2) noexcept {
        return weight0 * value0 + weight1 * value1 + weight2 * value2;
    };

    result.rockCohesionPascals = blend(vertices[0U].surfaceRockCohesionPascals, vertices[1U].surfaceRockCohesionPascals,
                                       vertices[2U].surfaceRockCohesionPascals);
    result.fluidDensityKilogramsPerCubicMeter = blend(vertices[0U].surfaceFluidDensityKilogramsPerCubicMeter,
                                                      vertices[1U].surfaceFluidDensityKilogramsPerCubicMeter,
                                                      vertices[2U].surfaceFluidDensityKilogramsPerCubicMeter);
    result.fluidViscosityPascalSeconds =
        blend(vertices[0U].surfaceFluidViscosityPascalSeconds, vertices[1U].surfaceFluidViscosityPascalSeconds,
              vertices[2U].surfaceFluidViscosityPascalSeconds);
    result.solidusKelvin =
        blend(vertices[0U].surfaceSolidusKelvin, vertices[1U].surfaceSolidusKelvin, vertices[2U].surfaceSolidusKelvin);
    result.liquidusKelvin = blend(vertices[0U].surfaceLiquidusKelvin, vertices[1U].surfaceLiquidusKelvin,
                                  vertices[2U].surfaceLiquidusKelvin);
    result.thermalEmissivity = blend(vertices[0U].surfaceThermalEmissivity, vertices[1U].surfaceThermalEmissivity,
                                     vertices[2U].surfaceThermalEmissivity);
    const float rawSkinKelvin = blend(vertices[0U].skinTemperatureKelvin, vertices[1U].skinTemperatureKelvin,
                                      vertices[2U].skinTemperatureKelvin);
    const float effectiveSkinKelvin = rawSkinKelvin > 50.0f ? rawSkinKelvin : 280.0f;
    result.ambientSkinKelvin = std::clamp(effectiveSkinKelvin, 50.0f, 900.0f);

    // Goehring, Mahadevan & Morris (2009) / Budkewitsch & Robin (1994) dimensionless cooling contraction ratio
    // epsilon_thermal / epsilon_tensile = (alpha_linear * max(0, T_solidus - T_skin)) / (sigma_tensile / E).
    const float volumetricExpansion =
        blend(vertices[0U].surfaceThermalExpansionPerKelvin, vertices[1U].surfaceThermalExpansionPerKelvin,
              vertices[2U].surfaceThermalExpansionPerKelvin);
    const float bulkModulusPascals =
        blend(vertices[0U].surfaceBulkModulusPascals, vertices[1U].surfaceBulkModulusPascals,
              vertices[2U].surfaceBulkModulusPascals);
    const float coolingDropKelvin = std::max(0.0f, result.solidusKelvin - effectiveSkinKelvin);
    const float linearThermalStrain = (volumetricExpansion / 3.0f) * coolingDropKelvin;
    const float youngModulusPascals = std::max(1.5f * bulkModulusPascals, 1.0e9f);
    const float tensileStrengthPascals = std::max(0.25f * result.rockCohesionPascals, 1.0e5f);
    const float tensileFailureStrain = tensileStrengthPascals / youngModulusPascals;
    result.thermalContractionRatio =
        std::clamp(linearThermalStrain / std::max(tensileFailureStrain, 1.0e-7f), 0.0f, 100.0f);

    if (sourceView.impactCatalog != nullptr &&
        sourceView.impactCatalog->cellImpactFluencePerSquareKilometer.size() == surfaceGrid.totalCellCount &&
        coolingDropKelvin > 5.0f) {
        const auto& fluences = sourceView.impactCatalog->cellImpactFluencePerSquareKilometer;
        const float rawFluence =
            blend(fluences[location.vertexCellIndices[0U]], fluences[location.vertexCellIndices[1U]],
                  fluences[location.vertexCellIndices[2U]]);
        result.impactFluencePerSquareKilometer = std::max(0.0f, rawFluence);
        result.surfaceGenerationId = simulation::crustalImpacts::readCellSurfaceGenerationId(*sourceView.impactCatalog,
                                                                                             location.nearestCellIndex);
    }
    return result;
}

} // namespace

StageCUpsampleOutputs upsampleStageBToStageC(const RegionalCrustSourceView& sourceView,
                                             const RegionalCrustTile& parentStageBTile,
                                             const RegionalCrustTileKey& tileKey, std::uint32_t stageCGridResolution,
                                             RegionalCrustTile& tileOut, core::WorkQueue* workQueue) {
    StageCUpsampleOutputs outputs{};
    const double coordinateStep =
        2.0 / (static_cast<double>(stageCGridResolution) * static_cast<double>(regionalTileCoreSideCells));
    const double resolutionDouble = static_cast<double>(stageCGridResolution);
    const double cornerCoordinateU0 = -1.0 + 2.0 * (static_cast<double>(tileKey.tileX) / resolutionDouble);
    const double cornerCoordinateU1 = -1.0 + 2.0 * (static_cast<double>(tileKey.tileX + 1U) / resolutionDouble);
    const double cornerCoordinateV0 = -1.0 + 2.0 * (static_cast<double>(tileKey.tileY) / resolutionDouble);
    const double cornerCoordinateV1 = -1.0 + 2.0 * (static_cast<double>(tileKey.tileY + 1U) / resolutionDouble);

    const simulation::crustalSurface::SpeciesPropertyLookup ownedSpeciesLookup =
        sourceView.speciesLookup != nullptr ? *sourceView.speciesLookup
                                            : simulation::crustalSurface::buildSpeciesPropertyLookup(
                                                  simulation::thermodynamics::defaultComponentLaws());
    std::uint32_t triangleHint = std::numeric_limits<std::uint32_t>::max();
    const std::array<std::pair<double, double>, 4U> cornerCoordinates{{
        {cornerCoordinateU0, cornerCoordinateV0},
        {cornerCoordinateU1, cornerCoordinateV0},
        {cornerCoordinateU0, cornerCoordinateV1},
        {cornerCoordinateU1, cornerCoordinateV1},
    }};
    std::array<StageCCornerMetadata, 4U> corners{};
    for (std::size_t cornerIndex = 0U; cornerIndex < 4U; ++cornerIndex) {
        const auto cornerDirection = simulation::crustalImpacts::cubeSphereCoordinateToUnitDirection(
            tileKey.faceIndex, cornerCoordinates[cornerIndex].first, cornerCoordinates[cornerIndex].second);
        corners[cornerIndex] = evaluateStageCCornerMetadata(sourceView, ownedSpeciesLookup, cornerDirection,
                                                            triangleHint, outputs.touchedVoronoiCells);
        tileOut.cornerImpactFluencePerSquareKilometer[cornerIndex] =
            corners[cornerIndex].impactFluencePerSquareKilometer;
        tileOut.cornerThermalContractionRatio[cornerIndex] = corners[cornerIndex].thermalContractionRatio;
        tileOut.cornerSurfaceGenerationId[cornerIndex] = corners[cornerIndex].surfaceGenerationId;
        tileOut.cornerRockCohesionPascals[cornerIndex] = corners[cornerIndex].rockCohesionPascals;
    }
    std::sort(outputs.touchedVoronoiCells.begin(), outputs.touchedVoronoiCells.end());
    outputs.touchedVoronoiCells.erase(
        std::unique(outputs.touchedVoronoiCells.begin(), outputs.touchedVoronoiCells.end()),
        outputs.touchedVoronoiCells.end());

    tileOut.outcropRandomSeed = (sourceView.impactCatalog != nullptr && sourceView.impactCatalog->bombardmentSeed != 0U)
                                    ? sourceView.impactCatalog->bombardmentSeed
                                    : (sourceView.sourceRunIdentity * 0x9E3779B97F4A7C15ULL + 0x517CC1B727220A95ULL);
    outputs.referenceRockCohesionPascals = 0.25f * (corners[0U].rockCohesionPascals + corners[1U].rockCohesionPascals +
                                                    corners[2U].rockCohesionPascals + corners[3U].rockCohesionPascals);
    outputs.referenceSolidusKelvin = 0.25f * (corners[0U].solidusKelvin + corners[1U].solidusKelvin +
                                              corners[2U].solidusKelvin + corners[3U].solidusKelvin);
    outputs.referenceLiquidusKelvin = 0.25f * (corners[0U].liquidusKelvin + corners[1U].liquidusKelvin +
                                               corners[2U].liquidusKelvin + corners[3U].liquidusKelvin);
    outputs.referenceAmbientSkinKelvin = 0.25f * (corners[0U].ambientSkinKelvin + corners[1U].ambientSkinKelvin +
                                                  corners[2U].ambientSkinKelvin + corners[3U].ambientSkinKelvin);
    outputs.referenceThermalEmissivity = 0.25f * (corners[0U].thermalEmissivity + corners[1U].thermalEmissivity +
                                                  corners[2U].thermalEmissivity + corners[3U].thermalEmissivity);

    const auto capabilities = allocateChildTileUpsampleBuffers(parentStageBTile, tileOut);
    const bool parentHasRadiantConduit = parentStageBTile.hasActiveFluidConduit &&
                                         parentStageBTile.radiantTemperatureOverrideKelvin.size() == totalCells;
    if (capabilities.parentHasFluid) {
        outputs.fluidDensityKilogramsPerCubicMeter.resize(totalCells);
        outputs.fluidViscosityPascalSeconds.resize(totalCells);
    }
    if (parentHasRadiantConduit) {
        outputs.radiantFourthPowerExcessKelvin.assign(totalCells, 0.0);
        outputs.radiantWeightedAmbientFourthKelvin.assign(totalCells, 0.0);
    }

    outputs.unitDirections.resize(totalCells);
    outputs.spacingU.resize(totalCells);
    outputs.spacingV.resize(totalCells);
    outputs.cellArea.resize(totalCells);
    outputs.rockCohesionPascals.resize(totalCells);

    const auto axisTangents = precomputeTileAxisTangents(tileKey.tileX, tileKey.tileY, stageCGridResolution);
    const std::uint32_t childOffsetX = tileKey.tileX % stageCSubdivisionsPerStageB;
    const std::uint32_t childOffsetY = tileKey.tileY % stageCSubdivisionsPerStageB;
    const double parentBaseOffsetX =
        static_cast<double>(regionalTileHaloCells) + static_cast<double>(childOffsetX * parentCellsPerChildCore) - 0.5;
    const double parentBaseOffsetY =
        static_cast<double>(regionalTileHaloCells) + static_cast<double>(childOffsetY * parentCellsPerChildCore) - 0.5;
    constexpr double subdivisionDouble = static_cast<double>(stageCSubdivisionsPerStageB);
    constexpr int maximumIndex = static_cast<int>(sideCells) - 1;
    const std::vector<float>& parentIntactGrid =
        capabilities.parentHasIntact ? parentStageBTile.intactElevationMeters : parentStageBTile.elevationMeters;
    const double ambientFourthPower = computeFourthPower(static_cast<double>(outputs.referenceAmbientSkinKelvin));

    constexpr std::uint32_t rowsPerBatch = 16U;
    const std::size_t batchCount = (static_cast<std::size_t>(sideCells) + rowsPerBatch - 1U) / rowsPerBatch;
    std::vector<float> batchMaximumFluid(batchCount, 0.0f);
    std::vector<std::uint8_t> batchHasRadiant(batchCount, 0U);

    const auto upsampleBatch = [&](std::size_t batchIndex) noexcept {
        const std::uint32_t beginRow = static_cast<std::uint32_t>(batchIndex * rowsPerBatch);
        const std::uint32_t endRow = std::min(beginRow + rowsPerBatch, sideCells);
        for (std::uint32_t row = beginRow; row < endRow; ++row) {
            const float coreFractionY = (static_cast<float>(row) - static_cast<float>(regionalTileHaloCells) + 0.5f) /
                                        static_cast<float>(regionalTileCoreSideCells);
            const float clampedY = std::clamp(coreFractionY, 0.0f, 1.0f);
            const double parentY =
                parentBaseOffsetY +
                (static_cast<double>(row) - static_cast<double>(regionalTileHaloCells) + 0.5) / subdivisionDouble;
            const int baseY = static_cast<int>(std::floor(parentY));
            const float fractionY = static_cast<float>(parentY - static_cast<double>(baseY));
            const int indexY0 = std::clamp(baseY, 0, maximumIndex);
            const int indexY1 = std::min(indexY0 + 1, maximumIndex);
            const float bilinearY = std::clamp(fractionY, 0.0f, 1.0f);
            const std::size_t parentRow0 = static_cast<std::size_t>(indexY0) * sideCells;
            const std::size_t parentRow1 = static_cast<std::size_t>(indexY1) * sideCells;
            const std::size_t rowOffset = static_cast<std::size_t>(row) * sideCells;

            for (std::uint32_t column = 0U; column < sideCells; ++column) {
                const float coreFractionX =
                    (static_cast<float>(column) - static_cast<float>(regionalTileHaloCells) + 0.5f) /
                    static_cast<float>(regionalTileCoreSideCells);
                const float clampedX = std::clamp(coreFractionX, 0.0f, 1.0f);
                const std::size_t cellIndex = rowOffset + column;
                const double parentX = parentBaseOffsetX + (static_cast<double>(column) -
                                                            static_cast<double>(regionalTileHaloCells) + 0.5) /
                                                               subdivisionDouble;
                const auto upsampled = upsampleChildCellStateFromParent(
                    parentStageBTile, parentIntactGrid, capabilities, axisTangents, tileKey.faceIndex, coordinateStep,
                    sourceView.planetRadiusMeters, row, column, parentX, baseY, fractionY, bilinearY, parentRow0,
                    parentRow1, maximumIndex, cellIndex, outputs.unitDirections, outputs.spacingU, outputs.spacingV,
                    outputs.cellArea, tileOut, parentHasRadiantConduit, ambientFourthPower);
                const float cornerWeight00 = (1.0f - clampedX) * (1.0f - clampedY);
                const float cornerWeight10 = clampedX * (1.0f - clampedY);
                const float cornerWeight01 = (1.0f - clampedX) * clampedY;
                const float cornerWeight11 = clampedX * clampedY;
                outputs.rockCohesionPascals[cellIndex] = cornerWeight00 * corners[0U].rockCohesionPascals +
                                                         cornerWeight10 * corners[1U].rockCohesionPascals +
                                                         cornerWeight01 * corners[2U].rockCohesionPascals +
                                                         cornerWeight11 * corners[3U].rockCohesionPascals;
                if (capabilities.parentHasFluid) {
                    batchMaximumFluid[batchIndex] =
                        std::max(batchMaximumFluid[batchIndex], upsampled.mobileFluidMeters);
                    outputs.fluidDensityKilogramsPerCubicMeter[cellIndex] =
                        cornerWeight00 * corners[0U].fluidDensityKilogramsPerCubicMeter +
                        cornerWeight10 * corners[1U].fluidDensityKilogramsPerCubicMeter +
                        cornerWeight01 * corners[2U].fluidDensityKilogramsPerCubicMeter +
                        cornerWeight11 * corners[3U].fluidDensityKilogramsPerCubicMeter;
                    outputs.fluidViscosityPascalSeconds[cellIndex] =
                        cornerWeight00 * corners[0U].fluidViscosityPascalSeconds +
                        cornerWeight10 * corners[1U].fluidViscosityPascalSeconds +
                        cornerWeight01 * corners[2U].fluidViscosityPascalSeconds +
                        cornerWeight11 * corners[3U].fluidViscosityPascalSeconds;
                }

                if (parentHasRadiantConduit && upsampled.radiantExcessFourthKelvin > 1.0e-3) {
                    outputs.radiantFourthPowerExcessKelvin[cellIndex] = upsampled.radiantExcessFourthKelvin;
                    outputs.radiantWeightedAmbientFourthKelvin[cellIndex] =
                        upsampled.radiantExcessFourthKelvin * ambientFourthPower;
                    batchHasRadiant[batchIndex] = 1U;
                }
            }
        }
    };

    if (workQueue != nullptr && batchCount > 1U) {
        workQueue->runBatch(batchCount, upsampleBatch);
    } else {
        for (std::size_t batchIndex = 0U; batchIndex < batchCount; ++batchIndex) {
            upsampleBatch(batchIndex);
        }
    }

    if (capabilities.parentHasFluid) {
        for (const float maximumFluid : batchMaximumFluid) {
            if (maximumFluid > 0.05f) {
                outputs.hasEmplacedFluid = true;
                break;
            }
        }
    }
    if (parentHasRadiantConduit) {
        for (const std::uint8_t flag : batchHasRadiant) {
            if (flag != 0U) {
                outputs.hasActiveRadiantConduit = true;
                break;
            }
        }
    }
    return outputs;
}

} // namespace derivean::engine::regionalCrustCascade
