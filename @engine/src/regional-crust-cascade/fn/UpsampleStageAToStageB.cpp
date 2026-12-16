#include "regional-crust-cascade/fn/UpsampleStageAToStageB.hpp"

#include "regional-crust-cascade/constant/RegionalCrustCascadeConstants.hpp"
#include "regional-crust-cascade/fn/BuildStageBCoarseStratigraphyLattice.hpp"
#include "regional-crust-cascade/fn/EvaluateCrustalFabricHeterogeneity.hpp"
#include "regional-crust-cascade/fn/FilterLocalVoronoiSamples.hpp"
#include "regional-crust-cascade/fn/RegionalCubeSphereAddressing.hpp"
#include "regional-crust-cascade/fn/RegionalTileSolverHelpers.hpp"
#include "regional-crust-cascade/fn/SampleRegionalCrustTile.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <utility>

namespace derivean::engine::regionalCrustCascade {
namespace {

constexpr std::uint32_t sideCells = regionalTileTotalSideCells;
constexpr std::size_t totalCells = regionalTileTotalCellCount;

} // namespace

StageBUpsampleOutputs upsampleStageAToStageB(const RegionalCrustSourceView& sourceView,
                                             const RegionalCrustTile& parentStageATile,
                                             const RegionalCrustTileKey& tileKey, std::uint32_t stageBGridResolution,
                                             bool needVoronoiLookupForCraters, RegionalCrustTile& tileOut,
                                             core::WorkQueue* workQueue) {
    StageBUpsampleOutputs outputs{};
    const double coordinateStep =
        2.0 / (static_cast<double>(stageBGridResolution) * static_cast<double>(regionalTileCoreSideCells));
    const std::uint32_t childOffsetX = tileKey.tileX % stageBSubdivisionsPerStageA;
    const std::uint32_t childOffsetY = tileKey.tileY % stageBSubdivisionsPerStageA;

    const auto capabilities = allocateChildTileUpsampleBuffers(parentStageATile, tileOut);
    if (capabilities.parentHasFluid) {
        outputs.fluidDensityKilogramsPerCubicMeter.assign(totalCells, 2'950.0f);
        outputs.fluidViscosityPascalSeconds.assign(totalCells, 100.0f);
    }

    outputs.unitDirections.resize(totalCells);
    outputs.spacingU.resize(totalCells);
    outputs.spacingV.resize(totalCells);
    outputs.cellArea.resize(totalCells);
    outputs.rockCohesionPascals.assign(totalCells, static_cast<float>(referenceIntactLaboratoryCohesionPascals));
    if (sourceView.hasStratigraphy) {
        outputs.stratigraphy.horizonElevationMeters.resize(totalCells);
        outputs.stratigraphy.upperLayerThicknessesMeters.resize(totalCells);
        outputs.stratigraphy.layerCompetence.resize(totalCells);
    }

    const auto axisTangents = precomputeTileAxisTangents(tileKey.tileX, tileKey.tileY, stageBGridResolution);
    const auto lattice = buildStageBCoarseStratigraphyLattice(
        sourceView, tileKey, axisTangents, coordinateStep,
        needVoronoiLookupForCraters || capabilities.parentHasFluid || sourceView.crustalSurface != nullptr);
    outputs.touchedVoronoiCells = lattice.touchedVoronoiCells;
    const auto& centerNode = lattice.nodes[(coarseLatticeCount / 2U) * coarseLatticeCount + (coarseLatticeCount / 2U)];
    outputs.referenceRockCohesionPascals = centerNode.rockCohesionPascals;
    outputs.referenceSolidusKelvin = centerNode.solidusKelvin;
    outputs.referenceLiquidusKelvin = centerNode.liquidusKelvin;
    outputs.referenceAmbientSkinKelvin = centerNode.ambientSkinKelvin;
    outputs.referenceThermalEmissivity = centerNode.thermalEmissivity;

    constexpr std::uint32_t rowsPerBatch = 16U;
    const std::size_t batchCount = (static_cast<std::size_t>(sideCells) + rowsPerBatch - 1U) / rowsPerBatch;
    std::vector<float> batchMaximumFluid(batchCount, 0.0f);
    const double parentBaseOffsetX =
        static_cast<double>(regionalTileHaloCells) + static_cast<double>(childOffsetX * 16U) - 0.5;
    const double parentBaseOffsetY =
        static_cast<double>(regionalTileHaloCells) + static_cast<double>(childOffsetY * 16U) - 0.5;
    constexpr int maximumIndex = static_cast<int>(sideCells) - 1;
    const std::vector<float>& parentIntactGrid =
        capabilities.parentHasIntact ? parentStageATile.intactElevationMeters : parentStageATile.elevationMeters;

    const CrustalFabricBasisSet fabricBasis = buildCrustalFabricBasisSet(resolveRegionalCrustFabricSeed(sourceView));
    const double planetRadiusMeters = std::max(sourceView.planetRadiusMeters, 1'000.0);
    // Evaluate Stage B 6.5 km / 900 m fabric cohesion heterogeneity on a world-aligned stride-8 (~128 m = 7 samples
    // per 900 m correlation length) coarse lattice for exact cross-tile seam alignment and ~60x fewer 3D noise evals.
    const bool evaluateCohesionFabric =
        sourceView.hasStratigraphy || capabilities.parentHasFluid || sourceView.crustalSurface != nullptr;
    AlignedTileCoarseLatticeLayout fabricLatticeLayout{};
    std::uint32_t fabricLatticeSide = 0U;
    std::vector<float> fabricCohesionLattice;
    if (evaluateCohesionFabric) {
        fabricLatticeLayout = buildAlignedTileCoarseLatticeLayout(8U);
        fabricLatticeSide = static_cast<std::uint32_t>(fabricLatticeLayout.nodeIndices.size());
        fabricCohesionLattice.resize(static_cast<std::size_t>(fabricLatticeSide) * fabricLatticeSide);
        for (std::uint32_t latticeRow = 0U; latticeRow < fabricLatticeSide; ++latticeRow) {
            const std::uint32_t cellRow = fabricLatticeLayout.nodeIndices[latticeRow];
            const std::size_t latticeRowOffset = static_cast<std::size_t>(latticeRow) * fabricLatticeSide;
            for (std::uint32_t latticeColumn = 0U; latticeColumn < fabricLatticeSide; ++latticeColumn) {
                const std::uint32_t cellColumn = fabricLatticeLayout.nodeIndices[latticeColumn];
                const auto nodeGeometry = computeCubeSphereCellGeometryFromTangents(
                    tileKey.faceIndex, axisTangents.tangentU[cellColumn], axisTangents.derivativeU[cellColumn],
                    axisTangents.tangentV[cellRow], axisTangents.derivativeV[cellRow], coordinateStep,
                    planetRadiusMeters);
                fabricCohesionLattice[latticeRowOffset + latticeColumn] =
                    static_cast<float>(evaluateStageBCrustalCohesionMultiplier(fabricBasis, nodeGeometry.unitDirection,
                                                                               planetRadiusMeters));
            }
        }
    }

    const auto upsampleBatch = [&](std::size_t batchIndex) {
        const std::uint32_t beginRow = static_cast<std::uint32_t>(batchIndex * rowsPerBatch);
        const std::uint32_t endRow = std::min(beginRow + rowsPerBatch, sideCells);

        for (std::uint32_t row = beginRow; row < endRow; ++row) {
            const double parentY = parentBaseOffsetY +
                                   (static_cast<double>(row) - static_cast<double>(regionalTileHaloCells) + 0.5) / 16.0;
            const int baseY = static_cast<int>(std::floor(parentY));
            const float fractionY = static_cast<float>(parentY - static_cast<double>(baseY));
            const int indexY0 = std::clamp(baseY, 0, maximumIndex);
            const int indexY1 = std::min(indexY0 + 1, maximumIndex);
            const float bilinearY = std::clamp(fractionY, 0.0f, 1.0f);
            const std::size_t parentRow0 = static_cast<std::size_t>(indexY0) * sideCells;
            const std::size_t parentRow1 = static_cast<std::size_t>(indexY1) * sideCells;
            const std::size_t rowOffset = static_cast<std::size_t>(row) * sideCells;
            const std::uint32_t latticeRow0 = lattice.bracketIndex[row];
            const float latticeFractionY = lattice.bracketFraction[row];

            for (std::uint32_t column = 0U; column < sideCells; ++column) {
                const double parentX =
                    parentBaseOffsetX +
                    (static_cast<double>(column) - static_cast<double>(regionalTileHaloCells) + 0.5) / 16.0;
                const std::size_t cellIndex = rowOffset + column;
                const auto upsampled = upsampleChildCellStateFromParent(
                    parentStageATile, parentIntactGrid, capabilities, axisTangents, tileKey.faceIndex, coordinateStep,
                    sourceView.planetRadiusMeters, row, column, parentX, baseY, fractionY, bilinearY, parentRow0,
                    parentRow1, maximumIndex, cellIndex, outputs.unitDirections, outputs.spacingU, outputs.spacingV,
                    outputs.cellArea, tileOut);
                if (capabilities.parentHasFluid) {
                    batchMaximumFluid[batchIndex] =
                        std::max(batchMaximumFluid[batchIndex], upsampled.mobileFluidMeters);
                }

                if (evaluateCohesionFabric) {
                    const std::uint32_t latticeColumn0 = lattice.bracketIndex[column];
                    const float latticeFractionX = lattice.bracketFraction[column];
                    const auto& node00 =
                        lattice.nodes[static_cast<std::size_t>(latticeRow0) * coarseLatticeCount + latticeColumn0];
                    const auto& node10 =
                        lattice.nodes[static_cast<std::size_t>(latticeRow0) * coarseLatticeCount + latticeColumn0 + 1U];
                    const auto& node01 =
                        lattice.nodes[static_cast<std::size_t>(latticeRow0 + 1U) * coarseLatticeCount + latticeColumn0];
                    const auto& node11 = lattice.nodes[static_cast<std::size_t>(latticeRow0 + 1U) * coarseLatticeCount +
                                                       latticeColumn0 + 1U];
                    const float latticeWeight00 = (1.0f - latticeFractionX) * (1.0f - latticeFractionY);
                    const float latticeWeight10 = latticeFractionX * (1.0f - latticeFractionY);
                    const float latticeWeight01 = (1.0f - latticeFractionX) * latticeFractionY;
                    const float latticeWeight11 = latticeFractionX * latticeFractionY;
                    const std::uint32_t fabricColumn0 = fabricLatticeLayout.bracketIndex[column];
                    const std::uint32_t fabricRow0 = fabricLatticeLayout.bracketIndex[row];
                    const float fabricFractionX = fabricLatticeLayout.bracketFraction[column];
                    const float fabricFractionY = fabricLatticeLayout.bracketFraction[row];
                    const std::size_t fabricRowOffset0 = static_cast<std::size_t>(fabricRow0) * fabricLatticeSide;
                    const std::size_t fabricRowOffset1 = static_cast<std::size_t>(fabricRow0 + 1U) * fabricLatticeSide;
                    const float fabricCohesionMultiplier =
                        (1.0f - fabricFractionX) * (1.0f - fabricFractionY) *
                            fabricCohesionLattice[fabricRowOffset0 + fabricColumn0] +
                        fabricFractionX * (1.0f - fabricFractionY) *
                            fabricCohesionLattice[fabricRowOffset0 + fabricColumn0 + 1U] +
                        (1.0f - fabricFractionX) * fabricFractionY *
                            fabricCohesionLattice[fabricRowOffset1 + fabricColumn0] +
                        fabricFractionX * fabricFractionY *
                            fabricCohesionLattice[fabricRowOffset1 + fabricColumn0 + 1U];
                    outputs.rockCohesionPascals[cellIndex] =
                        (latticeWeight00 * node00.rockCohesionPascals + latticeWeight10 * node10.rockCohesionPascals +
                         latticeWeight01 * node01.rockCohesionPascals + latticeWeight11 * node11.rockCohesionPascals) *
                        fabricCohesionMultiplier;
                    if (capabilities.parentHasFluid) {
                        outputs.fluidDensityKilogramsPerCubicMeter[cellIndex] =
                            latticeWeight00 * node00.fluidDensityKilogramsPerCubicMeter +
                            latticeWeight10 * node10.fluidDensityKilogramsPerCubicMeter +
                            latticeWeight01 * node01.fluidDensityKilogramsPerCubicMeter +
                            latticeWeight11 * node11.fluidDensityKilogramsPerCubicMeter;
                        outputs.fluidViscosityPascalSeconds[cellIndex] =
                            latticeWeight00 * node00.fluidViscosityPascalSeconds +
                            latticeWeight10 * node10.fluidViscosityPascalSeconds +
                            latticeWeight01 * node01.fluidViscosityPascalSeconds +
                            latticeWeight11 * node11.fluidViscosityPascalSeconds;
                    }
                    if (sourceView.hasStratigraphy) {
                        outputs.stratigraphy.horizonElevationMeters[cellIndex] =
                            latticeWeight00 * node00.horizonElevationMeters +
                            latticeWeight10 * node10.horizonElevationMeters +
                            latticeWeight01 * node01.horizonElevationMeters +
                            latticeWeight11 * node11.horizonElevationMeters;
                        for (std::size_t slot = 0U; slot < 3U; ++slot) {
                            outputs.stratigraphy.upperLayerThicknessesMeters[cellIndex][slot] =
                                latticeWeight00 * node00.upperLayerThicknessesMeters[slot] +
                                latticeWeight10 * node10.upperLayerThicknessesMeters[slot] +
                                latticeWeight01 * node01.upperLayerThicknessesMeters[slot] +
                                latticeWeight11 * node11.upperLayerThicknessesMeters[slot];
                        }
                        for (std::size_t slot = 0U; slot < surfaceExplorer::surfaceStratigraphyLayerCount; ++slot) {
                            outputs.stratigraphy.layerCompetence[cellIndex][slot] =
                                latticeWeight00 * node00.layerCompetence[slot] +
                                latticeWeight10 * node10.layerCompetence[slot] +
                                latticeWeight01 * node01.layerCompetence[slot] +
                                latticeWeight11 * node11.layerCompetence[slot];
                        }
                    }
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
            if (maximumFluid > 0.1f) {
                outputs.hasEmplacedFluid = true;
                break;
            }
        }
    }
    return outputs;
}

} // namespace derivean::engine::regionalCrustCascade
