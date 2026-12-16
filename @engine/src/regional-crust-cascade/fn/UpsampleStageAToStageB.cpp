#include "regional-crust-cascade/fn/UpsampleStageAToStageB.hpp"

#include "regional-crust-cascade/constant/RegionalCrustCascadeConstants.hpp"
#include "regional-crust-cascade/fn/BuildStageBCoarseStratigraphyLattice.hpp"
#include "regional-crust-cascade/fn/RegionalCubeSphereAddressing.hpp"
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

[[nodiscard]] inline float sampleParentCatmullRom(const std::vector<float>& grid, int baseX, int baseY, float fractionX,
                                                  float fractionY) noexcept {
    constexpr int maximumIndex = static_cast<int>(sideCells) - 1;
    std::array<float, 4U> rowValues{};
    for (int offsetY = -1; offsetY <= 2; ++offsetY) {
        const std::size_t rowOffset =
            static_cast<std::size_t>(std::clamp(baseY + offsetY, 0, maximumIndex)) * sideCells;
        const float value0 = grid[rowOffset + static_cast<std::size_t>(std::clamp(baseX - 1, 0, maximumIndex))];
        const float value1 = grid[rowOffset + static_cast<std::size_t>(std::clamp(baseX, 0, maximumIndex))];
        const float value2 = grid[rowOffset + static_cast<std::size_t>(std::clamp(baseX + 1, 0, maximumIndex))];
        const float value3 = grid[rowOffset + static_cast<std::size_t>(std::clamp(baseX + 2, 0, maximumIndex))];
        rowValues[static_cast<std::size_t>(offsetY + 1)] =
            evaluateBicubicKernel(value0, value1, value2, value3, fractionX);
    }
    return evaluateBicubicKernel(rowValues[0U], rowValues[1U], rowValues[2U], rowValues[3U], fractionY);
}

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

    tileOut.elevationMeters.resize(totalCells);
    tileOut.rockDamage.resize(totalCells);
    tileOut.talusThicknessMeters.resize(totalCells);
    tileOut.exhumationDepthMeters.resize(totalCells);
    tileOut.caprockCompetence.resize(totalCells);
    tileOut.ejectaOpacity.resize(totalCells);
    tileOut.ejectaExhumationDepthMeters.resize(totalCells);
    tileOut.hasAnyEjecta = parentStageATile.hasAnyEjecta;

    outputs.unitDirections.resize(totalCells);
    outputs.spacingU.resize(totalCells);
    outputs.spacingV.resize(totalCells);
    outputs.cellArea.resize(totalCells);
    outputs.principalAxisU.resize(totalCells);
    outputs.principalAxisV.resize(totalCells);
    outputs.principalAnisotropy.resize(totalCells);
    const bool parentHasFluid = parentStageATile.emplacedFluidThicknessMeters.size() == totalCells;
    if (parentHasFluid) {
        outputs.emplacedFluidThicknessMeters.resize(totalCells);
        outputs.fluidDensityKilogramsPerCubicMeter.assign(totalCells, 2'950.0f);
        outputs.fluidViscosityPascalSeconds.assign(totalCells, 100.0f);
    }
    if (sourceView.hasStratigraphy) {
        outputs.stratigraphy.horizonElevationMeters.resize(totalCells);
        outputs.stratigraphy.upperLayerThicknessesMeters.resize(totalCells);
        outputs.stratigraphy.layerCompetence.resize(totalCells);
    }

    const auto axisTangents = precomputeTileAxisTangents(tileKey.tileX, tileKey.tileY, stageBGridResolution);
    const auto lattice = buildStageBCoarseStratigraphyLattice(sourceView, tileKey, axisTangents, coordinateStep,
                                                              needVoronoiLookupForCraters || parentHasFluid);
    outputs.touchedVoronoiCells = lattice.touchedVoronoiCells;

    constexpr std::uint32_t rowsPerBatch = 16U;
    const std::size_t batchCount = (static_cast<std::size_t>(sideCells) + rowsPerBatch - 1U) / rowsPerBatch;
    std::vector<float> batchMaximumFluid(batchCount, 0.0f);
    const double parentBaseOffsetX =
        static_cast<double>(regionalTileHaloCells) + static_cast<double>(childOffsetX * 16U) - 0.5;
    const double parentBaseOffsetY =
        static_cast<double>(regionalTileHaloCells) + static_cast<double>(childOffsetY * 16U) - 0.5;
    constexpr int maximumIndex = static_cast<int>(sideCells) - 1;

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
                const auto geometry = computeCubeSphereCellGeometryFromTangents(
                    tileKey.faceIndex, axisTangents.tangentU[column], axisTangents.derivativeU[column],
                    axisTangents.tangentV[row], axisTangents.derivativeV[row], coordinateStep,
                    sourceView.planetRadiusMeters);
                const std::size_t cellIndex = rowOffset + column;
                outputs.unitDirections[cellIndex] = geometry.unitDirection;
                outputs.spacingU[cellIndex] = static_cast<float>(geometry.spacingMetersU);
                outputs.spacingV[cellIndex] = static_cast<float>(geometry.spacingMetersV);
                outputs.cellArea[cellIndex] = static_cast<float>(geometry.spacingMetersU * geometry.spacingMetersV);

                const int baseX = static_cast<int>(std::floor(parentX));
                const float fractionX = static_cast<float>(parentX - static_cast<double>(baseX));
                const int indexX0 = std::clamp(baseX, 0, maximumIndex);
                const int indexX1 = std::min(indexX0 + 1, maximumIndex);
                const float bilinearX = std::clamp(fractionX, 0.0f, 1.0f);
                const std::size_t i00 = parentRow0 + static_cast<std::size_t>(indexX0);
                const std::size_t i10 = parentRow0 + static_cast<std::size_t>(indexX1);
                const std::size_t i01 = parentRow1 + static_cast<std::size_t>(indexX0);
                const std::size_t i11 = parentRow1 + static_cast<std::size_t>(indexX1);
                const float w00 = (1.0f - bilinearX) * (1.0f - bilinearY);
                const float w10 = bilinearX * (1.0f - bilinearY);
                const float w01 = (1.0f - bilinearX) * bilinearY;
                const float w11 = bilinearX * bilinearY;
                const auto readBilinear = [&](const std::vector<float>& grid) noexcept {
                    return w00 * grid[i00] + w10 * grid[i10] + w01 * grid[i01] + w11 * grid[i11];
                };

                tileOut.elevationMeters[cellIndex] =
                    sampleParentCatmullRom(parentStageATile.elevationMeters, baseX, baseY, fractionX, fractionY);
                tileOut.rockDamage[cellIndex] = std::clamp(readBilinear(parentStageATile.rockDamage), 0.0f, 1.0f);
                tileOut.talusThicknessMeters[cellIndex] =
                    std::max(0.0f, readBilinear(parentStageATile.talusThicknessMeters));
                tileOut.exhumationDepthMeters[cellIndex] =
                    std::max(0.0f, readBilinear(parentStageATile.exhumationDepthMeters));
                tileOut.caprockCompetence[cellIndex] =
                    std::clamp(readBilinear(parentStageATile.caprockCompetence), 0.10f, 1.0f);
                tileOut.ejectaOpacity[cellIndex] = std::clamp(readBilinear(parentStageATile.ejectaOpacity), 0.0f, 1.0f);
                tileOut.ejectaExhumationDepthMeters[cellIndex] =
                    std::max(0.0f, readBilinear(parentStageATile.ejectaExhumationDepthMeters));

                const float rawAxisU = readBilinear(parentStageATile.principalAxisU);
                const float rawAxisV = readBilinear(parentStageATile.principalAxisV);
                const float axisLength = std::hypot(rawAxisU, rawAxisV);
                outputs.principalAxisU[cellIndex] = axisLength > 1.0e-5f ? (rawAxisU / axisLength) : 1.0f;
                outputs.principalAxisV[cellIndex] = axisLength > 1.0e-5f ? (rawAxisV / axisLength) : 0.0f;
                outputs.principalAnisotropy[cellIndex] =
                    std::clamp(readBilinear(parentStageATile.principalAnisotropy), 0.0f, 1.0f);
                if (parentHasFluid) {
                    const float fluidThickness =
                        std::max(0.0f, readBilinear(parentStageATile.emplacedFluidThicknessMeters));
                    outputs.emplacedFluidThicknessMeters[cellIndex] = fluidThickness;
                    batchMaximumFluid[batchIndex] = std::max(batchMaximumFluid[batchIndex], fluidThickness);
                }

                if (sourceView.hasStratigraphy || parentHasFluid) {
                    const std::uint32_t latticeCol0 = lattice.bracketIndex[column];
                    const float latticeFractionX = lattice.bracketFraction[column];
                    const auto& n00 =
                        lattice.nodes[static_cast<std::size_t>(latticeRow0) * coarseLatticeCount + latticeCol0];
                    const auto& n10 =
                        lattice.nodes[static_cast<std::size_t>(latticeRow0) * coarseLatticeCount + latticeCol0 + 1U];
                    const auto& n01 =
                        lattice.nodes[static_cast<std::size_t>(latticeRow0 + 1U) * coarseLatticeCount + latticeCol0];
                    const auto& n11 =
                        lattice
                            .nodes[static_cast<std::size_t>(latticeRow0 + 1U) * coarseLatticeCount + latticeCol0 + 1U];
                    const float s00 = (1.0f - latticeFractionX) * (1.0f - latticeFractionY);
                    const float s10 = latticeFractionX * (1.0f - latticeFractionY);
                    const float s01 = (1.0f - latticeFractionX) * latticeFractionY;
                    const float s11 = latticeFractionX * latticeFractionY;
                    if (parentHasFluid) {
                        outputs.fluidDensityKilogramsPerCubicMeter[cellIndex] =
                            s00 * n00.fluidDensityKilogramsPerCubicMeter +
                            s10 * n10.fluidDensityKilogramsPerCubicMeter +
                            s01 * n01.fluidDensityKilogramsPerCubicMeter + s11 * n11.fluidDensityKilogramsPerCubicMeter;
                        outputs.fluidViscosityPascalSeconds[cellIndex] =
                            s00 * n00.fluidViscosityPascalSeconds + s10 * n10.fluidViscosityPascalSeconds +
                            s01 * n01.fluidViscosityPascalSeconds + s11 * n11.fluidViscosityPascalSeconds;
                    }
                    if (sourceView.hasStratigraphy) {
                        outputs.stratigraphy.horizonElevationMeters[cellIndex] =
                            s00 * n00.horizonElevationMeters + s10 * n10.horizonElevationMeters +
                            s01 * n01.horizonElevationMeters + s11 * n11.horizonElevationMeters;
                        for (std::size_t slot = 0U; slot < 3U; ++slot) {
                            outputs.stratigraphy.upperLayerThicknessesMeters[cellIndex][slot] =
                                s00 * n00.upperLayerThicknessesMeters[slot] +
                                s10 * n10.upperLayerThicknessesMeters[slot] +
                                s01 * n01.upperLayerThicknessesMeters[slot] +
                                s11 * n11.upperLayerThicknessesMeters[slot];
                        }
                        for (std::size_t slot = 0U; slot < surfaceExplorer::surfaceStratigraphyLayerCount; ++slot) {
                            outputs.stratigraphy.layerCompetence[cellIndex][slot] =
                                s00 * n00.layerCompetence[slot] + s10 * n10.layerCompetence[slot] +
                                s01 * n01.layerCompetence[slot] + s11 * n11.layerCompetence[slot];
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
    if (parentHasFluid) {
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
