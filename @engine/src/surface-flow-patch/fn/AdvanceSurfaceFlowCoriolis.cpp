#include "surface-flow-patch/fn/SampleCenteredOrthogonalDischarge.hpp"

#include "fast-mathematics/fn/FastSineCosine.hpp"

#include <cmath>
#include <cstddef>
#include <vector>

namespace derivean::engine::surfaceFlowPatch {

double computePairCellsWetDepthMeters(const simulation::surfaceFlow::SurfaceFlowCellState& firstCell,
                                      const simulation::surfaceFlow::SurfaceFlowCellState& secondCell) noexcept {
    return computePairCellsWetDepthMetersInline(firstCell, secondCell);
}

double computeSurfaceFlowEdgeWetDepth(const LocalSurfaceFlowPatch& patch, std::size_t firstIndex,
                                      std::size_t secondIndex) noexcept {
    return computePairCellsWetDepthMetersInline(patch.state.cells[firstIndex], patch.state.cells[secondIndex]);
}

void ensureTileCoriolisRotationCache(std::span<const glm::dvec3> cellDirectionsUnit, std::uint32_t gridSideCells,
                                     std::size_t internalEdgeCount, double planetSpinAngularVelocityRadiansPerSecond,
                                     double substepSeconds, TileCoriolisRotationCache& cacheInOut) {
    if (gridSideCells < 2U || cellDirectionsUnit.size() < static_cast<std::size_t>(gridSideCells) * gridSideCells) {
        return;
    }
    if (cacheInOut.gridSideCells == gridSideCells &&
        cacheInOut.spinAngularVelocityRadiansPerSecond == planetSpinAngularVelocityRadiansPerSecond &&
        cacheInOut.substepSeconds == substepSeconds && cacheInOut.edgeCosineFactors.size() == internalEdgeCount &&
        cacheInOut.edgeSineFactors.size() == internalEdgeCount) {
        return;
    }
    cacheInOut.gridSideCells = gridSideCells;
    cacheInOut.spinAngularVelocityRadiansPerSecond = planetSpinAngularVelocityRadiansPerSecond;
    cacheInOut.substepSeconds = substepSeconds;
    cacheInOut.edgeCosineFactors.resize(internalEdgeCount);
    cacheInOut.edgeSineFactors.resize(internalEdgeCount);
    std::vector<double> edgeRotationAnglesRadians(internalEdgeCount, 0.0);
    const std::uint32_t side = gridSideCells;
    for (std::uint32_t row = 0U; row < side; ++row) {
        const std::size_t rowOffset = static_cast<std::size_t>(row) * side;
        for (std::uint32_t column = 0U; column < side; ++column) {
            const std::size_t cellIndex = rowOffset + column;
            if (column + 1U < side) {
                const std::size_t edgeIndex = horizontalInternalEdgeIndex(row, column, side);
                const double latitudeSine =
                    0.5 * (cellDirectionsUnit[cellIndex].y + cellDirectionsUnit[cellIndex + 1U].y);
                edgeRotationAnglesRadians[edgeIndex] =
                    2.0 * planetSpinAngularVelocityRadiansPerSecond * latitudeSine * substepSeconds;
            }
            if (row + 1U < side) {
                const std::size_t edgeIndex = verticalInternalEdgeIndex(row, column, side);
                const double latitudeSine =
                    0.5 * (cellDirectionsUnit[cellIndex].y + cellDirectionsUnit[cellIndex + side].y);
                edgeRotationAnglesRadians[edgeIndex] =
                    2.0 * planetSpinAngularVelocityRadiansPerSecond * latitudeSine * substepSeconds;
            }
        }
    }
    fastMathematics::evaluateFastSineCosineBatch(edgeRotationAnglesRadians.data(), cacheInOut.edgeSineFactors.data(),
                                                 cacheInOut.edgeCosineFactors.data(), internalEdgeCount);
}

void advanceTileRowStripCoriolisRotation(std::span<const simulation::surfaceFlow::SurfaceFlowCellState> tileCells,
                                         std::span<const glm::dvec3> cellDirectionsUnit,
                                         std::span<const double> readInternalDischarges,
                                         std::span<double> writeInternalDischarges,
                                         const TileFourBorderDischarges& borderDischarges, std::uint32_t side,
                                         std::uint32_t beginRow, std::uint32_t clampedEndRow,
                                         double planetSpinAngularVelocityRadiansPerSecond, double substepSeconds,
                                         const TileCoriolisRotationCache* coriolisCache) noexcept {
    const bool useCachedRotationFactors =
        coriolisCache != nullptr && coriolisCache->gridSideCells == side &&
        coriolisCache->spinAngularVelocityRadiansPerSecond == planetSpinAngularVelocityRadiansPerSecond &&
        coriolisCache->substepSeconds == substepSeconds &&
        coriolisCache->edgeCosineFactors.size() == readInternalDischarges.size() &&
        coriolisCache->edgeSineFactors.size() == readInternalDischarges.size();
    for (std::uint32_t row = beginRow; row < clampedEndRow; ++row) {
        for (std::uint32_t column = 0U; column < side; ++column) {
            const std::size_t cellIndex = static_cast<std::size_t>(row) * side + column;
            if (column + 1U < side &&
                computePairCellsWetDepthMetersInline(tileCells[cellIndex], tileCells[cellIndex + 1U]) > 0.0) {
                const std::size_t edgeIndex = horizontalInternalEdgeIndex(row, column, side);
                double cosineFactor = 1.0;
                double sineFactor = 0.0;
                if (useCachedRotationFactors) {
                    cosineFactor = coriolisCache->edgeCosineFactors[edgeIndex];
                    sineFactor = coriolisCache->edgeSineFactors[edgeIndex];
                } else {
                    const double latitudeSine =
                        0.5 * (cellDirectionsUnit[cellIndex].y + cellDirectionsUnit[cellIndex + 1U].y);
                    const double angle =
                        2.0 * planetSpinAngularVelocityRadiansPerSecond * latitudeSine * substepSeconds;
                    const auto rotationPair = fastMathematics::evaluateFastSineCosine(angle);
                    cosineFactor = rotationPair.cosine;
                    sineFactor = rotationPair.sine;
                }
                const double eastDischarge = readInternalDischarges[edgeIndex];
                const double southDischarge = sampleCenteredOrthogonalDischarge(
                    true, row, column, side, readInternalDischarges, borderDischarges);
                writeInternalDischarges[edgeIndex] = cosineFactor * eastDischarge - sineFactor * southDischarge;
            }
            if (row + 1U < side &&
                computePairCellsWetDepthMetersInline(tileCells[cellIndex], tileCells[cellIndex + side]) > 0.0) {
                const std::size_t edgeIndex = verticalInternalEdgeIndex(row, column, side);
                double cosineFactor = 1.0;
                double sineFactor = 0.0;
                if (useCachedRotationFactors) {
                    cosineFactor = coriolisCache->edgeCosineFactors[edgeIndex];
                    sineFactor = coriolisCache->edgeSineFactors[edgeIndex];
                } else {
                    const double latitudeSine =
                        0.5 * (cellDirectionsUnit[cellIndex].y + cellDirectionsUnit[cellIndex + side].y);
                    const double angle =
                        2.0 * planetSpinAngularVelocityRadiansPerSecond * latitudeSine * substepSeconds;
                    const auto rotationPair = fastMathematics::evaluateFastSineCosine(angle);
                    cosineFactor = rotationPair.cosine;
                    sineFactor = rotationPair.sine;
                }
                const double southDischarge = readInternalDischarges[edgeIndex];
                const double eastDischarge = sampleCenteredOrthogonalDischarge(
                    false, row, column, side, readInternalDischarges, borderDischarges);
                writeInternalDischarges[edgeIndex] = sineFactor * eastDischarge + cosineFactor * southDischarge;
            }
        }
    }
}

} // namespace derivean::engine::surfaceFlowPatch
