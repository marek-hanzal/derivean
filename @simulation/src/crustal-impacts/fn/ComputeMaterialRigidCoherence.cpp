#include "crustal-impacts/fn/GardenedRegolithInternal.hpp"

#include "crustal-impacts/fn/EvaluateFreshCraterShape.hpp"
#include "crustal-impacts/fn/MaterialCoordinateMapping.hpp"
#include "vector/fn/Vector3DoubleOperations.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <vector>

namespace derivean::simulation::crustalImpacts::detail {
namespace {

// Dimensionless deformation-distortion thresholds (ratio of singular values and scale stretch).
// Pure SO(3) rigid plate drift stored in float32 material origins incurs <= 2.4e-5 distortion up to L7, so
// <= 1.08 keeps all rigid cratons strictly at coherence == 1.0 (zero change to rigid advection), while >= 1.25
// guarantees every triangle with >= 1.25:1 stretch, compression, shear, or fold has coherence == 0.0 on all 3 corners.
constexpr double rigidCoherenceFullDistortionLimit = 1.08;
constexpr double rigidCoherenceZeroDistortionLimit = 1.25;
constexpr double foldedTriangleDistortion = 1.0e6;

// Evaluates exact permutation-invariant 2D deformation distortion of the chord triangle (worldFirst, worldSecond,
// worldThird) -> (originFirst, originSecond, originThird) via right Cauchy-Green tensor C = G_world^{-1} G_origin
// plus spherical orientation sign. Returns 1.0 under any rigid SO(3) rotation and
// max(sigmaMax / sigmaMin, sigmaMax, 1 / sigmaMin) under finite shear, stretching, compression, or folding.
[[nodiscard]] double computeTriangleDeformationDistortion(const core::Vector3Double& worldFirst,
                                                          const core::Vector3Double& worldSecond,
                                                          const core::Vector3Double& worldThird,
                                                          const core::Vector3Double& originFirst,
                                                          const core::Vector3Double& originSecond,
                                                          const core::Vector3Double& originThird) noexcept {
    const double worldSignedVolume =
        core::computeDotProduct(core::computeCrossProduct(worldFirst, worldSecond), worldThird);
    const double originSignedVolume =
        core::computeDotProduct(core::computeCrossProduct(originFirst, originSecond), originThird);
    if (worldSignedVolume * originSignedVolume <= 0.0) {
        return foldedTriangleDistortion;
    }

    const core::Vector3Double worldEdgeFirst = core::subtractVectors(worldSecond, worldFirst);
    const core::Vector3Double worldEdgeSecond = core::subtractVectors(worldThird, worldFirst);
    const double worldMetricZeroZero = core::computeDotProduct(worldEdgeFirst, worldEdgeFirst);
    const double worldMetricZeroOne = core::computeDotProduct(worldEdgeFirst, worldEdgeSecond);
    const double worldMetricOneOne = core::computeDotProduct(worldEdgeSecond, worldEdgeSecond);
    const double worldDeterminant = worldMetricZeroZero * worldMetricOneOne - worldMetricZeroOne * worldMetricZeroOne;
    if (!(worldDeterminant > 1.0e-24)) {
        return 1.0;
    }

    const core::Vector3Double originEdgeFirst = core::subtractVectors(originSecond, originFirst);
    const core::Vector3Double originEdgeSecond = core::subtractVectors(originThird, originFirst);
    const double originMetricZeroZero = core::computeDotProduct(originEdgeFirst, originEdgeFirst);
    const double originMetricZeroOne = core::computeDotProduct(originEdgeFirst, originEdgeSecond);
    const double originMetricOneOne = core::computeDotProduct(originEdgeSecond, originEdgeSecond);
    const double originDeterminant =
        originMetricZeroZero * originMetricOneOne - originMetricZeroOne * originMetricZeroOne;
    if (!(originDeterminant > 1.0e-24 * worldDeterminant)) {
        return foldedTriangleDistortion;
    }

    const double inverseWorldDeterminant = 1.0 / worldDeterminant;
    const double cauchyGreenTrace =
        (worldMetricOneOne * originMetricZeroZero - 2.0 * worldMetricZeroOne * originMetricZeroOne +
         worldMetricZeroZero * originMetricOneOne) *
        inverseWorldDeterminant;
    const double cauchyGreenDeterminant = originDeterminant * inverseWorldDeterminant;
    const double discriminant =
        std::sqrt(std::max(0.0, cauchyGreenTrace * cauchyGreenTrace - 4.0 * cauchyGreenDeterminant));
    const double maximumEigenvalue = std::max(0.5 * (cauchyGreenTrace + discriminant), 1.0e-24);
    const double minimumEigenvalue = std::clamp(cauchyGreenDeterminant / maximumEigenvalue, 1.0e-24, maximumEigenvalue);
    const double maximumSingularValue = std::sqrt(maximumEigenvalue);
    const double minimumSingularValue = std::sqrt(minimumEigenvalue);
    return std::max({maximumSingularValue / minimumSingularValue, maximumSingularValue, 1.0 / minimumSingularValue});
}

} // namespace

std::vector<double> computeCellMaterialRigidCoherence(
    const world::voronoiSphere::VoronoiSphereGrid& surfaceGrid, const ImpactCraterCatalog& catalog,
    const std::vector<core::Vector3Double>& cellMaterialOriginUnitDirections) {
    const std::uint32_t cellCount = surfaceGrid.totalCellCount;
    std::vector<double> coherenceByCell(cellCount, 1.0);
    if (cellCount == 0U || cellMaterialOriginUnitDirections.size() != cellCount) {
        return coherenceByCell;
    }

    constexpr double inverseDistortionSpan =
        1.0 / (rigidCoherenceZeroDistortionLimit - rigidCoherenceFullDistortionLimit);
    for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        const std::uint32_t centerGeneration = readCellSurfaceGenerationId(catalog, cellIndex);
        const core::Vector3Double& worldCenter = surfaceGrid.cellDirections[cellIndex];
        const core::Vector3Double& originCenter = cellMaterialOriginUnitDirections[cellIndex];
        const std::uint8_t degree = std::min<std::uint8_t>(surfaceGrid.cellPolygonVertexCounts[cellIndex], 6U);

        double worstDistortion = 1.0;
        for (std::uint8_t firstSlot = 0U; firstSlot < degree; ++firstSlot) {
            const std::uint32_t firstNeighbor = surfaceGrid.cellNeighborIndices[cellIndex][firstSlot];
            if (firstNeighbor >= cellCount || readCellSurfaceGenerationId(catalog, firstNeighbor) != centerGeneration) {
                continue;
            }
            const core::Vector3Double& worldFirst = surfaceGrid.cellDirections[firstNeighbor];
            const core::Vector3Double& originFirst = cellMaterialOriginUnitDirections[firstNeighbor];
            const core::Vector3Double worldEdgeDelta = core::subtractVectors(worldFirst, worldCenter);
            const core::Vector3Double originEdgeDelta = core::subtractVectors(originFirst, originCenter);
            const double worldEdgeSquared = core::computeDotProduct(worldEdgeDelta, worldEdgeDelta);
            const double originEdgeSquared = core::computeDotProduct(originEdgeDelta, originEdgeDelta);
            if (worldEdgeSquared > 1.0e-24) {
                const double edgeDistortion = originEdgeSquared > 1.0e-24 * worldEdgeSquared
                                                  ? std::sqrt(std::max(originEdgeSquared / worldEdgeSquared,
                                                                       worldEdgeSquared / originEdgeSquared))
                                                  : foldedTriangleDistortion;
                worstDistortion = std::max(worstDistortion, edgeDistortion);
            }

            for (std::uint8_t secondSlot = static_cast<std::uint8_t>(firstSlot + 1U); secondSlot < degree;
                 ++secondSlot) {
                const std::uint32_t secondNeighbor = surfaceGrid.cellNeighborIndices[cellIndex][secondSlot];
                if (secondNeighbor >= cellCount ||
                    readCellSurfaceGenerationId(catalog, secondNeighbor) != centerGeneration ||
                    !areVoronoiCellsAdjacent(surfaceGrid, firstNeighbor, secondNeighbor)) {
                    continue;
                }
                const double triangleDistortion = computeTriangleDeformationDistortion(
                    worldCenter, worldFirst, surfaceGrid.cellDirections[secondNeighbor], originCenter, originFirst,
                    cellMaterialOriginUnitDirections[secondNeighbor]);
                worstDistortion = std::max(worstDistortion, triangleDistortion);
            }
        }

        if (worstDistortion > rigidCoherenceFullDistortionLimit) {
            coherenceByCell[cellIndex] =
                evaluateQuinticTaper((worstDistortion - rigidCoherenceFullDistortionLimit) * inverseDistortionSpan);
        }
    }
    return coherenceByCell;
}

} // namespace derivean::simulation::crustalImpacts::detail
