#include "crustal-impacts/fn/MaterialCoordinateMapping.hpp"

#include "crustal-impacts/fn/MaterialCoordinateMappingInternal.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>

namespace derivean::simulation::crustalImpacts {

core::Vector3Double readCellMaterialOriginDirection(const world::voronoiSphere::VoronoiSphereGrid& surfaceGrid,
                                                    const ImpactCraterCatalog& catalog,
                                                    std::uint32_t cellIndex) noexcept {
    const core::Vector3Double& worldDirection = surfaceGrid.cellDirections[cellIndex];
    if (cellIndex < catalog.cellMaterialOriginX.size() && cellIndex < catalog.cellMaterialOriginY.size() &&
        cellIndex < catalog.cellMaterialOriginZ.size()) {
        // Preserve exact 53-bit double worldDirection for motionless cells so remote plate drift never introduces
        // float32 quantization shifts onto stationary surfaces.
        if (catalog.cellMaterialOriginX[cellIndex] == static_cast<float>(worldDirection.coordinateX) &&
            catalog.cellMaterialOriginY[cellIndex] == static_cast<float>(worldDirection.coordinateY) &&
            catalog.cellMaterialOriginZ[cellIndex] == static_cast<float>(worldDirection.coordinateZ)) {
            return worldDirection;
        }
        const core::Vector3Double origin{
            static_cast<double>(catalog.cellMaterialOriginX[cellIndex]),
            static_cast<double>(catalog.cellMaterialOriginY[cellIndex]),
            static_cast<double>(catalog.cellMaterialOriginZ[cellIndex]),
        };
        const double lengthSquared = core::computeDotProduct(origin, origin);
        if (lengthSquared > 1.0e-12) {
            return core::scaleVector(origin, 1.0 / std::sqrt(lengthSquared));
        }
    }
    return worldDirection;
}

// Minimal SO(3) rotation mapping fromUnit -> toUnit applied to vectorToRotate (zero trig, zero small-angle dead-zone).
core::Vector3Double rotateDirectionMinimal(const core::Vector3Double& fromUnit, const core::Vector3Double& toUnit,
                                           const core::Vector3Double& vectorToRotate) noexcept {
    const core::Vector3Double delta = core::subtractVectors(toUnit, fromUnit);
    const double deltaLengthSquared = core::computeDotProduct(delta, delta);
    if (deltaLengthSquared == 0.0) {
        return vectorToRotate;
    }
    const double cosineAngle = std::clamp(1.0 - 0.5 * deltaLengthSquared, -1.0, 1.0);
    if (cosineAngle < -1.0 + 1.0e-10) {
        // Near-antipodal fallback: 180-degree rotation around an axis orthogonal to fromUnit.
        const core::Vector3Double referenceAxis = std::abs(fromUnit.coordinateX) < 0.9
                                                      ? core::Vector3Double{1.0, 0.0, 0.0}
                                                      : core::Vector3Double{0.0, 1.0, 0.0};
        const core::Vector3Double axis = core::normalizeVector(core::computeCrossProduct(fromUnit, referenceAxis));
        const double axisDot = core::computeDotProduct(axis, vectorToRotate);
        return core::normalizeVector(core::subtractVectors(core::scaleVector(axis, 2.0 * axisDot), vectorToRotate));
    }
    const core::Vector3Double crossAxis = core::computeCrossProduct(fromUnit, toUnit);
    const core::Vector3Double crossProduct = core::computeCrossProduct(crossAxis, vectorToRotate);
    const double axisProjection = core::computeDotProduct(crossAxis, vectorToRotate) / (1.0 + cosineAngle);
    const core::Vector3Double rotated{
        cosineAngle * vectorToRotate.coordinateX + crossProduct.coordinateX + axisProjection * crossAxis.coordinateX,
        cosineAngle * vectorToRotate.coordinateY + crossProduct.coordinateY + axisProjection * crossAxis.coordinateY,
        cosineAngle * vectorToRotate.coordinateZ + crossProduct.coordinateZ + axisProjection * crossAxis.coordinateZ,
    };
    return core::normalizeVector(rotated);
}

// Tests whether two Voronoi cells share an actual Delaunay edge (required because cellNeighborIndices is populated in
// edge-discovery order rather than cyclic CCW order around each vertex).
bool areVoronoiCellsAdjacent(const world::voronoiSphere::VoronoiSphereGrid& surfaceGrid, std::uint32_t firstCellIndex,
                             std::uint32_t secondCellIndex) noexcept {
    if (firstCellIndex >= surfaceGrid.totalCellCount || secondCellIndex >= surfaceGrid.totalCellCount ||
        firstCellIndex == secondCellIndex) {
        return false;
    }
    const std::uint8_t degree = std::min<std::uint8_t>(surfaceGrid.cellPolygonVertexCounts[firstCellIndex], 6U);
    for (std::uint8_t slot = 0U; slot < degree; ++slot) {
        if (surfaceGrid.cellNeighborIndices[firstCellIndex][slot] == secondCellIndex) {
            return true;
        }
    }
    return false;
}

namespace detail {

bool tryComputeSphericalTriangleBarycentricWeights(const core::Vector3Double& queryDirection,
                                                   const core::Vector3Double& vertexZero,
                                                   const core::Vector3Double& vertexOne,
                                                   const core::Vector3Double& vertexTwo,
                                                   std::array<double, 3U>& weightsOut) noexcept {
    const double determinant = core::computeDotProduct(vertexZero, core::computeCrossProduct(vertexOne, vertexTwo));
    if (!(std::abs(determinant) > 1.0e-14)) {
        return false;
    }
    const double orientationSign = determinant >= 0.0 ? 1.0 : -1.0;
    const double volumeZero =
        orientationSign * core::computeDotProduct(queryDirection, core::computeCrossProduct(vertexOne, vertexTwo));
    const double volumeOne =
        orientationSign * core::computeDotProduct(queryDirection, core::computeCrossProduct(vertexTwo, vertexZero));
    const double volumeTwo =
        orientationSign * core::computeDotProduct(queryDirection, core::computeCrossProduct(vertexZero, vertexOne));
    const double tolerance = -1.0e-11 * std::abs(determinant);
    if (volumeZero < tolerance || volumeOne < tolerance || volumeTwo < tolerance) {
        return false;
    }
    const double weightZero = std::max(0.0, volumeZero);
    const double weightOne = std::max(0.0, volumeOne);
    const double weightTwo = std::max(0.0, volumeTwo);
    const double weightSum = weightZero + weightOne + weightTwo;
    if (!(weightSum > 1.0e-18)) {
        return false;
    }
    const double inverseSum = 1.0 / weightSum;
    weightsOut = {weightZero * inverseSum, weightOne * inverseSum, weightTwo * inverseSum};
    return true;
}

} // namespace detail

// Locates the authoritative enclosing Delaunay triangle for C^0 barycentric interpolation across Voronoi cells,
// delegating directly to locateDelaunayBarycentric so standalone and prelocated samplers agree bit-for-bit.
void locateEnclosingDelaunayTriangleFast(const world::voronoiSphere::VoronoiSphereGrid& surfaceGrid,
                                         const core::Vector3Double& unitDirection, std::uint32_t nearestCellIndex,
                                         std::array<std::uint32_t, 3U>& vertexCellsOut,
                                         std::array<double, 3U>& vertexWeightsOut) noexcept {
    if (!surfaceGrid.hierarchyNodes.empty() && !surfaceGrid.triangles.empty()) {
        const auto location = world::voronoiSphere::locateDelaunayBarycentric(surfaceGrid, unitDirection);
        vertexCellsOut = location.vertexCellIndices;
        vertexWeightsOut = location.barycentricWeights;
        return;
    }

    const std::uint32_t cellCount = surfaceGrid.totalCellCount;
    if (nearestCellIndex < cellCount) {
        const std::uint8_t degree = std::min<std::uint8_t>(surfaceGrid.cellPolygonVertexCounts[nearestCellIndex], 6U);
        const core::Vector3Double centerVector = surfaceGrid.cellDirections[nearestCellIndex];
        for (std::uint8_t firstSlot = 0U; firstSlot < degree; ++firstSlot) {
            const std::uint32_t firstNeighbor = surfaceGrid.cellNeighborIndices[nearestCellIndex][firstSlot];
            for (std::uint8_t secondSlot = static_cast<std::uint8_t>(firstSlot + 1U); secondSlot < degree;
                 ++secondSlot) {
                const std::uint32_t secondNeighbor = surfaceGrid.cellNeighborIndices[nearestCellIndex][secondSlot];
                if (!areVoronoiCellsAdjacent(surfaceGrid, firstNeighbor, secondNeighbor)) {
                    continue;
                }
                std::array<double, 3U> barycentricWeights{};
                if (detail::tryComputeSphericalTriangleBarycentricWeights(
                        unitDirection, centerVector, surfaceGrid.cellDirections[firstNeighbor],
                        surfaceGrid.cellDirections[secondNeighbor], barycentricWeights)) {
                    vertexCellsOut = {nearestCellIndex, firstNeighbor, secondNeighbor};
                    vertexWeightsOut = barycentricWeights;
                    return;
                }
            }
        }
    }

    vertexCellsOut = {nearestCellIndex, nearestCellIndex, nearestCellIndex};
    vertexWeightsOut = {1.0, 0.0, 0.0};
}

// Canonicalizes tiny barycentric weights inside the Delaunay walk tolerance band (|signedVolume| <= 1e-13 ->
// weight <= ~1e-9 at L6) so shared Delaunay edges and vertices never depend on which incident triangle a
// marching locator hint happened to select.
std::array<double, 3U> canonicalizeDelaunayBarycentricWeights(
    const std::array<double, 3U>& barycentricWeights) noexcept {
    constexpr double activeBarycentricWeightThreshold = 1.0e-8;
    std::array<double, 3U> canonicalWeights = barycentricWeights;
    double activeWeightSum = 0.0;
    for (std::size_t corner = 0U; corner < 3U; ++corner) {
        if (canonicalWeights[corner] <= activeBarycentricWeightThreshold) {
            canonicalWeights[corner] = 0.0;
        } else {
            activeWeightSum += canonicalWeights[corner];
        }
    }
    if (activeWeightSum > 1.0e-12) {
        const double inverseActiveSum = 1.0 / activeWeightSum;
        for (double& weight : canonicalWeights) {
            weight *= inverseActiveSum;
        }
        return canonicalWeights;
    }
    return barycentricWeights;
}

// Smooth barycentric evaluation of permanently baked L_surface impact relief (standalone queries without
// CrustalSurfaceState; engine queries already receive cellBakedImpactReliefMeters through surfaceElevationMeters).
double evaluateBakedImpactReliefAtDirection(const world::voronoiSphere::VoronoiSphereGrid& surfaceGrid,
                                            const ImpactCraterCatalog& catalog,
                                            const core::Vector3Double& unitDirection) noexcept {
    if (catalog.cellBakedImpactReliefMeters.size() != surfaceGrid.totalCellCount || surfaceGrid.totalCellCount == 0U) {
        return 0.0;
    }
    const auto location = world::voronoiSphere::locateDelaunayBarycentric(surfaceGrid, unitDirection);
    return location.barycentricWeights[0U] *
               static_cast<double>(catalog.cellBakedImpactReliefMeters[location.vertexCellIndices[0U]]) +
           location.barycentricWeights[1U] *
               static_cast<double>(catalog.cellBakedImpactReliefMeters[location.vertexCellIndices[1U]]) +
           location.barycentricWeights[2U] *
               static_cast<double>(catalog.cellBakedImpactReliefMeters[location.vertexCellIndices[2U]]);
}

} // namespace derivean::simulation::crustalImpacts
