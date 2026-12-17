#include "crustal-surface/fn/ComputeCellSymmetricStrainRateTensors.hpp"

#include "crustal-surface/fn/BuildThinShellPlateOperator.hpp"
#include "crustal-surface/fn/ThinShellTriangleGeometry.hpp"
#include "work-queue/service/WorkQueue.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>

namespace derivean::simulation::crustalSurface {

void computeCellSymmetricStrainRateTensors(const world::voronoiSphere::VoronoiSphereGrid& surfaceGrid,
                                           double planetRadiusMeters,
                                           std::span<const double> velocityEastMetersPerSecond,
                                           std::span<const double> velocityNorthMetersPerSecond,
                                           std::vector<CellSymmetricStrainRateTensor>& tensorsOut,
                                           core::WorkQueue* workQueue) {
    const std::uint32_t cellCount = surfaceGrid.totalCellCount;
    tensorsOut.assign(cellCount, CellSymmetricStrainRateTensor{});
    if (cellCount == 0U || velocityEastMetersPerSecond.size() != cellCount ||
        velocityNorthMetersPerSecond.size() != cellCount) {
        return;
    }

    const auto topology = acquireThinShellMeshTopology(surfaceGrid);
    const std::size_t triangleCount = surfaceGrid.triangles.size();
    const double inversePlanetRadius = 1.0 / std::max(planetRadiusMeters, 1.0);
    std::vector<TriangleSymmetricStrainRate> triangleStrains(triangleCount);

    constexpr std::size_t triangleChunkSize = 2048U;
    const auto evaluateTriangleRange = [&](std::size_t beginTriangle, std::size_t endTriangle) noexcept {
        for (std::size_t triangleIndex = beginTriangle; triangleIndex < endTriangle; ++triangleIndex) {
            const auto& frame = topology->triangleFrames[triangleIndex];
            if (!frame.valid) {
                continue;
            }
            const auto& vertices = surfaceGrid.triangles[triangleIndex].vertexIndices;
            const std::array<double, 3> vertexVelocityEast{
                velocityEastMetersPerSecond[vertices[0]],
                velocityEastMetersPerSecond[vertices[1]],
                velocityEastMetersPerSecond[vertices[2]],
            };
            const std::array<double, 3> vertexVelocityNorth{
                velocityNorthMetersPerSecond[vertices[0]],
                velocityNorthMetersPerSecond[vertices[1]],
                velocityNorthMetersPerSecond[vertices[2]],
            };
            triangleStrains[triangleIndex] = evaluateTriangleSymmetricStrainRate(
                frame, inversePlanetRadius, vertexVelocityEast, vertexVelocityNorth);
        }
    };
    if (workQueue != nullptr && triangleCount >= 2U * triangleChunkSize) {
        const std::size_t chunkCount = (triangleCount + triangleChunkSize - 1U) / triangleChunkSize;
        workQueue->runBatch(chunkCount, [&](std::size_t chunkIndex) noexcept {
            const std::size_t beginTriangle = chunkIndex * triangleChunkSize;
            const std::size_t endTriangle = std::min(beginTriangle + triangleChunkSize, triangleCount);
            evaluateTriangleRange(beginTriangle, endTriangle);
        });
    } else {
        evaluateTriangleRange(0U, triangleCount);
    }

    constexpr std::uint32_t cellChunkSize = 2048U;
    const auto gatherCellRange = [&](std::uint32_t beginCell, std::uint32_t endCell) noexcept {
        for (std::uint32_t cellIndex = beginCell; cellIndex < endCell; ++cellIndex) {
            const std::uint8_t incidentCount = topology->cellIncidentTriangleCounts[cellIndex];
            double totalWeight = 0.0;
            double weightedEastEast = 0.0;
            double weightedNorthNorth = 0.0;
            double weightedEastNorth = 0.0;

            for (std::uint8_t slot = 0U; slot < incidentCount; ++slot) {
                const std::uint32_t triangleIndex = topology->cellIncidentTriangles[cellIndex][slot];
                const auto& frame = topology->triangleFrames[triangleIndex];
                if (!frame.valid || !(frame.unitSphereArea > 0.0)) {
                    continue;
                }
                const std::uint8_t localVertex = topology->cellIncidentLocalVertices[cellIndex][slot];
                const auto& projection = frame.tangentProjectionMatrices[localVertex];
                // Nearest proper 2x2 orthogonal rotation R mapping local cell (east, north) -> triangle (axisU, axisW).
                // Rotating via R^T * epsilon_T * R preserves trace and deviatoric invariants identically.
                const double traceTerm = projection[0] + projection[3];
                const double skewTerm = projection[2] - projection[1];
                const double rotationNorm = std::hypot(traceTerm, skewTerm);
                const double cosineAngle = rotationNorm > 0.0 ? (traceTerm / rotationNorm) : 1.0;
                const double sineAngle = rotationNorm > 0.0 ? (skewTerm / rotationNorm) : 0.0;
                const double cosineSquared = cosineAngle * cosineAngle;
                const double sineSquared = sineAngle * sineAngle;
                const double cosineTimesSine = cosineAngle * sineAngle;

                const auto& strain = triangleStrains[triangleIndex];
                const double componentUU = strain.epsilonAxisUUPerSecond;
                const double componentWW = strain.epsilonAxisWWPerSecond;
                const double componentUW = strain.epsilonAxisUWPerSecond;
                const double rotatedEastEast =
                    componentUU * cosineSquared + 2.0 * componentUW * cosineTimesSine + componentWW * sineSquared;
                const double rotatedNorthNorth =
                    componentUU * sineSquared - 2.0 * componentUW * cosineTimesSine + componentWW * cosineSquared;
                const double rotatedEastNorth =
                    (componentWW - componentUU) * cosineTimesSine + componentUW * (cosineSquared - sineSquared);

                const double weight = frame.unitSphereArea;
                weightedEastEast += weight * rotatedEastEast;
                weightedNorthNorth += weight * rotatedNorthNorth;
                weightedEastNorth += weight * rotatedEastNorth;
                totalWeight += weight;
            }

            if (totalWeight > 0.0) {
                const double inverseWeight = 1.0 / totalWeight;
                tensorsOut[cellIndex] = CellSymmetricStrainRateTensor{
                    .epsilonEastEastPerSecond = weightedEastEast * inverseWeight,
                    .epsilonNorthNorthPerSecond = weightedNorthNorth * inverseWeight,
                    .epsilonEastNorthPerSecond = weightedEastNorth * inverseWeight,
                };
            }
        }
    };
    if (workQueue != nullptr && cellCount >= 2U * cellChunkSize) {
        const std::size_t chunkCount = (static_cast<std::size_t>(cellCount) + cellChunkSize - 1U) / cellChunkSize;
        workQueue->runBatch(chunkCount, [&](std::size_t chunkIndex) noexcept {
            const std::uint32_t beginCell = static_cast<std::uint32_t>(chunkIndex * cellChunkSize);
            const std::uint32_t endCell =
                static_cast<std::uint32_t>(std::min<std::size_t>(beginCell + cellChunkSize, cellCount));
            gatherCellRange(beginCell, endCell);
        });
    } else {
        gatherCellRange(0U, cellCount);
    }
}

} // namespace derivean::simulation::crustalSurface
