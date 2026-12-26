#include "column-tectonics/fn/CellStrainRateTensor.hpp"

#include "planet-columns/fn/DeterministicColumnChunks.hpp"
#include "vector/fn/Vector3DoubleOperations.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <memory>

namespace derivean::simulation::columnTectonics {

void computeCellStrainRateSecondInvariant(const world::voronoiSphere::VoronoiSphereGrid& grid,
                                          std::span<const core::Vector3Double> plateVelocityVectorsMetersPerSecond,
                                          std::vector<double>& cellStrainRatePerSecondOutput,
                                          core::WorkQueue* workQueue) {
    const std::uint32_t cellCount = grid.totalCellCount;
    cellStrainRatePerSecondOutput.assign(cellCount, 0.0);
    const auto geometry = acquireStaticStrainRateGeometry(grid);
    const auto* stencils = geometry->cellStencils.data();
    const auto* eastTangents = grid.cellEastTangents.data();
    const auto* northTangents = grid.cellNorthTangents.data();
    const auto* velocities = plateVelocityVectorsMetersPerSecond.data();
    double* strainRateOutputPointer = cellStrainRatePerSecondOutput.data();
    const std::size_t chunkSize = (cellCount >= 16384U) ? 2048U : planetColumns::deterministicColumnChunkSize;

    planetColumns::dispatchDeterministicChunks(
        cellCount, chunkSize, workQueue, [&](std::size_t, std::size_t beginIndex, std::size_t endIndex) noexcept {
            for (std::size_t cellIndex = beginIndex; cellIndex < endIndex; ++cellIndex) {
                const auto& stencil = stencils[cellIndex];
                if (stencil.unweightedValid == 0U) {
                    continue;
                }
                const auto& east = eastTangents[cellIndex];
                const auto& north = northTangents[cellIndex];
                const auto& velocitySelf = velocities[cellIndex];
                const double selfEast = core::computeDotProduct(velocitySelf, east);
                const double selfNorth = core::computeDotProduct(velocitySelf, north);

                double rateEastEast = 0.0;
                double rateEastNorth = 0.0;
                double rateNorthEast = 0.0;
                double rateNorthNorth = 0.0;
                for (std::uint8_t slot = 0U; slot < stencil.neighborCount; ++slot) {
                    const auto& velocityNeighbor = velocities[stencil.neighborIndices[slot]];
                    const double cosineAngle = stencil.cosineAngles[slot];
                    const double deltaEast = core::computeDotProduct(velocityNeighbor, east) - cosineAngle * selfEast;
                    const double deltaNorth =
                        core::computeDotProduct(velocityNeighbor, north) - cosineAngle * selfNorth;
                    const double weightEast = stencil.unweightedGradientWeightEast[slot];
                    const double weightNorth = stencil.unweightedGradientWeightNorth[slot];
                    rateEastEast += deltaEast * weightEast;
                    rateEastNorth += deltaEast * weightNorth;
                    rateNorthEast += deltaNorth * weightEast;
                    rateNorthNorth += deltaNorth * weightNorth;
                }
                const double rateShear = 0.5 * (rateEastNorth + rateNorthEast);
                strainRateOutputPointer[cellIndex] =
                    std::sqrt(0.5 * (rateEastEast * rateEastEast + rateNorthNorth * rateNorthNorth +
                                     2.0 * rateShear * rateShear));
            }
        });
}

void computeIntactWeightedCellVorticityPerSecond(
    const world::voronoiSphere::VoronoiSphereGrid& grid,
    std::span<const core::Vector3Double> plateVelocityVectorsMetersPerSecond, std::span<const double> edgeDamage,
    std::vector<double>& cellVorticityPerSecondOutput, core::WorkQueue* workQueue,
    const StaticStrainRateGeometry* cachedGeometry) {
    const std::uint32_t cellCount = grid.totalCellCount;
    cellVorticityPerSecondOutput.resize(cellCount);
    std::shared_ptr<const StaticStrainRateGeometry> ownedGeometry;
    if (cachedGeometry == nullptr) {
        ownedGeometry = acquireStaticStrainRateGeometry(grid);
        cachedGeometry = ownedGeometry.get();
    }
    const auto* stencils = cachedGeometry->cellStencils.data();
    const auto* eastTangents = grid.cellEastTangents.data();
    const auto* northTangents = grid.cellNorthTangents.data();
    const auto* velocities = plateVelocityVectorsMetersPerSecond.data();
    const double* damageData = edgeDamage.empty() ? nullptr : edgeDamage.data();
    double* vorticityOutputPointer = cellVorticityPerSecondOutput.data();
    const std::size_t chunkSize = (cellCount >= 16384U) ? 2048U : planetColumns::deterministicColumnChunkSize;

    planetColumns::dispatchDeterministicChunks(
        cellCount, chunkSize, workQueue, [&](std::size_t, std::size_t beginIndex, std::size_t endIndex) noexcept {
            for (std::size_t cellIndex = beginIndex; cellIndex < endIndex; ++cellIndex) {
                const auto& stencil = stencils[cellIndex];
                const std::uint8_t neighborCount = stencil.neighborCount;
                const auto& east = eastTangents[cellIndex];
                const auto& north = northTangents[cellIndex];
                const auto& velocitySelf = velocities[cellIndex];
                const double selfEast = core::computeDotProduct(velocitySelf, east);
                const double selfNorth = core::computeDotProduct(velocitySelf, north);

                bool uniformIncidentEdgeDamage = true;
                if (damageData != nullptr && neighborCount > 0U) {
                    const double firstEdgeDamage = damageData[stencil.edgeIndices[0U]];
                    for (std::uint8_t slot = 1U; slot < neighborCount; ++slot) {
                        if (damageData[stencil.edgeIndices[slot]] != firstEdgeDamage) {
                            uniformIncidentEdgeDamage = false;
                            break;
                        }
                    }
                }

                if (uniformIncidentEdgeDamage) {
                    if (stencil.unweightedValid == 0U) {
                        vorticityOutputPointer[cellIndex] = 0.0;
                        continue;
                    }
                    double vorticityAccumulator = 0.0;
                    for (std::uint8_t slot = 0U; slot < neighborCount; ++slot) {
                        const auto& velocityNeighbor = velocities[stencil.neighborIndices[slot]];
                        const double cosineAngle = stencil.cosineAngles[slot];
                        const double deltaEast =
                            core::computeDotProduct(velocityNeighbor, east) - cosineAngle * selfEast;
                        const double deltaNorth =
                            core::computeDotProduct(velocityNeighbor, north) - cosineAngle * selfNorth;
                        vorticityAccumulator += deltaNorth * stencil.unweightedGradientWeightEast[slot] -
                                                deltaEast * stencil.unweightedGradientWeightNorth[slot];
                    }
                    vorticityOutputPointer[cellIndex] = 0.5 * vorticityAccumulator;
                    continue;
                }

                double gramEastEast = 0.0;
                double gramEastNorth = 0.0;
                double gramNorthNorth = 0.0;
                double rightEastEast = 0.0;
                double rightEastNorth = 0.0;
                double rightNorthEast = 0.0;
                double rightNorthNorth = 0.0;
                for (std::uint8_t slot = 0U; slot < neighborCount; ++slot) {
                    const double intactFraction = std::clamp(1.0 - damageData[stencil.edgeIndices[slot]], 0.0, 1.0);
                    const double weight = intactFraction * intactFraction + 1.0e-4;
                    const auto& velocityNeighbor = velocities[stencil.neighborIndices[slot]];
                    const double cosineAngle = stencil.cosineAngles[slot];
                    const double displacementEast = stencil.displacementEast[slot];
                    const double displacementNorth = stencil.displacementNorth[slot];
                    const double deltaEast = core::computeDotProduct(velocityNeighbor, east) - cosineAngle * selfEast;
                    const double deltaNorth =
                        core::computeDotProduct(velocityNeighbor, north) - cosineAngle * selfNorth;
                    const double weightedEast = weight * displacementEast;
                    const double weightedNorth = weight * displacementNorth;
                    gramEastEast += weightedEast * displacementEast;
                    gramEastNorth += weightedEast * displacementNorth;
                    gramNorthNorth += weightedNorth * displacementNorth;
                    rightEastEast += deltaEast * weightedEast;
                    rightEastNorth += deltaEast * weightedNorth;
                    rightNorthEast += deltaNorth * weightedEast;
                    rightNorthNorth += deltaNorth * weightedNorth;
                }
                const double determinant = gramEastEast * gramNorthNorth - gramEastNorth * gramEastNorth;
                if (!(determinant > 1.0e-18)) {
                    vorticityOutputPointer[cellIndex] = 0.0;
                    continue;
                }
                const double inverseDeterminant = 1.0 / determinant;
                const double rateNorthEast =
                    (gramNorthNorth * rightNorthEast - gramEastNorth * rightNorthNorth) * inverseDeterminant;
                const double rateEastNorth =
                    (gramEastEast * rightEastNorth - gramEastNorth * rightEastEast) * inverseDeterminant;
                vorticityOutputPointer[cellIndex] = 0.5 * (rateNorthEast - rateEastNorth);
            }
        });
}

} // namespace derivean::simulation::columnTectonics
