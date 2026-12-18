// Cohesive one-sided trench slab-pull body-force assembly (~370 lines): hands off persistent negative slab buoyancy
// strictly seaward across the subducting plate with caustic-free conservative Neumann-walled flexural diffusion and
// exact 3x3 analytical zero-net-global-torque projection.
#include "crustal-surface/fn/ApplyTrenchSlabPullForces.hpp"

#include "matter/fn/MaterialTotals.hpp"
#include "vector/fn/Vector3DoubleOperations.hpp"
#include "work-queue/service/WorkQueue.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <numbers>
#include <vector>

namespace derivean::simulation::crustalSurface {
namespace {

// Conrad & Lithgow-Bertelloni (2002) / Forsyth & Uyeda (1975): ~8% of hanging upper-mantle slab negative buoyancy
// transmits into net horizontal plate pull after mantle viscous drag and trench slab-bending resistance (~2.2e12 N/m
// for mature 660 km slabs), coupled across the ~500 km seaward flexural/membrane outer-rise zone of the subducting
// plate via caustic-free conservative diffusion rather than as a singular point impulse on the damaged trench hinge.
constexpr double slabPullTransmissionEfficiency = 0.08;
constexpr double seawardFlexuralCouplingWidthMeters = 500000.0;
constexpr double flexuralDiffusionSelfKeepFraction = 0.40;
constexpr std::uint32_t slabPullChunkSize = 2048U;

// Solves a symmetric 3x3 linear system J * omega = torque analytically via cofactors.
[[nodiscard]] core::Vector3Double solveSymmetric3x3(const std::array<double, 6>& matrixUpper,
                                                    const core::Vector3Double& rightHandSide) noexcept {
    const double entry00 = matrixUpper[0];
    const double entry01 = matrixUpper[1];
    const double entry02 = matrixUpper[2];
    const double entry11 = matrixUpper[3];
    const double entry12 = matrixUpper[4];
    const double entry22 = matrixUpper[5];

    const double cofactor00 = entry11 * entry22 - entry12 * entry12;
    const double cofactor01 = entry02 * entry12 - entry01 * entry22;
    const double cofactor02 = entry01 * entry12 - entry02 * entry11;
    const double cofactor11 = entry00 * entry22 - entry02 * entry02;
    const double cofactor12 = entry01 * entry02 - entry00 * entry12;
    const double cofactor22 = entry00 * entry11 - entry01 * entry01;

    const double determinant = entry00 * cofactor00 + entry01 * cofactor01 + entry02 * cofactor02;
    if (!(std::abs(determinant) > 1.0e-30)) {
        return core::Vector3Double{0.0, 0.0, 0.0};
    }
    const double inverseDeterminant = 1.0 / determinant;
    return core::Vector3Double{
        (cofactor00 * rightHandSide.coordinateX + cofactor01 * rightHandSide.coordinateY +
         cofactor02 * rightHandSide.coordinateZ) *
            inverseDeterminant,
        (cofactor01 * rightHandSide.coordinateX + cofactor11 * rightHandSide.coordinateY +
         cofactor12 * rightHandSide.coordinateZ) *
            inverseDeterminant,
        (cofactor02 * rightHandSide.coordinateX + cofactor12 * rightHandSide.coordinateY +
         cofactor22 * rightHandSide.coordinateZ) *
            inverseDeterminant,
    };
}

} // namespace

void addOneSidedTrenchSlabPullForces(const world::voronoiSphere::VoronoiSphereGrid& surfaceGrid,
                                     double planetRadiusMeters, const ThinShellCellInputs& inputs,
                                     double slabPullCouplingFactor, std::span<double> rightHandSideNewtonsInOut,
                                     core::WorkQueue* workQueue) {
    const std::uint32_t cellCount = surfaceGrid.totalCellCount;
    if (!(slabPullCouplingFactor > 0.0) || cellCount == 0U ||
        rightHandSideNewtonsInOut.size() < static_cast<std::size_t>(cellCount) * 2U ||
        inputs.subductedSlabNegativeBuoyancyKilogramsPerSquareMeter.size() != cellCount ||
        inputs.subductedSlabPullDirectionEast.size() != cellCount ||
        inputs.subductedSlabPullDirectionNorth.size() != cellCount) {
        return;
    }

    const bool hasAnyActiveSlab = std::ranges::any_of(inputs.subductedSlabNegativeBuoyancyKilogramsPerSquareMeter,
                                                      [](double slabMassPerArea) noexcept {
                                                          return slabMassPerArea > 0.0;
                                                      });
    if (!hasAnyActiveSlab) {
        return;
    }

    const double radiusSquared = planetRadiusMeters * planetRadiusMeters;
    const double effectiveCoupling = slabPullCouplingFactor * slabPullTransmissionEfficiency;
    const std::size_t chunkCount =
        std::max<std::size_t>(1U, (static_cast<std::size_t>(cellCount) + slabPullChunkSize - 1U) / slabPullChunkSize);
    const auto dispatchCellChunks = [&](auto&& callback) {
        if (workQueue != nullptr && chunkCount >= 2U) {
            workQueue->runBatch(chunkCount, callback);
        } else {
            for (std::size_t chunkIndex = 0U; chunkIndex < chunkCount; ++chunkIndex) {
                callback(chunkIndex);
            }
        }
    };

    std::vector<core::Vector3Double> frontForces3D(cellCount, core::Vector3Double{0.0, 0.0, 0.0});
    std::vector<core::Vector3Double> frontPullDirections3D(cellCount, core::Vector3Double{0.0, 0.0, 0.0});
    std::vector<double> seawardNeighborWeightSums(cellCount, 0.0);

    // Pass 1: Evaluate raw trench-cell pull vector from persistent slab negative buoyancy.
    dispatchCellChunks([&](std::size_t chunkIndex) noexcept {
        const std::uint32_t beginCell = static_cast<std::uint32_t>(chunkIndex * slabPullChunkSize);
        const std::uint32_t endCell =
            static_cast<std::uint32_t>(std::min<std::size_t>(beginCell + slabPullChunkSize, cellCount));
        for (std::uint32_t cellIndex = beginCell; cellIndex < endCell; ++cellIndex) {
            const double slabMassPerArea = inputs.subductedSlabNegativeBuoyancyKilogramsPerSquareMeter[cellIndex];
            if (!(slabMassPerArea > 0.0)) {
                continue;
            }
            const double directionEast = inputs.subductedSlabPullDirectionEast[cellIndex];
            const double directionNorth = inputs.subductedSlabPullDirectionNorth[cellIndex];
            const double directionNorm = std::hypot(directionEast, directionNorth);
            if (!(directionNorm > 1.0e-12)) {
                continue;
            }
            const double solidCoherence = std::clamp(1.0 - inputs.fluidMobilityFactors[cellIndex], 0.0, 1.0);
            const double gravity = std::max(inputs.surfaceGravityMetersPerSecondSquared[cellIndex], 0.0);
            const double cellArea = radiusSquared * surfaceGrid.cellSolidAnglesSteradians[cellIndex];
            const double forceMagnitudeNewtons =
                effectiveCoupling * gravity * slabMassPerArea * cellArea * solidCoherence;
            if (!(forceMagnitudeNewtons > 0.0)) {
                continue;
            }
            const double unitEast = directionEast / directionNorm;
            const double unitNorth = directionNorth / directionNorm;
            const core::Vector3Double unitPullDirection =
                core::addVectors(core::scaleVector(surfaceGrid.cellEastTangents[cellIndex], unitEast),
                                 core::scaleVector(surfaceGrid.cellNorthTangents[cellIndex], unitNorth));
            frontPullDirections3D[cellIndex] = unitPullDirection;
            frontForces3D[cellIndex] = core::scaleVector(unitPullDirection, forceMagnitudeNewtons);
        }
    });

    // Pass 2a: Strict one-hop seaward handoff from the shattered trench hinge onto the subducting plate, while marking
    // landward overriding-plate cells as a Neumann barrier so subsequent flexural smoothing never leaks across the
    // trench onto the overriding plate.
    dispatchCellChunks([&](std::size_t chunkIndex) noexcept {
        const std::uint32_t beginCell = static_cast<std::uint32_t>(chunkIndex * slabPullChunkSize);
        const std::uint32_t endCell =
            static_cast<std::uint32_t>(std::min<std::size_t>(beginCell + slabPullChunkSize, cellCount));
        for (std::uint32_t cellIndex = beginCell; cellIndex < endCell; ++cellIndex) {
            const double forceLength = core::computeVectorLength(frontForces3D[cellIndex]);
            if (!(forceLength > 0.0)) {
                seawardNeighborWeightSums[cellIndex] = 0.0;
                continue;
            }
            const core::Vector3Double& unitPullDirection = frontPullDirections3D[cellIndex];
            const std::uint8_t neighborCount = surfaceGrid.cellPolygonVertexCounts[cellIndex];
            double seawardSum = 0.0;
            for (std::uint8_t slot = 0U; slot < neighborCount; ++slot) {
                const std::uint32_t edgeIndex = surfaceGrid.cellIncidentEdgeIndices[cellIndex][slot];
                const std::int8_t edgeSign = surfaceGrid.cellIncidentEdgeSigns[cellIndex][slot];
                const auto& edge = surfaceGrid.edges[edgeIndex];
                const core::Vector3Double& outwardFromSelf =
                    (edgeSign > 0) ? edge.outwardTangentFromFirst : edge.outwardTangentFromSecond;
                const double seawardAlignment = -core::computeDotProduct(outwardFromSelf, unitPullDirection);
                if (seawardAlignment > 0.0) {
                    seawardSum += seawardAlignment;
                }
            }
            seawardNeighborWeightSums[cellIndex] = seawardSum;
        }
    });

    std::vector<std::uint8_t> isOverridingPlateCell(cellCount, 0U);
    std::vector<core::Vector3Double> diffusedForces3D(cellCount, core::Vector3Double{0.0, 0.0, 0.0});
    std::vector<core::Vector3Double> nextForces3D(cellCount, core::Vector3Double{0.0, 0.0, 0.0});

    dispatchCellChunks([&](std::size_t chunkIndex) noexcept {
        const std::uint32_t beginCell = static_cast<std::uint32_t>(chunkIndex * slabPullChunkSize);
        const std::uint32_t endCell =
            static_cast<std::uint32_t>(std::min<std::size_t>(beginCell + slabPullChunkSize, cellCount));
        for (std::uint32_t cellIndex = beginCell; cellIndex < endCell; ++cellIndex) {
            core::Vector3Double receivedForce = (seawardNeighborWeightSums[cellIndex] > 0.0)
                                                    ? core::Vector3Double{0.0, 0.0, 0.0}
                                                    : frontForces3D[cellIndex];
            bool hasLandwardTrenchNeighbor = false;
            bool hasSeawardTrenchNeighbor = false;
            const std::uint8_t neighborCount = surfaceGrid.cellPolygonVertexCounts[cellIndex];
            for (std::uint8_t slot = 0U; slot < neighborCount; ++slot) {
                const std::uint32_t edgeIndex = surfaceGrid.cellIncidentEdgeIndices[cellIndex][slot];
                const auto& edge = surfaceGrid.edges[edgeIndex];
                const std::uint32_t neighborCell =
                    (edge.firstCellIndex == cellIndex) ? edge.secondCellIndex : edge.firstCellIndex;
                const double neighborSeawardSum = seawardNeighborWeightSums[neighborCell];
                if (!(neighborSeawardSum > 0.0)) {
                    continue;
                }
                const core::Vector3Double& outwardFromNeighbor = (edge.firstCellIndex == neighborCell)
                                                                     ? edge.outwardTangentFromFirst
                                                                     : edge.outwardTangentFromSecond;
                const double seawardAlignment =
                    -core::computeDotProduct(outwardFromNeighbor, frontPullDirections3D[neighborCell]);
                if (seawardAlignment > 0.0) {
                    hasSeawardTrenchNeighbor = true;
                    receivedForce =
                        core::addVectors(receivedForce, core::scaleVector(frontForces3D[neighborCell],
                                                                          seawardAlignment / neighborSeawardSum));
                } else if (seawardAlignment < -0.1) {
                    hasLandwardTrenchNeighbor = true;
                }
            }
            if (hasLandwardTrenchNeighbor && !hasSeawardTrenchNeighbor &&
                !(seawardNeighborWeightSums[cellIndex] > 0.0)) {
                isOverridingPlateCell[cellIndex] = 1U;
            }
            diffusedForces3D[cellIndex] =
                core::projectOntoTangentPlane(receivedForce, surfaceGrid.cellDirections[cellIndex]);
        }
    });

    // Pass 2b: Caustic-free conservative isotropic diffusion strictly across non-overriding subducting-plate cells.
    // Satisfies the discrete maximum principle so curved trenches cannot focus geodesic force caustics onto one cell.
    std::vector<std::uint8_t> subductingNeighborCounts(cellCount, 0U);
    dispatchCellChunks([&](std::size_t chunkIndex) noexcept {
        const std::uint32_t beginCell = static_cast<std::uint32_t>(chunkIndex * slabPullChunkSize);
        const std::uint32_t endCell =
            static_cast<std::uint32_t>(std::min<std::size_t>(beginCell + slabPullChunkSize, cellCount));
        for (std::uint32_t cellIndex = beginCell; cellIndex < endCell; ++cellIndex) {
            if (isOverridingPlateCell[cellIndex] != 0U) {
                continue;
            }
            std::uint8_t validNeighbors = 0U;
            const std::uint8_t neighborCount = surfaceGrid.cellPolygonVertexCounts[cellIndex];
            for (std::uint8_t slot = 0U; slot < neighborCount; ++slot) {
                const std::uint32_t edgeIndex = surfaceGrid.cellIncidentEdgeIndices[cellIndex][slot];
                const auto& edge = surfaceGrid.edges[edgeIndex];
                const std::uint32_t neighborCell =
                    (edge.firstCellIndex == cellIndex) ? edge.secondCellIndex : edge.firstCellIndex;
                if (isOverridingPlateCell[neighborCell] == 0U) {
                    ++validNeighbors;
                }
            }
            subductingNeighborCounts[cellIndex] = validNeighbors;
        }
    });

    const double meanCellSpacingMeters =
        planetRadiusMeters * std::sqrt((4.0 * std::numbers::pi) / static_cast<double>(cellCount));
    const std::uint32_t diffusionPassCount = static_cast<std::uint32_t>(
        std::clamp(std::ceil(seawardFlexuralCouplingWidthMeters / std::max(meanCellSpacingMeters, 1.0)), 1.0, 4.0));
    constexpr double diffusionOutflowFraction = 1.0 - flexuralDiffusionSelfKeepFraction;

    for (std::uint32_t passIndex = 0U; passIndex < diffusionPassCount; ++passIndex) {
        dispatchCellChunks([&](std::size_t chunkIndex) noexcept {
            const std::uint32_t beginCell = static_cast<std::uint32_t>(chunkIndex * slabPullChunkSize);
            const std::uint32_t endCell =
                static_cast<std::uint32_t>(std::min<std::size_t>(beginCell + slabPullChunkSize, cellCount));
            for (std::uint32_t cellIndex = beginCell; cellIndex < endCell; ++cellIndex) {
                if (isOverridingPlateCell[cellIndex] != 0U) {
                    nextForces3D[cellIndex] = diffusedForces3D[cellIndex];
                    continue;
                }
                const double selfKeep =
                    subductingNeighborCounts[cellIndex] > 0U ? flexuralDiffusionSelfKeepFraction : 1.0;
                core::Vector3Double blendedForce = core::scaleVector(diffusedForces3D[cellIndex], selfKeep);
                const std::uint8_t neighborCount = surfaceGrid.cellPolygonVertexCounts[cellIndex];
                for (std::uint8_t slot = 0U; slot < neighborCount; ++slot) {
                    const std::uint32_t edgeIndex = surfaceGrid.cellIncidentEdgeIndices[cellIndex][slot];
                    const auto& edge = surfaceGrid.edges[edgeIndex];
                    const std::uint32_t neighborCell =
                        (edge.firstCellIndex == cellIndex) ? edge.secondCellIndex : edge.firstCellIndex;
                    const std::uint8_t neighborDegree = subductingNeighborCounts[neighborCell];
                    if (isOverridingPlateCell[neighborCell] != 0U || neighborDegree == 0U) {
                        continue;
                    }
                    const double share = diffusionOutflowFraction / static_cast<double>(neighborDegree);
                    blendedForce =
                        core::addVectors(blendedForce, core::scaleVector(diffusedForces3D[neighborCell], share));
                }
                nextForces3D[cellIndex] =
                    core::projectOntoTangentPlane(blendedForce, surfaceGrid.cellDirections[cellIndex]);
            }
        });
        std::swap(diffusedForces3D, nextForces3D);
    }

    // Pass 3: Compute deterministic torque and spherical inertia sums over the smoothed seaward slab-pull field.
    std::vector<core::Vector3Double> gatheredForces3D(cellCount, core::Vector3Double{0.0, 0.0, 0.0});
    std::vector<core::Vector3Double> chunkTorques(chunkCount, core::Vector3Double{0.0, 0.0, 0.0});
    std::vector<std::array<double, 6>> chunkInertiaUpper(chunkCount, std::array<double, 6>{});

    dispatchCellChunks([&](std::size_t chunkIndex) noexcept {
        const std::uint32_t beginCell = static_cast<std::uint32_t>(chunkIndex * slabPullChunkSize);
        const std::uint32_t endCell =
            static_cast<std::uint32_t>(std::min<std::size_t>(beginCell + slabPullChunkSize, cellCount));
        world::CompensatedSum torqueX{};
        world::CompensatedSum torqueY{};
        world::CompensatedSum torqueZ{};
        std::array<world::CompensatedSum, 6> inertiaSums{};

        for (std::uint32_t cellIndex = beginCell; cellIndex < endCell; ++cellIndex) {
            const core::Vector3Double& selfNormal = surfaceGrid.cellDirections[cellIndex];
            const core::Vector3Double tangentForce =
                core::projectOntoTangentPlane(diffusedForces3D[cellIndex], selfNormal);
            gatheredForces3D[cellIndex] = tangentForce;

            const core::Vector3Double position = core::scaleVector(selfNormal, planetRadiusMeters);
            const core::Vector3Double cellTorque = core::computeCrossProduct(position, tangentForce);
            world::accumulate(torqueX, cellTorque.coordinateX);
            world::accumulate(torqueY, cellTorque.coordinateY);
            world::accumulate(torqueZ, cellTorque.coordinateZ);

            const double cellArea = radiusSquared * surfaceGrid.cellSolidAnglesSteradians[cellIndex];
            const double areaRadiusSquared = cellArea * radiusSquared;
            const double normalX = selfNormal.coordinateX;
            const double normalY = selfNormal.coordinateY;
            const double normalZ = selfNormal.coordinateZ;
            world::accumulate(inertiaSums[0], areaRadiusSquared * (1.0 - normalX * normalX));
            world::accumulate(inertiaSums[1], -areaRadiusSquared * (normalX * normalY));
            world::accumulate(inertiaSums[2], -areaRadiusSquared * (normalX * normalZ));
            world::accumulate(inertiaSums[3], areaRadiusSquared * (1.0 - normalY * normalY));
            world::accumulate(inertiaSums[4], -areaRadiusSquared * (normalY * normalZ));
            world::accumulate(inertiaSums[5], areaRadiusSquared * (1.0 - normalZ * normalZ));
        }

        chunkTorques[chunkIndex] =
            core::Vector3Double{world::combined(torqueX), world::combined(torqueY), world::combined(torqueZ)};
        for (std::size_t entry = 0U; entry < 6U; ++entry) {
            chunkInertiaUpper[chunkIndex][entry] = world::combined(inertiaSums[entry]);
        }
    });

    world::CompensatedSum totalTorqueX{};
    world::CompensatedSum totalTorqueY{};
    world::CompensatedSum totalTorqueZ{};
    std::array<world::CompensatedSum, 6> totalInertiaSums{};
    for (std::size_t chunkIndex = 0U; chunkIndex < chunkCount; ++chunkIndex) {
        world::accumulate(totalTorqueX, chunkTorques[chunkIndex].coordinateX);
        world::accumulate(totalTorqueY, chunkTorques[chunkIndex].coordinateY);
        world::accumulate(totalTorqueZ, chunkTorques[chunkIndex].coordinateZ);
        for (std::size_t entry = 0U; entry < 6U; ++entry) {
            world::accumulate(totalInertiaSums[entry], chunkInertiaUpper[chunkIndex][entry]);
        }
    }
    const core::Vector3Double totalTorque{world::combined(totalTorqueX), world::combined(totalTorqueY),
                                          world::combined(totalTorqueZ)};
    std::array<double, 6> totalInertiaUpper{};
    for (std::size_t entry = 0U; entry < 6U; ++entry) {
        totalInertiaUpper[entry] = world::combined(totalInertiaSums[entry]);
    }
    const core::Vector3Double reactionAngularScale = solveSymmetric3x3(totalInertiaUpper, totalTorque);

    // Pass 3: Subtract exact uniform rigid-rotation reaction stress so global net slab-pull torque == 0.
    dispatchCellChunks([&](std::size_t chunkIndex) noexcept {
        const std::uint32_t beginCell = static_cast<std::uint32_t>(chunkIndex * slabPullChunkSize);
        const std::uint32_t endCell =
            static_cast<std::uint32_t>(std::min<std::size_t>(beginCell + slabPullChunkSize, cellCount));
        for (std::uint32_t cellIndex = beginCell; cellIndex < endCell; ++cellIndex) {
            const double cellArea = radiusSquared * surfaceGrid.cellSolidAnglesSteradians[cellIndex];
            const core::Vector3Double position =
                core::scaleVector(surfaceGrid.cellDirections[cellIndex], planetRadiusMeters);
            const core::Vector3Double reactionForce =
                core::scaleVector(core::computeCrossProduct(reactionAngularScale, position), cellArea);
            const core::Vector3Double balancedForce = core::subtractVectors(gatheredForces3D[cellIndex], reactionForce);
            rightHandSideNewtonsInOut[2U * cellIndex] +=
                core::computeDotProduct(balancedForce, surfaceGrid.cellEastTangents[cellIndex]);
            rightHandSideNewtonsInOut[2U * cellIndex + 1U] +=
                core::computeDotProduct(balancedForce, surfaceGrid.cellNorthTangents[cellIndex]);
        }
    });
}

} // namespace derivean::simulation::crustalSurface
