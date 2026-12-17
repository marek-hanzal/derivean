#include "crustal-surface/fn/BuildThinShellPlateOperator.hpp"

#include "crustal-surface/fn/ThinShellTriangleGeometry.hpp"
#include "work-queue/service/WorkQueue.hpp"

#include <algorithm>
#include <array>
#include <cmath>

namespace derivean::simulation::crustalSurface {

void assembleThinShellPlateSystem(const world::voronoiSphere::VoronoiSphereGrid& surfaceGrid, double planetRadiusMeters,
                                  const ThinShellCellInputs& inputs, const CrustalSurfaceConfiguration& configuration,
                                  bool assembleRightHandSide, ThinShellAssembledSystem& systemOut,
                                  core::WorkQueue* workQueue) {
    if (!systemOut.topology || systemOut.topology->cellCount != surfaceGrid.totalCellCount) {
        systemOut.topology = acquireThinShellMeshTopology(surfaceGrid);
    }
    const auto& topology = *systemOut.topology;
    const std::uint32_t cellCount = topology.cellCount;
    systemOut.diagonalBlocks.assign(cellCount, {0.0, 0.0, 0.0, 0.0});
    systemOut.offDiagonalBlocks.assign(topology.neighborCells.size(), {0.0, 0.0, 0.0, 0.0});
    if (assembleRightHandSide) {
        systemOut.rightHandSideNewtons.assign(static_cast<std::size_t>(cellCount) * 2U, 0.0);
    }

    const double radiusSquared = planetRadiusMeters * planetRadiusMeters;
    const double slabCoupling = std::max(configuration.slabPullCouplingFactor, 0.0);

    const auto assembleRange = [&](std::uint32_t beginCell, std::uint32_t endCell) noexcept {
        for (std::uint32_t cellIndex = beginCell; cellIndex < endCell; ++cellIndex) {
            const double cellArea = radiusSquared * surfaceGrid.cellSolidAnglesSteradians[cellIndex];
            const double basalStiffness =
                cellArea * std::max(inputs.basalDragCoefficientsPascalSecondsPerMeter[cellIndex], 1.0);
            sphericalMultigrid::Block2x2 diagonalBlock{basalStiffness, 0.0, 0.0, basalStiffness};
            double rightHandSideEast = assembleRightHandSide
                                           ? (basalStiffness * inputs.basalMantleVelocityEastMetersPerSecond[cellIndex])
                                           : 0.0;
            double rightHandSideNorth =
                assembleRightHandSide ? (basalStiffness * inputs.basalMantleVelocityNorthMetersPerSecond[cellIndex])
                                      : 0.0;

            const std::size_t rowBegin = topology.rowOffsets[cellIndex];
            const std::size_t rowEnd = topology.rowOffsets[cellIndex + 1U];
            const std::uint8_t triangleCount = topology.cellIncidentTriangleCounts[cellIndex];

            for (std::uint8_t slot = 0U; slot < triangleCount; ++slot) {
                const std::uint32_t triangleIndex = topology.cellIncidentTriangles[cellIndex][slot];
                const auto& vertices = surfaceGrid.triangles[triangleIndex].vertexIndices;
                const auto& frame = topology.triangleFrames[triangleIndex];
                if (!frame.valid) {
                    continue;
                }
                std::size_t localRowVertex = 3U;
                for (std::size_t index = 0U; index < 3U; ++index) {
                    if (vertices[index] == cellIndex) {
                        localRowVertex = index;
                        break;
                    }
                }
                if (localRowVertex >= 3U) {
                    continue;
                }

                constexpr double oneThird = 1.0 / 3.0;
                const double triangleThickness = oneThird * (inputs.lithosphereThicknessMeters[vertices[0]] +
                                                             inputs.lithosphereThicknessMeters[vertices[1]] +
                                                             inputs.lithosphereThicknessMeters[vertices[2]]);
                const double meanFluidMobility = std::clamp(oneThird * (inputs.fluidMobilityFactors[vertices[0]] +
                                                                        inputs.fluidMobilityFactors[vertices[1]] +
                                                                        inputs.fluidMobilityFactors[vertices[2]]),
                                                            0.0, 1.0);
                const double solidCoherence = 1.0 - meanFluidMobility;
                const double stiffnessScale = 2.0 * triangleThickness *
                                              systemOut.triangleEffectiveViscositiesPascalSeconds[triangleIndex] *
                                              frame.unitSphereArea;

                double stabilizationScale = 0.0;
                if (inputs.freeSurfaceStabilizationDurationSeconds > 0.0 && solidCoherence > 0.0) {
                    const bool hasMantleDensity = inputs.upperMantleDensityKilogramsPerCubicMeter.size() == cellCount;
                    double meanCrustalWeight = 0.0;
                    double meanCrustalDensity = 0.0;
                    double meanMantleDensity = 0.0;
                    double meanGravity = 0.0;
                    double maximumCrustalThickness = 0.0;
                    double maximumAiryBuoyantHeight = 0.0;
                    for (std::size_t localVertex = 0U; localVertex < 3U; ++localVertex) {
                        const std::uint32_t vertexCell = vertices[localVertex];
                        const double vertexThickness = std::max(inputs.crustalThicknessMeters[vertexCell], 0.0);
                        const double vertexCrustalDensity =
                            std::max(inputs.crustalDensityKilogramsPerCubicMeter[vertexCell], 0.0);
                        const double vertexMantleDensity =
                            hasMantleDensity
                                ? std::max(inputs.upperMantleDensityKilogramsPerCubicMeter[vertexCell], 1.0)
                                : 3300.0;
                        const double vertexBuoyancyContrast =
                            std::max(0.0, 1.0 - vertexCrustalDensity / vertexMantleDensity);
                        meanCrustalWeight += vertexCrustalDensity * vertexThickness;
                        meanCrustalDensity += vertexCrustalDensity;
                        meanMantleDensity += vertexMantleDensity;
                        meanGravity += inputs.surfaceGravityMetersPerSecondSquared[vertexCell];
                        maximumCrustalThickness = std::max(maximumCrustalThickness, vertexThickness);
                        maximumAiryBuoyantHeight =
                            std::max(maximumAiryBuoyantHeight, vertexBuoyancyContrast * vertexThickness);
                    }
                    meanCrustalWeight *= oneThird;
                    meanCrustalDensity *= oneThird;
                    meanMantleDensity *= oneThird;
                    meanGravity *= oneThird;
                    const double meanBuoyancyContrast =
                        meanMantleDensity > 0.0 ? std::max(0.0, 1.0 - meanCrustalDensity / meanMantleDensity) : 0.0;
                    // Upwind-consistent conservative upper bound on Airy buoyant height across the triangle (Kaus et
                    // al. 2010 FSSA): matches meanCrustalWeight * g * grad(h) on the RHS against full upwind outflow
                    // H_upwind * div(v) * dt so |G| < 1 unconditionally even on a sharp 1-cell spike (zero 2*dt
                    // ping-pong), while reducing identically to mean^2 on uniform crust and zero on rigid rotation /
                    // shear.
                    const double effectiveStabilizationHeight =
                        std::max(maximumAiryBuoyantHeight, meanBuoyancyContrast * maximumCrustalThickness);
                    stabilizationScale = solidCoherence * inputs.freeSurfaceStabilizationDurationSeconds *
                                         meanCrustalWeight * meanGravity * effectiveStabilizationHeight *
                                         frame.unitSphereArea;
                }

                const auto rowStrainMatrix = buildVertexStrainMatrix(frame, localRowVertex);

                for (std::size_t localColumnVertex = 0U; localColumnVertex < 3U; ++localColumnVertex) {
                    const auto columnStrainMatrix = (localColumnVertex == localRowVertex)
                                                        ? rowStrainMatrix
                                                        : buildVertexStrainMatrix(frame, localColumnVertex);
                    const auto block = computeSymmetricThinSheetBlock(rowStrainMatrix, columnStrainMatrix,
                                                                      stiffnessScale, stabilizationScale);
                    if (localColumnVertex == localRowVertex) {
                        for (std::size_t entry = 0U; entry < 4U; ++entry) {
                            diagonalBlock[entry] += block[entry];
                        }
                    } else {
                        const std::uint32_t neighborCell = vertices[localColumnVertex];
                        for (std::size_t edgeSlot = rowBegin; edgeSlot < rowEnd; ++edgeSlot) {
                            if (topology.neighborCells[edgeSlot] == neighborCell) {
                                for (std::size_t entry = 0U; entry < 4U; ++entry) {
                                    systemOut.offDiagonalBlocks[edgeSlot][entry] += block[entry];
                                }
                                break;
                            }
                        }
                    }
                }

                if (assembleRightHandSide && solidCoherence > 0.0) {
                    double gradientElevationU = 0.0;
                    double gradientElevationW = 0.0;
                    double gradientSlabU = 0.0;
                    double gradientSlabW = 0.0;
                    double meanGravity = 0.0;
                    double meanCrustalWeight = 0.0;
                    for (std::size_t localVertex = 0U; localVertex < 3U; ++localVertex) {
                        const std::uint32_t vertexCell = vertices[localVertex];
                        gradientElevationU +=
                            frame.gradientAlongAxisU[localVertex] * inputs.surfaceElevationMeters[vertexCell];
                        gradientElevationW +=
                            frame.gradientAlongAxisW[localVertex] * inputs.surfaceElevationMeters[vertexCell];
                        gradientSlabU += frame.gradientAlongAxisU[localVertex] *
                                         inputs.negativeBuoyancyMassPerSquareMeter[vertexCell];
                        gradientSlabW += frame.gradientAlongAxisW[localVertex] *
                                         inputs.negativeBuoyancyMassPerSquareMeter[vertexCell];
                        meanGravity += inputs.surfaceGravityMetersPerSecondSquared[vertexCell];
                        meanCrustalWeight += inputs.crustalDensityKilogramsPerCubicMeter[vertexCell] *
                                             inputs.crustalThicknessMeters[vertexCell];
                    }
                    meanGravity *= oneThird;
                    meanCrustalWeight *= oneThird;

                    const double nodalFactor = (planetRadiusMeters * frame.unitSphereArea) * oneThird * solidCoherence;
                    const double forceU = (-meanCrustalWeight * meanGravity * gradientElevationU) +
                                          (slabCoupling * meanGravity * triangleThickness * gradientSlabU);
                    const double forceW = (-meanCrustalWeight * meanGravity * gradientElevationW) +
                                          (slabCoupling * meanGravity * triangleThickness * gradientSlabW);
                    const auto& rowProjection = frame.tangentProjectionMatrices[localRowVertex];
                    rightHandSideEast += nodalFactor * (rowProjection[0] * forceU + rowProjection[2] * forceW);
                    rightHandSideNorth += nodalFactor * (rowProjection[1] * forceU + rowProjection[3] * forceW);
                }
            }

            systemOut.diagonalBlocks[cellIndex] = diagonalBlock;
            if (assembleRightHandSide) {
                systemOut.rightHandSideNewtons[2U * cellIndex] = rightHandSideEast;
                systemOut.rightHandSideNewtons[2U * cellIndex + 1U] = rightHandSideNorth;
            }
        }
    };

    constexpr std::uint32_t chunkSize = 512U;
    if (workQueue != nullptr && cellCount >= 2U * chunkSize) {
        const std::size_t chunkCount = (static_cast<std::size_t>(cellCount) + chunkSize - 1U) / chunkSize;
        workQueue->runBatch(chunkCount, [&](std::size_t chunkIndex) {
            const std::uint32_t beginCell = static_cast<std::uint32_t>(chunkIndex * chunkSize);
            const std::uint32_t endCell =
                static_cast<std::uint32_t>(std::min<std::size_t>(beginCell + chunkSize, cellCount));
            assembleRange(beginCell, endCell);
        });
    } else {
        assembleRange(0U, cellCount);
    }
}

} // namespace derivean::simulation::crustalSurface
