// Cohesive spherical visco-plastic thin-shell FEM operator assembler (~256 lines): builds symmetric 2x2 tangent
// stiffness blocks, Kaus (2010) FSSA free-surface stabilization, curl-free Airy/ridge-push GPE forcing, and gated
// one-sided trench slab-pull body forces in parallel with 1T == NT determinism.
#include "crustal-surface/fn/BuildThinShellPlateOperator.hpp"

#include "crustal-surface/fn/ApplyTrenchSlabPullForces.hpp"
#include "crustal-surface/fn/ThinShellTriangleGeometry.hpp"
#include "work-queue/service/WorkQueue.hpp"

#include <algorithm>
#include <array>
#include <cmath>

namespace derivean::simulation::crustalSurface {
namespace {

// Exact England & McKenzie (1982) Eq. (8) nodal buoyant crustal gravitational potential energy [N/m]:
// Gamma = 0.5 * rho_c * g * H_c * max(0, 1 - rho_c / rho_m) * H_c.
[[nodiscard]] double computeVertexCrustalGravitationalPotential(const ThinShellCellInputs& inputs,
                                                                std::uint32_t vertexCell,
                                                                bool hasMantleDensity) noexcept {
    const double vertexThickness = std::max(inputs.crustalThicknessMeters[vertexCell], 0.0);
    const double vertexCrustalDensity = std::max(inputs.crustalDensityKilogramsPerCubicMeter[vertexCell], 0.0);
    const double vertexMantleDensity =
        hasMantleDensity ? std::max(inputs.upperMantleDensityKilogramsPerCubicMeter[vertexCell], 1.0) : 3300.0;
    const double vertexBuoyancyContrast = std::max(0.0, 1.0 - vertexCrustalDensity / vertexMantleDensity);
    const double vertexGravity = std::max(inputs.surfaceGravityMetersPerSecondSquared[vertexCell], 0.0);
    return 0.5 * vertexCrustalDensity * vertexThickness * vertexGravity * vertexBuoyancyContrast * vertexThickness;
}

} // namespace

void assembleThinShellPlateSystem(const world::voronoiSphere::VoronoiSphereGrid& surfaceGrid, double planetRadiusMeters,
                                  const ThinShellCellInputs& inputs, const CrustalSurfaceConfiguration& configuration,
                                  bool assembleRightHandSide, ThinShellAssembledSystem& systemOut,
                                  core::WorkQueue* workQueue) {
    if (!systemOut.topology || systemOut.topology->cellCount != surfaceGrid.totalCellCount) {
        systemOut.topology = acquireThinShellMeshTopology(surfaceGrid);
    }
    const auto& topology = *systemOut.topology;
    const std::uint32_t cellCount = topology.cellCount;
    const std::size_t triangleCount = surfaceGrid.triangles.size();
    systemOut.diagonalBlocks.resize(cellCount);
    systemOut.offDiagonalBlocks.resize(topology.neighborCells.size());
    if (assembleRightHandSide) {
        systemOut.rightHandSideNewtons.resize(static_cast<std::size_t>(cellCount) * 2U);
    }

    const double ridgePushCoupling = std::max(configuration.ridgePushCouplingFactor, 0.0);
    const bool enableSubductionAndContinents =
        configuration.enableSubductionAndContinents &&
        planetInitialization::isSubductionAndContinentsEnabled(configuration.physicsStage);
    const double slabPullCoupling =
        enableSubductionAndContinents ? std::max(configuration.slabPullCouplingFactor, 0.0) : 0.0;
    const bool hasMantleDensity = inputs.upperMantleDensityKilogramsPerCubicMeter.size() == cellCount;
    const bool hasThermalPotential = inputs.thermalLithospherePotentialNewtonsPerMeter.size() == cellCount;

    // Populate Picard-invariant per-triangle geometry and Kaus (2010) FSSA stabilization scales once per step
    // (1x per triangle instead of 3x per cell x Picard iterations).
    const bool rebuildTriangleCache = assembleRightHandSide ||
                                      systemOut.triangleStiffnessFactors.size() != triangleCount ||
                                      systemOut.triangleStabilizationScales.size() != triangleCount ||
                                      systemOut.triangleSolidCoherences.size() != triangleCount ||
                                      systemOut.triangleThicknessMeters.size() != triangleCount;
    if (rebuildTriangleCache) {
        systemOut.triangleStiffnessFactors.resize(triangleCount);
        systemOut.triangleStabilizationScales.resize(triangleCount);
        systemOut.triangleSolidCoherences.resize(triangleCount);
        systemOut.triangleThicknessMeters.resize(triangleCount);
        // Exact Kaus et al. (2010) minimum unconditionally stable Crank-Nicolson free-surface stabilization factor
        // (theta = 0.5) applied strictly to local buoyant crustal Airy GPE Gamma (which obeys conservative thickness
        // advection dH_c/dt = -H_c * div(v) with restoring -grad(Gamma)): eliminates 2*dt crustal checkerboard sloshing
        // without imposing artificial bulk viscosity against subduction convergence on intensive thermal thickness.
        constexpr double freeSurfaceStabilizationImplicitnessFactor = 0.5;
        const double effectiveStabilizationDurationSeconds =
            freeSurfaceStabilizationImplicitnessFactor * std::max(inputs.freeSurfaceStabilizationDurationSeconds, 0.0);
        const bool enableStabilization = effectiveStabilizationDurationSeconds > 0.0;

        const auto prepareTriangles = [&](std::size_t beginTriangle, std::size_t endTriangle) noexcept {
            constexpr double oneThird = 1.0 / 3.0;
            for (std::size_t triangleIndex = beginTriangle; triangleIndex < endTriangle; ++triangleIndex) {
                const auto& frame = topology.triangleFrames[triangleIndex];
                if (!frame.valid) {
                    systemOut.triangleStiffnessFactors[triangleIndex] = 0.0;
                    systemOut.triangleStabilizationScales[triangleIndex] = 0.0;
                    systemOut.triangleSolidCoherences[triangleIndex] = 0.0;
                    systemOut.triangleThicknessMeters[triangleIndex] = 0.0;
                    continue;
                }
                const auto& vertices = surfaceGrid.triangles[triangleIndex].vertexIndices;
                const double triangleThickness = oneThird * (inputs.lithosphereThicknessMeters[vertices[0]] +
                                                             inputs.lithosphereThicknessMeters[vertices[1]] +
                                                             inputs.lithosphereThicknessMeters[vertices[2]]);
                const double meanFluidMobility = std::clamp(oneThird * (inputs.fluidMobilityFactors[vertices[0]] +
                                                                        inputs.fluidMobilityFactors[vertices[1]] +
                                                                        inputs.fluidMobilityFactors[vertices[2]]),
                                                            0.0, 1.0);
                const double solidCoherence = 1.0 - meanFluidMobility;
                systemOut.triangleThicknessMeters[triangleIndex] = triangleThickness;
                systemOut.triangleSolidCoherences[triangleIndex] = solidCoherence;
                systemOut.triangleStiffnessFactors[triangleIndex] = 2.0 * triangleThickness * frame.unitSphereArea;

                double stabilizationScale = 0.0;
                if (enableStabilization && solidCoherence > 0.0) {
                    double maximumStabilizedPotential = 0.0;
                    for (std::size_t localVertex = 0U; localVertex < 3U; ++localVertex) {
                        const std::uint32_t vertexCell = vertices[localVertex];
                        // Under buoyant crustal thickness advection dH_c/dt = -H_c * div(v), crustal GPE Gamma ~ H_c^2
                        // satisfies dGamma/dt = -2 * Gamma * div(v). Applying theta * dt * 2 * max(Gamma) at
                        // theta = 0.5 yields Kaus et al. (2010) unconditional FSSA stability on crustal spikes while
                        // vanishing identically on rigid rotations, incompressible shear, and oceanic subduction zones.
                        const double vertexCrustalPotential =
                            computeVertexCrustalGravitationalPotential(inputs, vertexCell, hasMantleDensity);
                        maximumStabilizedPotential = std::max(maximumStabilizedPotential, vertexCrustalPotential);
                    }
                    stabilizationScale = solidCoherence * effectiveStabilizationDurationSeconds *
                                         (2.0 * maximumStabilizedPotential) * frame.unitSphereArea;
                }
                systemOut.triangleStabilizationScales[triangleIndex] = stabilizationScale;
            }
        };

        constexpr std::size_t triangleChunkSize = 2048U;
        if (workQueue != nullptr && triangleCount >= 2U * triangleChunkSize) {
            const std::size_t chunkCount = (triangleCount + triangleChunkSize - 1U) / triangleChunkSize;
            workQueue->runBatch(chunkCount, [&](std::size_t chunkIndex) noexcept {
                const std::size_t beginIndex = chunkIndex * triangleChunkSize;
                const std::size_t endIndex = std::min(beginIndex + triangleChunkSize, triangleCount);
                prepareTriangles(beginIndex, endIndex);
            });
        } else {
            prepareTriangles(0U, triangleCount);
        }
    }

    const double radiusSquared = planetRadiusMeters * planetRadiusMeters;

    const auto assembleRange = [&](std::uint32_t beginCell, std::uint32_t endCell) noexcept {
        constexpr double oneThird = 1.0 / 3.0;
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
            for (std::size_t edgeSlot = rowBegin; edgeSlot < rowEnd; ++edgeSlot) {
                systemOut.offDiagonalBlocks[edgeSlot] = {0.0, 0.0, 0.0, 0.0};
            }
            const std::uint8_t incidentTriangleCount = topology.cellIncidentTriangleCounts[cellIndex];

            for (std::uint8_t slot = 0U; slot < incidentTriangleCount; ++slot) {
                const std::uint32_t triangleIndex = topology.cellIncidentTriangles[cellIndex][slot];
                const auto& frame = topology.triangleFrames[triangleIndex];
                if (!frame.valid) {
                    continue;
                }
                const std::size_t localRowVertex = topology.cellIncidentLocalVertices[cellIndex][slot];
                const double stiffnessScale = systemOut.triangleStiffnessFactors[triangleIndex] *
                                              systemOut.triangleEffectiveViscositiesPascalSeconds[triangleIndex];
                const double stabilizationScale = systemOut.triangleStabilizationScales[triangleIndex];

                const auto rowStrainMatrix = buildVertexStrainMatrix(frame, localRowVertex);
                const auto diagonalContribution = computeSymmetricThinSheetBlock(rowStrainMatrix, rowStrainMatrix,
                                                                                 stiffnessScale, stabilizationScale);
                for (std::size_t entry = 0U; entry < 4U; ++entry) {
                    diagonalBlock[entry] += diagonalContribution[entry];
                }

                const auto& offDiagonalSlots = topology.cellIncidentOffDiagonalSlots[cellIndex][slot];
                for (std::size_t otherOffset = 0U; otherOffset < 2U; ++otherOffset) {
                    const std::size_t localColumnVertex = (localRowVertex + 1U + otherOffset) % 3U;
                    const std::uint32_t edgeSlot = offDiagonalSlots[otherOffset];
                    if (edgeSlot < rowEnd) {
                        const auto columnStrainMatrix = buildVertexStrainMatrix(frame, localColumnVertex);
                        const auto block = computeSymmetricThinSheetBlock(rowStrainMatrix, columnStrainMatrix,
                                                                          stiffnessScale, stabilizationScale);
                        for (std::size_t entry = 0U; entry < 4U; ++entry) {
                            systemOut.offDiagonalBlocks[edgeSlot][entry] += block[entry];
                        }
                    }
                }

                const double solidCoherence = systemOut.triangleSolidCoherences[triangleIndex];
                if (assembleRightHandSide && solidCoherence > 0.0) {
                    const auto& vertices = surfaceGrid.triangles[triangleIndex].vertexIndices;
                    double gradientCrustalPotentialU = 0.0;
                    double gradientCrustalPotentialW = 0.0;
                    double gradientThermalPotentialU = 0.0;
                    double gradientThermalPotentialW = 0.0;
                    for (std::size_t localVertex = 0U; localVertex < 3U; ++localVertex) {
                        const std::uint32_t vertexCell = vertices[localVertex];
                        const double vertexCrustalPotential =
                            computeVertexCrustalGravitationalPotential(inputs, vertexCell, hasMantleDensity);
                        gradientCrustalPotentialU += frame.gradientAlongAxisU[localVertex] * vertexCrustalPotential;
                        gradientCrustalPotentialW += frame.gradientAlongAxisW[localVertex] * vertexCrustalPotential;
                        if (hasThermalPotential) {
                            gradientThermalPotentialU += frame.gradientAlongAxisU[localVertex] *
                                                         inputs.thermalLithospherePotentialNewtonsPerMeter[vertexCell];
                            gradientThermalPotentialW += frame.gradientAlongAxisW[localVertex] *
                                                         inputs.thermalLithospherePotentialNewtonsPerMeter[vertexCell];
                        }
                    }

                    // Strictly curl-free nodal crustal Airy GPE potential gradient -grad(Gamma) (England & McKenzie
                    // 1982 Eq. 8: exact zero discrete circulation on damaged margins, zero dense-eclogite horizontal
                    // suction) + exact conservative thermal lithospheric ridge-push potential gradient (Turcotte &
                    // Schubert 2014 Eq. 6.382) gated independently by ridgePushCouplingFactor.
                    const double nodalFactor = (planetRadiusMeters * frame.unitSphereArea) * oneThird * solidCoherence;
                    const double forceU =
                        (-gradientCrustalPotentialU) + (ridgePushCoupling * gradientThermalPotentialU);
                    const double forceW =
                        (-gradientCrustalPotentialW) + (ridgePushCoupling * gradientThermalPotentialW);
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

    constexpr std::uint32_t chunkSize = 1024U;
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

    if (assembleRightHandSide && slabPullCoupling > 0.0) {
        // Conrad & Lithgow-Bertelloni (2002) / Forsyth & Uyeda (1975): slab-bending and upper-mantle resistance are
        // encoded in slabPullTransmissionEfficiency and seaward outer-rise coupling inside
        // addOneSidedTrenchSlabPullForces; pass slabPullCoupling directly without coupling ridge push.
        addOneSidedTrenchSlabPullForces(surfaceGrid, planetRadiusMeters, inputs, slabPullCoupling,
                                        systemOut.rightHandSideNewtons, workQueue);
    }
}

} // namespace derivean::simulation::crustalSurface
