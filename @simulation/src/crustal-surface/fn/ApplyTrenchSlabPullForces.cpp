// Cohesive one-sided trench slab-pull body-force assembly (~405 lines): distributes persistent negative slab buoyancy
// strictly across the subducting plate via a mesh-independent area-weighted implicit spherical Helmholtz flexural
// solve (M + L_flex^2 K) u = F_raw (homogeneous Neumann wall on landward overriding-plate cells, physical flexural
// length L_flex = (4 * D_flex / (rho_m * g))^(1/4) ~ 100 km, deterministic parallel Jacobi-PCG with 1T == NT bitwise
// parity) and exact 3x3 analytical zero-net-global-torque projection.
#include "crustal-surface/fn/ApplyTrenchSlabPullForces.hpp"

#include "matter/fn/MaterialTotals.hpp"
#include "vector/fn/Vector3DoubleOperations.hpp"
#include "work-queue/service/WorkQueue.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <vector>

namespace derivean::simulation::crustalSurface {
namespace {

// Schellart (2004, GRL 31, L07611): ~8-12% of hanging upper-mantle slab negative buoyancy transmits into net
// horizontal plate pull after mantle viscous drag and trench slab-bending resistance.
constexpr double slabPullTransmissionEfficiency = 0.08;
// Turcotte & Schubert (2014, §3.16) oceanic elastic lithosphere parameters for flexural length L_flex ~ 100 km.
constexpr double oceanicLithosphereYoungModulusPascals = 70.0e9;
constexpr double oceanicLithospherePoissonRatio = 0.25;
constexpr double elasticToMechanicalLithosphereThicknessRatio = 0.65;
constexpr double minimumElasticLithosphereThicknessMeters = 25000.0;
constexpr double maximumElasticLithosphereThicknessMeters = 65000.0;
constexpr std::uint32_t maximumHelmholtzConjugateGradientIterations = 128U;
constexpr double helmholtzRelativeResidualTolerance = 1.0e-6;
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

double computeLithosphericFlexuralLengthMeters(double lithosphereThicknessMeters,
                                               double mantleDensityKilogramsPerCubicMeter,
                                               double gravityMetersPerSecondSquared) noexcept {
    const double elasticThicknessMeters =
        std::clamp(elasticToMechanicalLithosphereThicknessRatio * std::max(lithosphereThicknessMeters, 1000.0),
                   minimumElasticLithosphereThicknessMeters, maximumElasticLithosphereThicknessMeters);
    const double flexuralRigidityNewtonMeters =
        (oceanicLithosphereYoungModulusPascals * elasticThicknessMeters * elasticThicknessMeters *
         elasticThicknessMeters) /
        (12.0 * (1.0 - oceanicLithospherePoissonRatio * oceanicLithospherePoissonRatio));
    const double restoringBuoyancyNewtonsPerCubicMeter =
        std::max(mantleDensityKilogramsPerCubicMeter, 1.0) * std::max(gravityMetersPerSecondSquared, 0.1);
    return std::pow((4.0 * flexuralRigidityNewtonMeters) / restoringBuoyancyNewtonsPerCubicMeter, 0.25);
}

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
    const bool hasLithosphereThickness = inputs.lithosphereThicknessMeters.size() == cellCount;
    const bool hasMantleDensity = inputs.upperMantleDensityKilogramsPerCubicMeter.size() == cellCount;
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

    std::vector<double> cellAreasSquareMeters(cellCount, 0.0);
    std::vector<core::Vector3Double> frontForces3D(cellCount, core::Vector3Double{0.0, 0.0, 0.0});
    std::vector<core::Vector3Double> frontPullDirections3D(cellCount, core::Vector3Double{0.0, 0.0, 0.0});
    std::vector<std::uint8_t> isActiveTrenchCell(cellCount, 0U);
    std::vector<double> chunkWeightedFlexuralLengths(chunkCount, 0.0);
    std::vector<double> chunkForceWeights(chunkCount, 0.0);

    // Pass 1: Evaluate raw trench-cell pull vector [N] from persistent slab negative buoyancy and compute a
    // buoyancy-weighted physical flexural length L_flex = (4 * D_flex / (rho_m * g))^(1/4) independent of mesh dx.
    dispatchCellChunks([&](std::size_t chunkIndex) noexcept {
        const std::uint32_t beginCell = static_cast<std::uint32_t>(chunkIndex * slabPullChunkSize);
        const std::uint32_t endCell =
            static_cast<std::uint32_t>(std::min<std::size_t>(beginCell + slabPullChunkSize, cellCount));
        world::CompensatedSum weightedFlexuralSum{};
        world::CompensatedSum weightSum{};
        for (std::uint32_t cellIndex = beginCell; cellIndex < endCell; ++cellIndex) {
            const double cellArea = radiusSquared * surfaceGrid.cellSolidAnglesSteradians[cellIndex];
            cellAreasSquareMeters[cellIndex] = cellArea;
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
            isActiveTrenchCell[cellIndex] = 1U;

            const double localLithosphereThickness =
                hasLithosphereThickness ? inputs.lithosphereThicknessMeters[cellIndex] : 75000.0;
            const double localMantleDensity =
                hasMantleDensity ? inputs.upperMantleDensityKilogramsPerCubicMeter[cellIndex] : 3300.0;
            const double localFlexuralLength =
                computeLithosphericFlexuralLengthMeters(localLithosphereThickness, localMantleDensity, gravity);
            world::accumulate(weightedFlexuralSum, forceMagnitudeNewtons * localFlexuralLength);
            world::accumulate(weightSum, forceMagnitudeNewtons);
        }
        chunkWeightedFlexuralLengths[chunkIndex] = world::combined(weightedFlexuralSum);
        chunkForceWeights[chunkIndex] = world::combined(weightSum);
    });

    world::CompensatedSum totalWeightedFlexural{};
    world::CompensatedSum totalForceWeight{};
    for (std::size_t chunkIndex = 0U; chunkIndex < chunkCount; ++chunkIndex) {
        world::accumulate(totalWeightedFlexural, chunkWeightedFlexuralLengths[chunkIndex]);
        world::accumulate(totalForceWeight, chunkForceWeights[chunkIndex]);
    }
    const double combinedForceWeight = world::combined(totalForceWeight);
    if (!(combinedForceWeight > 0.0)) {
        return;
    }
    const double flexuralLengthMeters = world::combined(totalWeightedFlexural) / combinedForceWeight;
    const double flexuralLengthSquared = flexuralLengthMeters * flexuralLengthMeters;

    // Pass 2a: Identify landward overriding-plate cells immediately behind active trenches so the implicit spherical
    // Helmholtz operator enforces an exact homogeneous Neumann barrier along the trench suture (zero slab-pull leakage
    // onto the overriding plate, and zero mesh-dependent 1-hop dx shift on the subducting plate).
    std::vector<std::uint8_t> isOverridingPlateCell(cellCount, 0U);
    dispatchCellChunks([&](std::size_t chunkIndex) noexcept {
        const std::uint32_t beginCell = static_cast<std::uint32_t>(chunkIndex * slabPullChunkSize);
        const std::uint32_t endCell =
            static_cast<std::uint32_t>(std::min<std::size_t>(beginCell + slabPullChunkSize, cellCount));
        for (std::uint32_t cellIndex = beginCell; cellIndex < endCell; ++cellIndex) {
            if (isActiveTrenchCell[cellIndex] != 0U) {
                continue;
            }
            bool hasLandwardTrenchNeighbor = false;
            bool hasSeawardTrenchNeighbor = false;
            const std::uint8_t neighborCount = surfaceGrid.cellPolygonVertexCounts[cellIndex];
            for (std::uint8_t slot = 0U; slot < neighborCount; ++slot) {
                const std::uint32_t edgeIndex = surfaceGrid.cellIncidentEdgeIndices[cellIndex][slot];
                const auto& edge = surfaceGrid.edges[edgeIndex];
                const std::uint32_t neighborCell =
                    (edge.firstCellIndex == cellIndex) ? edge.secondCellIndex : edge.firstCellIndex;
                if (isActiveTrenchCell[neighborCell] == 0U) {
                    continue;
                }
                const core::Vector3Double& outwardFromNeighbor = (edge.firstCellIndex == neighborCell)
                                                                     ? edge.outwardTangentFromFirst
                                                                     : edge.outwardTangentFromSecond;
                const double landwardAlignment =
                    core::computeDotProduct(outwardFromNeighbor, frontPullDirections3D[neighborCell]);
                if (landwardAlignment > 0.1) {
                    hasLandwardTrenchNeighbor = true;
                } else if (landwardAlignment < 0.0) {
                    hasSeawardTrenchNeighbor = true;
                }
            }
            if (hasLandwardTrenchNeighbor && !hasSeawardTrenchNeighbor) {
                isOverridingPlateCell[cellIndex] = 1U;
            }
        }
    });

    // Pass 2b: Solve the mesh-independent area-weighted implicit spherical Helmholtz flexural equation
    // (M + L_flex^2 * K) u_c = F_raw,c for c in {x, y, z}, where M_ii = A_i, K_ij = -(edgeArc / centerArc) across
    // subducting-plate Voronoi edges (0 across overriding-plate Neumann walls), and final nodal force F_smooth,i =
    // A_i * u_i. Solved via deterministic parallel Jacobi-PCG with canonical chunked compensated reductions (1T == NT).
    std::vector<double> inverseDiagonal(cellCount, 0.0);
    std::vector<double> diagonalEntries(cellCount, 0.0);
    std::vector<std::uint8_t> activeNeighborCounts(cellCount, 0U);
    std::vector<std::array<std::uint32_t, 6>> activeNeighborCells(cellCount);
    std::vector<std::array<double, 6>> activeNeighborWeights(cellCount);
    std::array<std::vector<double>, 3> solutionComponents{
        std::vector<double>(cellCount, 0.0),
        std::vector<double>(cellCount, 0.0),
        std::vector<double>(cellCount, 0.0),
    };
    std::array<std::vector<double>, 3> residualComponents{
        std::vector<double>(cellCount, 0.0),
        std::vector<double>(cellCount, 0.0),
        std::vector<double>(cellCount, 0.0),
    };
    std::array<std::vector<double>, 3> preconditionedResidualComponents{
        std::vector<double>(cellCount, 0.0),
        std::vector<double>(cellCount, 0.0),
        std::vector<double>(cellCount, 0.0),
    };
    std::array<std::vector<double>, 3> searchDirectionComponents{
        std::vector<double>(cellCount, 0.0),
        std::vector<double>(cellCount, 0.0),
        std::vector<double>(cellCount, 0.0),
    };
    std::array<std::vector<double>, 3> matrixTimesDirectionComponents{
        std::vector<double>(cellCount, 0.0),
        std::vector<double>(cellCount, 0.0),
        std::vector<double>(cellCount, 0.0),
    };

    std::vector<std::array<double, 3>> chunkResidualDotPreconditioned(chunkCount, std::array<double, 3>{0.0, 0.0, 0.0});
    std::vector<std::array<double, 3>> chunkResidualNormSquared(chunkCount, std::array<double, 3>{0.0, 0.0, 0.0});
    std::vector<std::array<double, 3>> chunkDirectionMatrixDot(chunkCount, std::array<double, 3>{0.0, 0.0, 0.0});

    dispatchCellChunks([&](std::size_t chunkIndex) noexcept {
        const std::uint32_t beginCell = static_cast<std::uint32_t>(chunkIndex * slabPullChunkSize);
        const std::uint32_t endCell =
            static_cast<std::uint32_t>(std::min<std::size_t>(beginCell + slabPullChunkSize, cellCount));
        std::array<world::CompensatedSum, 3> localRightHandSideNormSquared{};
        std::array<world::CompensatedSum, 3> localRightHandSideDotPreconditioned{};
        for (std::uint32_t cellIndex = beginCell; cellIndex < endCell; ++cellIndex) {
            const double cellArea = std::max(cellAreasSquareMeters[cellIndex], 1.0);
            double couplingSum = 0.0;
            std::uint8_t activeNeighborCount = 0U;
            if (isOverridingPlateCell[cellIndex] == 0U) {
                const std::uint8_t neighborCount =
                    std::min<std::uint8_t>(surfaceGrid.cellPolygonVertexCounts[cellIndex], 6U);
                for (std::uint8_t slot = 0U; slot < neighborCount; ++slot) {
                    const std::uint32_t edgeIndex = surfaceGrid.cellIncidentEdgeIndices[cellIndex][slot];
                    const auto& edge = surfaceGrid.edges[edgeIndex];
                    const std::uint32_t neighborCell =
                        (edge.firstCellIndex == cellIndex) ? edge.secondCellIndex : edge.firstCellIndex;
                    if (isOverridingPlateCell[neighborCell] == 0U) {
                        const double offDiagonalMagnitude =
                            flexuralLengthSquared * (edge.edgeArcRadians / std::max(edge.centerArcRadians, 1.0e-12));
                        activeNeighborCells[cellIndex][activeNeighborCount] = neighborCell;
                        activeNeighborWeights[cellIndex][activeNeighborCount] = offDiagonalMagnitude;
                        ++activeNeighborCount;
                        couplingSum += offDiagonalMagnitude;
                    }
                }
            }
            activeNeighborCounts[cellIndex] = activeNeighborCount;
            const double diagonal = cellArea + couplingSum;
            const double inverseDiagonalEntry = 1.0 / diagonal;
            diagonalEntries[cellIndex] = diagonal;
            inverseDiagonal[cellIndex] = inverseDiagonalEntry;

            const core::Vector3Double rightHandSideForce = (isOverridingPlateCell[cellIndex] == 0U)
                                                               ? frontForces3D[cellIndex]
                                                               : core::Vector3Double{0.0, 0.0, 0.0};
            const std::array<double, 3> rightHandSideValues{
                rightHandSideForce.coordinateX,
                rightHandSideForce.coordinateY,
                rightHandSideForce.coordinateZ,
            };
            for (std::size_t component = 0U; component < 3U; ++component) {
                const double value = rightHandSideValues[component];
                const double preconditionedValue = inverseDiagonalEntry * value;
                residualComponents[component][cellIndex] = value;
                preconditionedResidualComponents[component][cellIndex] = preconditionedValue;
                searchDirectionComponents[component][cellIndex] = preconditionedValue;
                world::accumulate(localRightHandSideNormSquared[component], value * value);
                world::accumulate(localRightHandSideDotPreconditioned[component], value * preconditionedValue);
            }
        }
        for (std::size_t component = 0U; component < 3U; ++component) {
            chunkResidualNormSquared[chunkIndex][component] = world::combined(localRightHandSideNormSquared[component]);
            chunkResidualDotPreconditioned[chunkIndex][component] =
                world::combined(localRightHandSideDotPreconditioned[component]);
        }
    });

    std::array<double, 3> initialRightHandSideNormSquared{0.0, 0.0, 0.0};
    std::array<double, 3> currentResidualDotPreconditioned{0.0, 0.0, 0.0};
    for (std::size_t component = 0U; component < 3U; ++component) {
        world::CompensatedSum normSum{};
        world::CompensatedSum dotSum{};
        for (std::size_t chunkIndex = 0U; chunkIndex < chunkCount; ++chunkIndex) {
            world::accumulate(normSum, chunkResidualNormSquared[chunkIndex][component]);
            world::accumulate(dotSum, chunkResidualDotPreconditioned[chunkIndex][component]);
        }
        initialRightHandSideNormSquared[component] = world::combined(normSum);
        currentResidualDotPreconditioned[component] = world::combined(dotSum);
    }

    const double toleranceSquared = helmholtzRelativeResidualTolerance * helmholtzRelativeResidualTolerance;
    std::array<bool, 3> componentActive{
        initialRightHandSideNormSquared[0] > 0.0,
        initialRightHandSideNormSquared[1] > 0.0,
        initialRightHandSideNormSquared[2] > 0.0,
    };

    for (std::uint32_t iteration = 0U; iteration < maximumHelmholtzConjugateGradientIterations; ++iteration) {
        if (!componentActive[0] && !componentActive[1] && !componentActive[2]) {
            break;
        }
        dispatchCellChunks([&](std::size_t chunkIndex) noexcept {
            const std::uint32_t beginCell = static_cast<std::uint32_t>(chunkIndex * slabPullChunkSize);
            const std::uint32_t endCell =
                static_cast<std::uint32_t>(std::min<std::size_t>(beginCell + slabPullChunkSize, cellCount));
            std::array<world::CompensatedSum, 3> localDirectionDot{};
            for (std::uint32_t cellIndex = beginCell; cellIndex < endCell; ++cellIndex) {
                const double diagonal = diagonalEntries[cellIndex];
                std::array<double, 3> product{
                    componentActive[0] ? (diagonal * searchDirectionComponents[0][cellIndex]) : 0.0,
                    componentActive[1] ? (diagonal * searchDirectionComponents[1][cellIndex]) : 0.0,
                    componentActive[2] ? (diagonal * searchDirectionComponents[2][cellIndex]) : 0.0,
                };
                const std::uint8_t activeCount = activeNeighborCounts[cellIndex];
                if (activeCount > 0U) {
                    const auto& neighbors = activeNeighborCells[cellIndex];
                    const auto& weights = activeNeighborWeights[cellIndex];
                    for (std::uint8_t slot = 0U; slot < activeCount; ++slot) {
                        const std::uint32_t neighborCell = neighbors[slot];
                        const double offDiagonalMagnitude = weights[slot];
                        if (componentActive[0]) {
                            product[0] -= offDiagonalMagnitude * searchDirectionComponents[0][neighborCell];
                        }
                        if (componentActive[1]) {
                            product[1] -= offDiagonalMagnitude * searchDirectionComponents[1][neighborCell];
                        }
                        if (componentActive[2]) {
                            product[2] -= offDiagonalMagnitude * searchDirectionComponents[2][neighborCell];
                        }
                    }
                }
                for (std::size_t component = 0U; component < 3U; ++component) {
                    if (componentActive[component]) {
                        matrixTimesDirectionComponents[component][cellIndex] = product[component];
                        world::accumulate(localDirectionDot[component],
                                          searchDirectionComponents[component][cellIndex] * product[component]);
                    }
                }
            }
            for (std::size_t component = 0U; component < 3U; ++component) {
                chunkDirectionMatrixDot[chunkIndex][component] = world::combined(localDirectionDot[component]);
            }
        });

        std::array<double, 3> stepLengthAlpha{0.0, 0.0, 0.0};
        for (std::size_t component = 0U; component < 3U; ++component) {
            if (!componentActive[component]) {
                continue;
            }
            world::CompensatedSum directionDotSum{};
            for (std::size_t chunkIndex = 0U; chunkIndex < chunkCount; ++chunkIndex) {
                world::accumulate(directionDotSum, chunkDirectionMatrixDot[chunkIndex][component]);
            }
            const double directionDot = world::combined(directionDotSum);
            if (!(directionDot > 1.0e-300)) {
                componentActive[component] = false;
                continue;
            }
            stepLengthAlpha[component] = currentResidualDotPreconditioned[component] / directionDot;
        }

        dispatchCellChunks([&](std::size_t chunkIndex) noexcept {
            const std::uint32_t beginCell = static_cast<std::uint32_t>(chunkIndex * slabPullChunkSize);
            const std::uint32_t endCell =
                static_cast<std::uint32_t>(std::min<std::size_t>(beginCell + slabPullChunkSize, cellCount));
            std::array<world::CompensatedSum, 3> localNormSquared{};
            std::array<world::CompensatedSum, 3> localDotPreconditioned{};
            for (std::uint32_t cellIndex = beginCell; cellIndex < endCell; ++cellIndex) {
                const double inverseDiagonalEntry = inverseDiagonal[cellIndex];
                for (std::size_t component = 0U; component < 3U; ++component) {
                    if (!componentActive[component]) {
                        continue;
                    }
                    const double alpha = stepLengthAlpha[component];
                    solutionComponents[component][cellIndex] += alpha * searchDirectionComponents[component][cellIndex];
                    const double updatedResidual = residualComponents[component][cellIndex] -
                                                   alpha * matrixTimesDirectionComponents[component][cellIndex];
                    const double updatedPreconditioned = inverseDiagonalEntry * updatedResidual;
                    residualComponents[component][cellIndex] = updatedResidual;
                    preconditionedResidualComponents[component][cellIndex] = updatedPreconditioned;
                    world::accumulate(localNormSquared[component], updatedResidual * updatedResidual);
                    world::accumulate(localDotPreconditioned[component], updatedResidual * updatedPreconditioned);
                }
            }
            for (std::size_t component = 0U; component < 3U; ++component) {
                chunkResidualNormSquared[chunkIndex][component] = world::combined(localNormSquared[component]);
                chunkResidualDotPreconditioned[chunkIndex][component] =
                    world::combined(localDotPreconditioned[component]);
            }
        });

        std::array<double, 3> directionScaleBeta{0.0, 0.0, 0.0};
        for (std::size_t component = 0U; component < 3U; ++component) {
            if (!componentActive[component]) {
                continue;
            }
            world::CompensatedSum normSum{};
            world::CompensatedSum dotSum{};
            for (std::size_t chunkIndex = 0U; chunkIndex < chunkCount; ++chunkIndex) {
                world::accumulate(normSum, chunkResidualNormSquared[chunkIndex][component]);
                world::accumulate(dotSum, chunkResidualDotPreconditioned[chunkIndex][component]);
            }
            const double nextNormSquared = world::combined(normSum);
            const double nextDotPreconditioned = world::combined(dotSum);
            if (nextNormSquared <= toleranceSquared * initialRightHandSideNormSquared[component] ||
                !(currentResidualDotPreconditioned[component] > 1.0e-300)) {
                componentActive[component] = false;
                continue;
            }
            directionScaleBeta[component] = nextDotPreconditioned / currentResidualDotPreconditioned[component];
            currentResidualDotPreconditioned[component] = nextDotPreconditioned;
        }

        if (!componentActive[0] && !componentActive[1] && !componentActive[2]) {
            break;
        }
        dispatchCellChunks([&](std::size_t chunkIndex) noexcept {
            const std::uint32_t beginCell = static_cast<std::uint32_t>(chunkIndex * slabPullChunkSize);
            const std::uint32_t endCell =
                static_cast<std::uint32_t>(std::min<std::size_t>(beginCell + slabPullChunkSize, cellCount));
            for (std::uint32_t cellIndex = beginCell; cellIndex < endCell; ++cellIndex) {
                for (std::size_t component = 0U; component < 3U; ++component) {
                    if (componentActive[component]) {
                        searchDirectionComponents[component][cellIndex] =
                            preconditionedResidualComponents[component][cellIndex] +
                            directionScaleBeta[component] * searchDirectionComponents[component][cellIndex];
                    }
                }
            }
        });
    }

    // Pass 3: Reconstruct nodal tangent slab-pull forces F_smooth,i = A_i * u_i [N] and compute deterministic torque
    // and spherical inertia sums for exact global zero-net-torque subtraction.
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
            const double cellArea = cellAreasSquareMeters[cellIndex];
            const core::Vector3Double nodalForce3D =
                (isOverridingPlateCell[cellIndex] == 0U)
                    ? core::Vector3Double{
                          cellArea * solutionComponents[0][cellIndex],
                          cellArea * solutionComponents[1][cellIndex],
                          cellArea * solutionComponents[2][cellIndex],
                      }
                    : core::Vector3Double{0.0, 0.0, 0.0};
            const core::Vector3Double tangentForce = core::projectOntoTangentPlane(nodalForce3D, selfNormal);
            gatheredForces3D[cellIndex] = tangentForce;

            const core::Vector3Double position = core::scaleVector(selfNormal, planetRadiusMeters);
            const core::Vector3Double cellTorque = core::computeCrossProduct(position, tangentForce);
            world::accumulate(torqueX, cellTorque.coordinateX);
            world::accumulate(torqueY, cellTorque.coordinateY);
            world::accumulate(torqueZ, cellTorque.coordinateZ);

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

    // Pass 4: Subtract exact uniform rigid-rotation reaction stress so global net slab-pull torque == 0.
    dispatchCellChunks([&](std::size_t chunkIndex) noexcept {
        const std::uint32_t beginCell = static_cast<std::uint32_t>(chunkIndex * slabPullChunkSize);
        const std::uint32_t endCell =
            static_cast<std::uint32_t>(std::min<std::size_t>(beginCell + slabPullChunkSize, cellCount));
        for (std::uint32_t cellIndex = beginCell; cellIndex < endCell; ++cellIndex) {
            const double cellArea = cellAreasSquareMeters[cellIndex];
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
