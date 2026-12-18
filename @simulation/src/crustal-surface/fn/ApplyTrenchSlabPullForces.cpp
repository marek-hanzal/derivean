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
    std::vector<double> cellFlexuralLengthSquaredMeters(cellCount, 0.0);
    std::vector<double> frontForceMagnitudesNewtons(cellCount, 0.0);
    std::vector<core::Vector3Double> frontForces3D(cellCount, core::Vector3Double{0.0, 0.0, 0.0});
    std::vector<core::Vector3Double> frontPullDirections3D(cellCount, core::Vector3Double{0.0, 0.0, 0.0});
    std::vector<double> chunkForceWeights(chunkCount, 0.0);

    // Pass 1: Evaluate raw trench-cell pull vector [N] and strictly LOCAL per-cell flexural length squared L_i^2 =
    // (4 * D_flex,i / (rho_m,i * g_i))^(1/2) so remote lithospheric changes on the antipode never alter local
    // flexural reach (Astra S2).
    dispatchCellChunks([&](std::size_t chunkIndex) noexcept {
        const std::uint32_t beginCell = static_cast<std::uint32_t>(chunkIndex * slabPullChunkSize);
        const std::uint32_t endCell =
            static_cast<std::uint32_t>(std::min<std::size_t>(beginCell + slabPullChunkSize, cellCount));
        world::CompensatedSum weightSum{};
        for (std::uint32_t cellIndex = beginCell; cellIndex < endCell; ++cellIndex) {
            const double cellArea = radiusSquared * surfaceGrid.cellSolidAnglesSteradians[cellIndex];
            cellAreasSquareMeters[cellIndex] = cellArea;
            const double gravity = std::max(inputs.surfaceGravityMetersPerSecondSquared[cellIndex], 0.0);
            const double localLithosphereThickness =
                hasLithosphereThickness ? inputs.lithosphereThicknessMeters[cellIndex] : 75000.0;
            const double localMantleDensity =
                hasMantleDensity ? inputs.upperMantleDensityKilogramsPerCubicMeter[cellIndex] : 3300.0;
            const double localFlexuralLength =
                computeLithosphericFlexuralLengthMeters(localLithosphereThickness, localMantleDensity, gravity);
            cellFlexuralLengthSquaredMeters[cellIndex] = localFlexuralLength * localFlexuralLength;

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
            frontForceMagnitudesNewtons[cellIndex] = forceMagnitudeNewtons;
            frontPullDirections3D[cellIndex] = unitPullDirection;
            frontForces3D[cellIndex] = core::scaleVector(unitPullDirection, forceMagnitudeNewtons);
            world::accumulate(weightSum, forceMagnitudeNewtons);
        }
        chunkForceWeights[chunkIndex] = world::combined(weightSum);
    });

    world::CompensatedSum totalForceWeight{};
    for (std::size_t chunkIndex = 0U; chunkIndex < chunkCount; ++chunkIndex) {
        world::accumulate(totalForceWeight, chunkForceWeights[chunkIndex]);
    }
    if (!(world::combined(totalForceWeight) > 0.0)) {
        return;
    }

    const auto smoothRamp = [](double lowerEdge, double upperEdge, double value) noexcept {
        const double fraction = std::clamp((value - lowerEdge) / (upperEdge - lowerEdge), 0.0, 1.0);
        return fraction * fraction * (3.0 - 2.0 * fraction);
    };

    // Pass 2a: Compute continuous force-weighted overriding-plate suture barrier [0, 1] per cell (Astra S1).
    // Replaces the binary isActiveTrenchCell / 0.1-dot cell mask so an infinitesimal residual slab pull on an
    // overriding neighbor cannot flip the suture from sealed (0%) to wide open (100%) and leak main-trench force.
    std::vector<double> cellOverridingBarrier(cellCount, 0.0);
    dispatchCellChunks([&](std::size_t chunkIndex) noexcept {
        const std::uint32_t beginCell = static_cast<std::uint32_t>(chunkIndex * slabPullChunkSize);
        const std::uint32_t endCell =
            static_cast<std::uint32_t>(std::min<std::size_t>(beginCell + slabPullChunkSize, cellCount));
        for (std::uint32_t cellIndex = beginCell; cellIndex < endCell; ++cellIndex) {
            double landwardForceSum = 0.0;
            double seawardForceSum = 0.0;
            double maximumLandwardWeight = 0.0;
            const std::uint8_t neighborCount =
                std::min<std::uint8_t>(surfaceGrid.cellPolygonVertexCounts[cellIndex], 6U);
            for (std::uint8_t slot = 0U; slot < neighborCount; ++slot) {
                const std::uint32_t edgeIndex = surfaceGrid.cellIncidentEdgeIndices[cellIndex][slot];
                const auto& edge = surfaceGrid.edges[edgeIndex];
                const std::uint32_t neighborCell =
                    (edge.firstCellIndex == cellIndex) ? edge.secondCellIndex : edge.firstCellIndex;
                const double neighborForce = frontForceMagnitudesNewtons[neighborCell];
                if (!(neighborForce > 0.0)) {
                    continue;
                }
                const core::Vector3Double& outwardFromNeighbor = (edge.firstCellIndex == neighborCell)
                                                                     ? edge.outwardTangentFromFirst
                                                                     : edge.outwardTangentFromSecond;
                const double alignment =
                    core::computeDotProduct(outwardFromNeighbor, frontPullDirections3D[neighborCell]);
                const double landwardWeight = smoothRamp(0.10, 0.35, alignment);
                const double seawardWeight = smoothRamp(0.0, 0.25, -alignment);
                landwardForceSum += neighborForce * landwardWeight;
                seawardForceSum += neighborForce * seawardWeight;
                maximumLandwardWeight = std::max(maximumLandwardWeight, landwardWeight);
            }
            if (!(landwardForceSum > 0.0)) {
                continue;
            }
            const double selfForce = frontForceMagnitudesNewtons[cellIndex];
            const double overridingDominance =
                landwardForceSum / std::max(landwardForceSum + seawardForceSum + selfForce, 1.0e-30);
            cellOverridingBarrier[cellIndex] = maximumLandwardWeight * smoothRamp(0.55, 0.90, overridingDominance);
        }
    });

    const auto computeDirectionalEdgeBlock = [&](std::uint32_t sourceCell, std::uint32_t targetCell,
                                                 const core::Vector3Double& outwardFromSource) noexcept -> double {
        const double sourceForce = frontForceMagnitudesNewtons[sourceCell];
        if (!(sourceForce > 0.0)) {
            return 0.0;
        }
        const double landwardWeight =
            smoothRamp(0.10, 0.35, core::computeDotProduct(outwardFromSource, frontPullDirections3D[sourceCell]));
        if (!(landwardWeight > 0.0)) {
            return 0.0;
        }
        const double targetForce = frontForceMagnitudesNewtons[targetCell];
        const double coAlignedTargetForce =
            targetForce > 0.0
                ? (targetForce * std::max(0.0, core::computeDotProduct(frontPullDirections3D[targetCell],
                                                                       frontPullDirections3D[sourceCell])))
                : 0.0;
        const double samePlateFactor = smoothRamp(0.25, 0.75, std::clamp(coAlignedTargetForce / sourceForce, 0.0, 1.0));
        return landwardWeight * (1.0 - samePlateFactor);
    };

    // Pass 2b: Solve the strictly local, symmetric positive-definite area-weighted implicit spherical Helmholtz
    // flexural equation (M + K(L, T)) u_c = F_raw,c for c in {x, y, z}, where M_ii = A_i,
    // K_ij = -T_ij * 0.5*(L_i^2 + L_j^2) * (edgeArc / centerArc) with symmetric edge transmittance T_ij = T_ji in [0,1]
    // enforcing one-sided trench sutures without binary masks or global flexural averaging (Astra S1 + S2).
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
            const double selfBarrier = cellOverridingBarrier[cellIndex];
            const double selfFlexuralSquared = cellFlexuralLengthSquaredMeters[cellIndex];
            double couplingSum = 0.0;
            std::uint8_t activeNeighborCount = 0U;
            if (selfBarrier < 1.0 - 1.0e-12) {
                const std::uint8_t neighborCount =
                    std::min<std::uint8_t>(surfaceGrid.cellPolygonVertexCounts[cellIndex], 6U);
                for (std::uint8_t slot = 0U; slot < neighborCount; ++slot) {
                    const std::uint32_t edgeIndex = surfaceGrid.cellIncidentEdgeIndices[cellIndex][slot];
                    const auto& edge = surfaceGrid.edges[edgeIndex];
                    const bool cellIsFirst = (edge.firstCellIndex == cellIndex);
                    const std::uint32_t neighborCell = cellIsFirst ? edge.secondCellIndex : edge.firstCellIndex;
                    const double neighborBarrier = cellOverridingBarrier[neighborCell];
                    const double cellBarrierTransmittance = 1.0 - std::max(selfBarrier, neighborBarrier);
                    if (!(cellBarrierTransmittance > 1.0e-12)) {
                        continue;
                    }
                    const core::Vector3Double& outwardFromCell =
                        cellIsFirst ? edge.outwardTangentFromFirst : edge.outwardTangentFromSecond;
                    const core::Vector3Double& outwardFromNeighbor =
                        cellIsFirst ? edge.outwardTangentFromSecond : edge.outwardTangentFromFirst;
                    const double edgeBlock =
                        std::max(computeDirectionalEdgeBlock(cellIndex, neighborCell, outwardFromCell),
                                 computeDirectionalEdgeBlock(neighborCell, cellIndex, outwardFromNeighbor));
                    const double edgeTransmittance = cellBarrierTransmittance * (1.0 - edgeBlock);
                    if (!(edgeTransmittance > 1.0e-12)) {
                        continue;
                    }
                    const double edgeFlexuralLengthSquared =
                        0.5 * (selfFlexuralSquared + cellFlexuralLengthSquaredMeters[neighborCell]);
                    const double offDiagonalMagnitude =
                        edgeTransmittance * edgeFlexuralLengthSquared *
                        (edge.edgeArcRadians / std::max(edge.centerArcRadians, 1.0e-12));
                    activeNeighborCells[cellIndex][activeNeighborCount] = neighborCell;
                    activeNeighborWeights[cellIndex][activeNeighborCount] = offDiagonalMagnitude;
                    ++activeNeighborCount;
                    couplingSum += offDiagonalMagnitude;
                }
            }
            activeNeighborCounts[cellIndex] = activeNeighborCount;
            const double diagonal = cellArea + couplingSum;
            const double inverseDiagonalEntry = 1.0 / diagonal;
            diagonalEntries[cellIndex] = diagonal;
            inverseDiagonal[cellIndex] = inverseDiagonalEntry;

            const core::Vector3Double rightHandSideForce = frontForces3D[cellIndex];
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
            const core::Vector3Double nodalForce3D{
                cellArea * solutionComponents[0][cellIndex],
                cellArea * solutionComponents[1][cellIndex],
                cellArea * solutionComponents[2][cellIndex],
            };
            const core::Vector3Double tangentForce = core::projectOntoTangentPlane(nodalForce3D, selfNormal);
            gatheredForces3D[cellIndex] = tangentForce;

            const core::Vector3Double position = core::scaleVector(selfNormal, planetRadiusMeters);
            const core::Vector3Double cellTorque = core::computeCrossProduct(position, tangentForce);
            world::accumulate(torqueX, cellTorque.coordinateX);
            world::accumulate(torqueY, cellTorque.coordinateY);
            world::accumulate(torqueZ, cellTorque.coordinateZ);

            // Weight counter-torque reaction strictly by non-overriding suture openness (1 - cellOverridingBarrier)
            // so sealed overriding-plate trench-suture cells stay impermeable even after exact global zero-torque
            // balancing (Astra S1).
            const double reactionWeight = std::clamp(1.0 - cellOverridingBarrier[cellIndex], 0.0, 1.0);
            if (!(reactionWeight > 0.0)) {
                continue;
            }
            const double weightedAreaRadiusSquared = reactionWeight * cellArea * radiusSquared;
            const double normalX = selfNormal.coordinateX;
            const double normalY = selfNormal.coordinateY;
            const double normalZ = selfNormal.coordinateZ;
            world::accumulate(inertiaSums[0], weightedAreaRadiusSquared * (1.0 - normalX * normalX));
            world::accumulate(inertiaSums[1], -weightedAreaRadiusSquared * (normalX * normalY));
            world::accumulate(inertiaSums[2], -weightedAreaRadiusSquared * (normalX * normalZ));
            world::accumulate(inertiaSums[3], weightedAreaRadiusSquared * (1.0 - normalY * normalY));
            world::accumulate(inertiaSums[4], -weightedAreaRadiusSquared * (normalY * normalZ));
            world::accumulate(inertiaSums[5], weightedAreaRadiusSquared * (1.0 - normalZ * normalZ));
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

    // Pass 4: Subtract exact suture-respecting rigid-rotation reaction stress so global net slab-pull torque == 0
    // while keeping sealed overriding-plate trench-suture cells completely isolated from trench pull.
    dispatchCellChunks([&](std::size_t chunkIndex) noexcept {
        const std::uint32_t beginCell = static_cast<std::uint32_t>(chunkIndex * slabPullChunkSize);
        const std::uint32_t endCell =
            static_cast<std::uint32_t>(std::min<std::size_t>(beginCell + slabPullChunkSize, cellCount));
        for (std::uint32_t cellIndex = beginCell; cellIndex < endCell; ++cellIndex) {
            const double reactionWeight = std::clamp(1.0 - cellOverridingBarrier[cellIndex], 0.0, 1.0);
            const double weightedArea = reactionWeight * cellAreasSquareMeters[cellIndex];
            const core::Vector3Double position =
                core::scaleVector(surfaceGrid.cellDirections[cellIndex], planetRadiusMeters);
            const core::Vector3Double reactionForce =
                core::scaleVector(core::computeCrossProduct(reactionAngularScale, position), weightedArea);
            const core::Vector3Double balancedForce = core::subtractVectors(gatheredForces3D[cellIndex], reactionForce);
            rightHandSideNewtonsInOut[2U * cellIndex] +=
                core::computeDotProduct(balancedForce, surfaceGrid.cellEastTangents[cellIndex]);
            rightHandSideNewtonsInOut[2U * cellIndex + 1U] +=
                core::computeDotProduct(balancedForce, surfaceGrid.cellNorthTangents[cellIndex]);
        }
    });
}

} // namespace derivean::simulation::crustalSurface
