// Cohesive cached spherical Voronoi grid hierarchy & mantle-to-surface transfer builder (~535 lines): constructs
// immutable multilevel grids, parallel-transport rotations, child CSRs, C0 barycentric hat supports, and Newton-CG
// accelerated Sinkhorn (1964) area-preserving doubly-stochastic L_mantle <-> L_surface weights once per level pair.
#include "spherical-multigrid/fn/AcquireSphericalGridHierarchy.hpp"

#include "matter/fn/MaterialTotals.hpp"
#include "vector/fn/Vector3DoubleOperations.hpp"
#include "voronoi-sphere/constant/PlanetaryGridResolution.hpp"
#include "voronoi-sphere/fn/BuildVoronoiSphereGrid.hpp"
#include "voronoi-sphere/location/fn/LocateDelaunayCell.hpp"

#include <algorithm>
#include <cmath>
#include <mutex>
#include <unordered_map>

namespace derivean::simulation::sphericalMultigrid {
namespace {

[[nodiscard]] core::Vector3Double parallelTransportVector(const core::Vector3Double& tangentVector,
                                                          const core::Vector3Double& sourceNormalUnit,
                                                          const core::Vector3Double& targetNormalUnit) noexcept {
    // Rodrigues minimal geodesic rotation mapping sourceNormalUnit onto targetNormalUnit (exact orthogonal transport).
    const double cosineAngle = std::clamp(core::computeDotProduct(sourceNormalUnit, targetNormalUnit), -1.0, 1.0);
    const double onePlusCosine = 1.0 + cosineAngle;
    if (onePlusCosine <= 1.0e-12) {
        return core::scaleVector(tangentVector, -1.0);
    }
    const core::Vector3Double normalSum = core::addVectors(sourceNormalUnit, targetNormalUnit);
    const double projection = core::computeDotProduct(tangentVector, targetNormalUnit);
    return core::subtractVectors(tangentVector, core::scaleVector(normalSum, projection / onePlusCosine));
}

struct HierarchyCacheStorage {
    std::mutex cacheMutex;
    std::unordered_map<std::uint32_t, std::shared_ptr<const SphericalGridHierarchy>> hierarchies;
    std::unordered_map<std::uint64_t, std::shared_ptr<const MantleToSurfaceGridMapping>> mappings;
};

HierarchyCacheStorage& getHierarchyCacheStorage() {
    static HierarchyCacheStorage storage{};
    return storage;
}

} // namespace

std::array<double, 4> computeParallelTransportRotation2x2(const core::Vector3Double& sourceNormalUnit,
                                                          const core::Vector3Double& sourceEastUnit,
                                                          const core::Vector3Double& sourceNorthUnit,
                                                          const core::Vector3Double& targetNormalUnit,
                                                          const core::Vector3Double& targetEastUnit,
                                                          const core::Vector3Double& targetNorthUnit) noexcept {
    const core::Vector3Double transportedEast =
        parallelTransportVector(sourceEastUnit, sourceNormalUnit, targetNormalUnit);
    const core::Vector3Double transportedNorth =
        parallelTransportVector(sourceNorthUnit, sourceNormalUnit, targetNormalUnit);
    const double entry00 = core::computeDotProduct(targetEastUnit, transportedEast);
    const double entry01 = core::computeDotProduct(targetEastUnit, transportedNorth);
    const double entry10 = core::computeDotProduct(targetNorthUnit, transportedEast);
    const double entry11 = core::computeDotProduct(targetNorthUnit, transportedNorth);
    // Exact polar orthonormalization to remove floating-point drift at machine epsilon.
    const double cosineAverage = 0.5 * (entry00 + entry11);
    const double sineAverage = 0.5 * (entry10 - entry01);
    const double norm = std::hypot(cosineAverage, sineAverage);
    if (!(norm > 0.0)) {
        return {1.0, 0.0, 0.0, 1.0};
    }
    const double cosine = cosineAverage / norm;
    const double sine = sineAverage / norm;
    return {cosine, -sine, sine, cosine};
}

std::shared_ptr<const SphericalGridHierarchy> acquireSphericalGridHierarchy(std::uint32_t finestSubdivisionLevel) {
    const std::uint32_t clampedLevel =
        std::clamp(finestSubdivisionLevel, world::voronoiSphere::minimumPlanetarySubdivisionLevel,
                   world::voronoiSphere::maximumPlanetarySubdivisionLevel);
    {
        auto& storage = getHierarchyCacheStorage();
        std::scoped_lock lock(storage.cacheMutex);
        if (const auto iterator = storage.hierarchies.find(clampedLevel); iterator != storage.hierarchies.end()) {
            return iterator->second;
        }
    }

    auto hierarchy = std::make_shared<SphericalGridHierarchy>();
    hierarchy->finestSubdivisionLevel = clampedLevel;
    hierarchy->gridsByLevel.reserve(clampedLevel);
    for (std::uint32_t level = 1U; level <= clampedLevel; ++level) {
        auto grid = world::voronoiSphere::acquireSharedVoronoiSphereGridForSubdivisionLevel(level, 1.0);
        if (!grid) {
            return nullptr;
        }
        hierarchy->gridsByLevel.push_back(std::move(grid));
    }

    if (clampedLevel >= 2U) {
        hierarchy->transfersToCoarser.resize(static_cast<std::size_t>(clampedLevel) - 1U);
        for (std::uint32_t levelIndex = 1U; levelIndex < clampedLevel; ++levelIndex) {
            const auto& coarseGrid = *hierarchy->gridsByLevel[levelIndex - 1U];
            const auto& fineGrid = *hierarchy->gridsByLevel[levelIndex];
            auto& transfer = hierarchy->transfersToCoarser[levelIndex - 1U];
            transfer.coarseCellCount = coarseGrid.totalCellCount;
            transfer.fineCellCount = fineGrid.totalCellCount;
            transfer.parentCoarseCellByFineCell.resize(fineGrid.totalCellCount, 0U);
            transfer.barycentricCoarseCells.resize(fineGrid.totalCellCount);
            transfer.barycentricWeights.resize(fineGrid.totalCellCount);
            transfer.coarseToFineTangentRotations.resize(fineGrid.totalCellCount);
            transfer.coarseToFineTangentRotationsFloat.resize(fineGrid.totalCellCount);

            std::vector<std::uint32_t> childCounts(coarseGrid.totalCellCount, 0U);
            std::uint32_t hintTriangle = 0U;
            for (std::uint32_t fineCell = 0U; fineCell < fineGrid.totalCellCount; ++fineCell) {
                const auto& fineDirection = fineGrid.cellDirections[fineCell];
                const auto location =
                    world::voronoiSphere::locateDelaunayBarycentricWithHint(coarseGrid, fineDirection, hintTriangle);
                const std::uint32_t coarseCell = location.nearestCellIndex;
                transfer.parentCoarseCellByFineCell[fineCell] = coarseCell;
                ++childCounts[coarseCell];
                transfer.barycentricCoarseCells[fineCell] = location.vertexCellIndices;
                transfer.barycentricWeights[fineCell] = location.barycentricWeights;
                const auto rotation = computeParallelTransportRotation2x2(
                    coarseGrid.cellDirections[coarseCell], coarseGrid.cellEastTangents[coarseCell],
                    coarseGrid.cellNorthTangents[coarseCell], fineDirection, fineGrid.cellEastTangents[fineCell],
                    fineGrid.cellNorthTangents[fineCell]);
                transfer.coarseToFineTangentRotations[fineCell] = rotation;
                transfer.coarseToFineTangentRotationsFloat[fineCell] = {
                    static_cast<float>(rotation[0]),
                    static_cast<float>(rotation[1]),
                    static_cast<float>(rotation[2]),
                    static_cast<float>(rotation[3]),
                };
            }
            transfer.fineChildrenOffsetsByCoarseCell.assign(static_cast<std::size_t>(coarseGrid.totalCellCount) + 1U,
                                                            0U);
            for (std::uint32_t coarseCell = 0U; coarseCell < coarseGrid.totalCellCount; ++coarseCell) {
                transfer.fineChildrenOffsetsByCoarseCell[static_cast<std::size_t>(coarseCell) + 1U] =
                    transfer.fineChildrenOffsetsByCoarseCell[coarseCell] + childCounts[coarseCell];
            }
            transfer.fineChildrenByCoarseCell.resize(fineGrid.totalCellCount, 0U);
            std::vector<std::uint32_t> writeCursors = transfer.fineChildrenOffsetsByCoarseCell;
            for (std::uint32_t fineCell = 0U; fineCell < fineGrid.totalCellCount; ++fineCell) {
                const std::uint32_t parentCell = transfer.parentCoarseCellByFineCell[fineCell];
                transfer.fineChildrenByCoarseCell[writeCursors[parentCell]++] = fineCell;
            }
        }
    }

    std::shared_ptr<const SphericalGridHierarchy> immutableHierarchy = std::move(hierarchy);
    auto& storage = getHierarchyCacheStorage();
    std::scoped_lock lock(storage.cacheMutex);
    const auto [iterator, inserted] = storage.hierarchies.emplace(clampedLevel, immutableHierarchy);
    return iterator->second;
}

std::shared_ptr<const MantleToSurfaceGridMapping> acquireMantleToSurfaceGridMapping(
    std::uint32_t mantleSubdivisionLevel, std::uint32_t surfaceSubdivisionLevel) {
    const std::uint32_t clampedMantle =
        std::clamp(mantleSubdivisionLevel, world::voronoiSphere::minimumPlanetarySubdivisionLevel,
                   world::voronoiSphere::maximumPlanetarySubdivisionLevel);
    const std::uint32_t clampedSurface =
        std::clamp(surfaceSubdivisionLevel, clampedMantle, world::voronoiSphere::maximumPlanetarySubdivisionLevel);
    const std::uint64_t cacheKey = (static_cast<std::uint64_t>(clampedMantle) << 32U) | clampedSurface;
    {
        auto& storage = getHierarchyCacheStorage();
        std::scoped_lock lock(storage.cacheMutex);
        if (const auto iterator = storage.mappings.find(cacheKey); iterator != storage.mappings.end()) {
            return iterator->second;
        }
    }

    auto mantleGrid = world::voronoiSphere::acquireSharedVoronoiSphereGridForSubdivisionLevel(clampedMantle, 1.0);
    auto surfaceGrid = world::voronoiSphere::acquireSharedVoronoiSphereGridForSubdivisionLevel(clampedSurface, 1.0);
    if (!mantleGrid || !surfaceGrid) {
        return nullptr;
    }

    auto mapping = std::make_shared<MantleToSurfaceGridMapping>();
    mapping->mantleSubdivisionLevel = clampedMantle;
    mapping->surfaceSubdivisionLevel = clampedSurface;
    mapping->mantleColumnCount = mantleGrid->totalCellCount;
    mapping->surfaceCellCount = surfaceGrid->totalCellCount;
    mapping->parentMantleColumnBySurfaceCell.resize(surfaceGrid->totalCellCount, 0U);
    mapping->barycentricMantleColumns.resize(surfaceGrid->totalCellCount);
    mapping->barycentricMantleWeights.resize(surfaceGrid->totalCellCount);

    std::vector<std::uint32_t> childCounts(mantleGrid->totalCellCount, 0U);
    std::uint32_t hintTriangle = 0U;
    for (std::uint32_t surfaceCell = 0U; surfaceCell < surfaceGrid->totalCellCount; ++surfaceCell) {
        const auto location = world::voronoiSphere::locateDelaunayBarycentricWithHint(
            *mantleGrid, surfaceGrid->cellDirections[surfaceCell], hintTriangle);
        mapping->parentMantleColumnBySurfaceCell[surfaceCell] = location.nearestCellIndex;
        mapping->barycentricMantleColumns[surfaceCell] = location.vertexCellIndices;
        std::array<double, 3> cleanedWeights = location.barycentricWeights;
        double cleanedWeightSum = 0.0;
        for (double& cornerWeight : cleanedWeights) {
            if (!(cornerWeight > 1.0e-14)) {
                cornerWeight = 0.0;
            } else {
                cleanedWeightSum += cornerWeight;
            }
        }
        if (cleanedWeightSum > 0.0) {
            const double inverseCleanedWeightSum = 1.0 / cleanedWeightSum;
            for (double& cornerWeight : cleanedWeights) {
                cornerWeight *= inverseCleanedWeightSum;
            }
        }
        mapping->barycentricMantleWeights[surfaceCell] = cleanedWeights;
        ++childCounts[location.nearestCellIndex];
    }

    mapping->surfaceChildrenOffsetsByMantleColumn.assign(static_cast<std::size_t>(mantleGrid->totalCellCount) + 1U, 0U);
    for (std::uint32_t column = 0U; column < mantleGrid->totalCellCount; ++column) {
        mapping->surfaceChildrenOffsetsByMantleColumn[static_cast<std::size_t>(column) + 1U] =
            mapping->surfaceChildrenOffsetsByMantleColumn[column] + childCounts[column];
    }
    mapping->surfaceChildrenByMantleColumn.resize(surfaceGrid->totalCellCount, 0U);
    std::vector<std::uint32_t> writeCursors = mapping->surfaceChildrenOffsetsByMantleColumn;
    for (std::uint32_t surfaceCell = 0U; surfaceCell < surfaceGrid->totalCellCount; ++surfaceCell) {
        const std::uint32_t parentColumn = mapping->parentMantleColumnBySurfaceCell[surfaceCell];
        mapping->surfaceChildrenByMantleColumn[writeCursors[parentColumn]++] = surfaceCell;
    }

    // Build canonical transposed barycentric hat CSR (ascending surfaceCell per mantle column) and exact compensated
    // solid-angle normalization weights for C0-smooth conservative mantle -> surface volume deposition.
    std::vector<std::uint32_t> supportCounts(mantleGrid->totalCellCount, 0U);
    std::vector<world::CompensatedSum> hatSolidAngleSums(mantleGrid->totalCellCount);
    for (std::uint32_t surfaceCell = 0U; surfaceCell < surfaceGrid->totalCellCount; ++surfaceCell) {
        const auto& stencilColumns = mapping->barycentricMantleColumns[surfaceCell];
        const auto& stencilWeights = mapping->barycentricMantleWeights[surfaceCell];
        const double cellSolidAngle = surfaceGrid->cellSolidAnglesSteradians[surfaceCell];
        for (std::size_t corner = 0U; corner < 3U; ++corner) {
            const double weight = stencilWeights[corner];
            if (!(weight > 0.0)) {
                continue;
            }
            const std::uint32_t column = stencilColumns[corner];
            bool duplicateCorner = false;
            for (std::size_t previous = 0U; previous < corner; ++previous) {
                if (stencilWeights[previous] > 0.0 && stencilColumns[previous] == column) {
                    duplicateCorner = true;
                    break;
                }
            }
            if (!duplicateCorner) {
                ++supportCounts[column];
            }
            world::accumulate(hatSolidAngleSums[column], weight * cellSolidAngle);
        }
    }
    mapping->barycentricHatSolidAnglesByMantleColumn.resize(mantleGrid->totalCellCount, 0.0);
    for (std::uint32_t column = 0U; column < mantleGrid->totalCellCount; ++column) {
        mapping->barycentricHatSolidAnglesByMantleColumn[column] = world::combined(hatSolidAngleSums[column]);
    }
    mapping->barycentricSupportOffsetsByMantleColumn.assign(static_cast<std::size_t>(mantleGrid->totalCellCount) + 1U,
                                                            0U);
    for (std::uint32_t column = 0U; column < mantleGrid->totalCellCount; ++column) {
        mapping->barycentricSupportOffsetsByMantleColumn[static_cast<std::size_t>(column) + 1U] =
            mapping->barycentricSupportOffsetsByMantleColumn[column] + supportCounts[column];
    }
    const std::uint32_t totalSupportEntries = mapping->barycentricSupportOffsetsByMantleColumn.back();
    mapping->barycentricSupportCellsByMantleColumn.resize(totalSupportEntries, 0U);
    mapping->barycentricSupportWeightsByMantleColumn.resize(totalSupportEntries, 0.0);
    std::vector<std::uint32_t> supportWriteCursors = mapping->barycentricSupportOffsetsByMantleColumn;
    for (std::uint32_t surfaceCell = 0U; surfaceCell < surfaceGrid->totalCellCount; ++surfaceCell) {
        const auto& stencilColumns = mapping->barycentricMantleColumns[surfaceCell];
        const auto& stencilWeights = mapping->barycentricMantleWeights[surfaceCell];
        for (std::size_t corner = 0U; corner < 3U; ++corner) {
            const double weight = stencilWeights[corner];
            if (!(weight > 0.0)) {
                continue;
            }
            const std::uint32_t column = stencilColumns[corner];
            double combinedWeight = weight;
            bool duplicateCorner = false;
            for (std::size_t previous = 0U; previous < corner; ++previous) {
                if (stencilWeights[previous] > 0.0 && stencilColumns[previous] == column) {
                    duplicateCorner = true;
                    break;
                }
            }
            if (duplicateCorner) {
                continue;
            }
            for (std::size_t later = corner + 1U; later < 3U; ++later) {
                if (stencilWeights[later] > 0.0 && stencilColumns[later] == column) {
                    combinedWeight += stencilWeights[later];
                }
            }
            const std::uint32_t slot = supportWriteCursors[column]++;
            mapping->barycentricSupportCellsByMantleColumn[slot] = surfaceCell;
            mapping->barycentricSupportWeightsByMantleColumn[slot] = combinedWeight;
        }
    }

    // Compute Sinkhorn (1964) doubly-stochastic non-negative weights on the canonical 3-corner Delaunay support CSR so
    // every fine surface cell partitions unity across coarse mantle columns (exact mass conservation < 1e-13) AND
    // every coarse mantle column integrates to its exact Voronoi solid angle (exact constant-field preservation in both
    // L_surface -> L_mantle sync and L_mantle -> L_surface deposition).
    const std::uint32_t mantleColumnCount = mantleGrid->totalCellCount;
    const std::uint32_t surfaceCellCount = surfaceGrid->totalCellCount;
    mapping->areaPreservingSupportWeightsByMantleColumn = mapping->barycentricSupportWeightsByMantleColumn;
    mapping->areaPreservingMantleWeights = mapping->barycentricMantleWeights;
    mapping->areaPreservingSolidAnglesByMantleColumn = mapping->barycentricHatSolidAnglesByMantleColumn;

    if (clampedSurface > clampedMantle && totalSupportEntries > 0U) {
        world::CompensatedSum totalSurfaceSolidAngleSum{};
        for (std::uint32_t surfaceCell = 0U; surfaceCell < surfaceCellCount; ++surfaceCell) {
            world::accumulate(totalSurfaceSolidAngleSum, surfaceGrid->cellSolidAnglesSteradians[surfaceCell]);
        }
        world::CompensatedSum totalMantleSolidAngleSum{};
        for (std::uint32_t column = 0U; column < mantleColumnCount; ++column) {
            world::accumulate(totalMantleSolidAngleSum, mantleGrid->cellSolidAnglesSteradians[column]);
        }
        const double totalSurfaceSolidAngle = world::combined(totalSurfaceSolidAngleSum);
        const double totalMantleSolidAngle = world::combined(totalMantleSolidAngleSum);
        const double solidAngleNormalizationFactor = (totalSurfaceSolidAngle > 0.0 && totalMantleSolidAngle > 0.0)
                                                         ? (totalSurfaceSolidAngle / totalMantleSolidAngle)
                                                         : 1.0;

        std::vector<double> targetColumnSolidAngles(mantleColumnCount, 0.0);
        for (std::uint32_t column = 0U; column < mantleColumnCount; ++column) {
            targetColumnSolidAngles[column] =
                mantleGrid->cellSolidAnglesSteradians[column] * solidAngleNormalizationFactor;
        }

        std::vector<double> columnLogPotentials(mantleColumnCount, 0.0);
        std::vector<double> candidatePotentials(mantleColumnCount, 0.0);
        std::vector<double> mantleColumnScales(mantleColumnCount, 1.0);
        std::vector<double> surfaceRowNormalizers(surfaceCellCount, 0.0);
        std::vector<double> normalizedSupportWeights(totalSupportEntries, 0.0);
        std::vector<double> currentColumnSolidAngles(mantleColumnCount, 0.0);
        std::vector<double> dualGradient(mantleColumnCount, 0.0);
        std::vector<double> hessianDiagonal(mantleColumnCount, 0.0);
        std::vector<double> inverseHessianDiagonal(mantleColumnCount, 0.0);
        std::vector<double> newtonStep(mantleColumnCount, 0.0);
        std::vector<double> conjugateResidual(mantleColumnCount, 0.0);
        std::vector<double> preconditionedResidual(mantleColumnCount, 0.0);
        std::vector<double> searchDirection(mantleColumnCount, 0.0);
        std::vector<double> hessianAction(mantleColumnCount, 0.0);
        std::vector<double> surfaceMeanSearchDirection(surfaceCellCount, 0.0);

        const auto subtractVectorMean = [&](std::vector<double>& values) noexcept {
            if (values.empty()) {
                return;
            }
            world::CompensatedSum sum{};
            for (const double value : values) {
                world::accumulate(sum, value);
            }
            const double meanValue = world::combined(sum) / static_cast<double>(values.size());
            for (double& value : values) {
                value -= meanValue;
            }
        };

        const auto computeInnerProduct = [](const std::vector<double>& first,
                                            const std::vector<double>& second) noexcept -> double {
            world::CompensatedSum sum{};
            for (std::size_t index = 0U; index < first.size(); ++index) {
                world::accumulate(sum, first[index] * second[index]);
            }
            return world::combined(sum);
        };

        // Evaluate the strictly convex Sinkhorn (1964) dual objective F(u) = sum_s Omega_s log(Z_s(u)) - sum_c
        // Omega_target(c) u_c, exact row-stochastic weights w_tilde(s, c), and exact gradient g_c = A_c(u) - target_c.
        const auto evaluateDualState = [&](const std::vector<double>& potentials, double& dualObjectiveOut,
                                           double& maximumRelativeColumnErrorOut,
                                           bool storeNormalizedWeights) noexcept {
            for (std::uint32_t column = 0U; column < mantleColumnCount; ++column) {
                mantleColumnScales[column] = std::exp(potentials[column]);
            }
            std::ranges::fill(surfaceRowNormalizers, 0.0);
            for (std::uint32_t column = 0U; column < mantleColumnCount; ++column) {
                const std::uint32_t supportBegin = mapping->barycentricSupportOffsetsByMantleColumn[column];
                const std::uint32_t supportEnd = mapping->barycentricSupportOffsetsByMantleColumn[column + 1U];
                const double columnScale = mantleColumnScales[column];
                for (std::uint32_t supportSlot = supportBegin; supportSlot < supportEnd; ++supportSlot) {
                    const std::uint32_t surfaceCell = mapping->barycentricSupportCellsByMantleColumn[supportSlot];
                    surfaceRowNormalizers[surfaceCell] +=
                        mapping->barycentricSupportWeightsByMantleColumn[supportSlot] * columnScale;
                }
            }
            world::CompensatedSum objectiveSum{};
            for (std::uint32_t surfaceCell = 0U; surfaceCell < surfaceCellCount; ++surfaceCell) {
                const double normalizer = surfaceRowNormalizers[surfaceCell];
                if (normalizer > 0.0) {
                    world::accumulate(objectiveSum,
                                      surfaceGrid->cellSolidAnglesSteradians[surfaceCell] * std::log(normalizer));
                }
            }
            double maximumRelativeError = 0.0;
            for (std::uint32_t column = 0U; column < mantleColumnCount; ++column) {
                const std::uint32_t supportBegin = mapping->barycentricSupportOffsetsByMantleColumn[column];
                const std::uint32_t supportEnd = mapping->barycentricSupportOffsetsByMantleColumn[column + 1U];
                const double columnScale = mantleColumnScales[column];
                world::CompensatedSum columnSolidAngleSum{};
                for (std::uint32_t supportSlot = supportBegin; supportSlot < supportEnd; ++supportSlot) {
                    const std::uint32_t surfaceCell = mapping->barycentricSupportCellsByMantleColumn[supportSlot];
                    const double normalizer = surfaceRowNormalizers[surfaceCell];
                    const double normalizedWeight =
                        normalizer > 0.0
                            ? ((mapping->barycentricSupportWeightsByMantleColumn[supportSlot] * columnScale) /
                               normalizer)
                            : 0.0;
                    if (storeNormalizedWeights) {
                        normalizedSupportWeights[supportSlot] = normalizedWeight;
                    }
                    world::accumulate(columnSolidAngleSum,
                                      normalizedWeight * surfaceGrid->cellSolidAnglesSteradians[surfaceCell]);
                }
                const double currentSolidAngle = world::combined(columnSolidAngleSum);
                const double targetSolidAngle = targetColumnSolidAngles[column];
                currentColumnSolidAngles[column] = currentSolidAngle;
                dualGradient[column] = currentSolidAngle - targetSolidAngle;
                world::accumulate(objectiveSum, -targetSolidAngle * potentials[column]);
                if (targetSolidAngle > 0.0) {
                    maximumRelativeError = std::max(maximumRelativeError,
                                                    std::abs(currentSolidAngle - targetSolidAngle) / targetSolidAngle);
                }
            }
            dualObjectiveOut = world::combined(objectiveSum);
            maximumRelativeColumnErrorOut = maximumRelativeError;
        };

        constexpr double sinkhornRelativeTolerance = 1.0e-13;
        constexpr std::uint32_t warmStartSinkhornIterations = 8U;
        double dualObjective = 0.0;
        double maximumRelativeColumnError = 1.0;

        for (std::uint32_t warmStartIteration = 0U; warmStartIteration < warmStartSinkhornIterations;
             ++warmStartIteration) {
            evaluateDualState(columnLogPotentials, dualObjective, maximumRelativeColumnError, false);
            if (maximumRelativeColumnError < sinkhornRelativeTolerance) {
                break;
            }
            for (std::uint32_t column = 0U; column < mantleColumnCount; ++column) {
                if (currentColumnSolidAngles[column] > 0.0 && targetColumnSolidAngles[column] > 0.0) {
                    columnLogPotentials[column] +=
                        std::log(targetColumnSolidAngles[column] / currentColumnSolidAngles[column]);
                }
            }
            subtractVectorMean(columnLogPotentials);
        }

        // Damped matrix-free Newton-CG on the convex Sinkhorn dual F(u) eliminates slow long-wavelength diffusion
        // across high-resolution spheres (L5/L7 reaches < 1e-13 in ~4 Newton steps).
        constexpr std::uint32_t maximumNewtonIterations = 16U;
        constexpr std::uint32_t maximumConjugateGradientIterations = 96U;
        for (std::uint32_t newtonIteration = 0U; newtonIteration < maximumNewtonIterations; ++newtonIteration) {
            evaluateDualState(columnLogPotentials, dualObjective, maximumRelativeColumnError, true);
            if (maximumRelativeColumnError < sinkhornRelativeTolerance) {
                break;
            }

            double maximumDiagonal = 0.0;
            for (std::uint32_t column = 0U; column < mantleColumnCount; ++column) {
                const std::uint32_t supportBegin = mapping->barycentricSupportOffsetsByMantleColumn[column];
                const std::uint32_t supportEnd = mapping->barycentricSupportOffsetsByMantleColumn[column + 1U];
                world::CompensatedSum diagonalSum{};
                for (std::uint32_t supportSlot = supportBegin; supportSlot < supportEnd; ++supportSlot) {
                    const std::uint32_t surfaceCell = mapping->barycentricSupportCellsByMantleColumn[supportSlot];
                    const double weight = normalizedSupportWeights[supportSlot];
                    world::accumulate(diagonalSum,
                                      surfaceGrid->cellSolidAnglesSteradians[surfaceCell] * weight * (1.0 - weight));
                }
                hessianDiagonal[column] = world::combined(diagonalSum);
                maximumDiagonal = std::max(maximumDiagonal, hessianDiagonal[column]);
            }
            const double diagonalFloor = 1.0e-18 * std::max(maximumDiagonal, 1.0e-30);
            for (std::uint32_t column = 0U; column < mantleColumnCount; ++column) {
                inverseHessianDiagonal[column] =
                    hessianDiagonal[column] > diagonalFloor ? (1.0 / hessianDiagonal[column]) : 0.0;
            }

            const auto applySymmetricPreconditioner = [&](const std::vector<double>& inputResidual,
                                                          std::vector<double>& outputVector) noexcept {
                outputVector = inputResidual;
                subtractVectorMean(outputVector);
                for (std::uint32_t column = 0U; column < mantleColumnCount; ++column) {
                    outputVector[column] *= inverseHessianDiagonal[column];
                }
                subtractVectorMean(outputVector);
            };

            const auto applyHessianVectorProduct = [&](const std::vector<double>& inputDirection,
                                                       std::vector<double>& outputAction) noexcept {
                std::ranges::fill(surfaceMeanSearchDirection, 0.0);
                for (std::uint32_t column = 0U; column < mantleColumnCount; ++column) {
                    const std::uint32_t supportBegin = mapping->barycentricSupportOffsetsByMantleColumn[column];
                    const std::uint32_t supportEnd = mapping->barycentricSupportOffsetsByMantleColumn[column + 1U];
                    const double directionValue = inputDirection[column];
                    for (std::uint32_t supportSlot = supportBegin; supportSlot < supportEnd; ++supportSlot) {
                        const std::uint32_t surfaceCell = mapping->barycentricSupportCellsByMantleColumn[supportSlot];
                        surfaceMeanSearchDirection[surfaceCell] +=
                            normalizedSupportWeights[supportSlot] * directionValue;
                    }
                }
                for (std::uint32_t column = 0U; column < mantleColumnCount; ++column) {
                    const std::uint32_t supportBegin = mapping->barycentricSupportOffsetsByMantleColumn[column];
                    const std::uint32_t supportEnd = mapping->barycentricSupportOffsetsByMantleColumn[column + 1U];
                    const double directionValue = inputDirection[column];
                    world::CompensatedSum actionSum{};
                    for (std::uint32_t supportSlot = supportBegin; supportSlot < supportEnd; ++supportSlot) {
                        const std::uint32_t surfaceCell = mapping->barycentricSupportCellsByMantleColumn[supportSlot];
                        const double weight = normalizedSupportWeights[supportSlot];
                        world::accumulate(actionSum, surfaceGrid->cellSolidAnglesSteradians[surfaceCell] * weight *
                                                         (directionValue - surfaceMeanSearchDirection[surfaceCell]));
                    }
                    outputAction[column] = world::combined(actionSum);
                }
            };

            std::ranges::fill(newtonStep, 0.0);
            for (std::uint32_t column = 0U; column < mantleColumnCount; ++column) {
                conjugateResidual[column] = -dualGradient[column];
            }
            const double initialResidualNormSquared = computeInnerProduct(conjugateResidual, conjugateResidual);
            const double forcingFactor = std::clamp(0.1 * maximumRelativeColumnError, 1.0e-7, 1.0e-3);
            const double residualNormSquaredTarget =
                (forcingFactor * forcingFactor) * std::max(initialResidualNormSquared, 1.0e-60);
            applySymmetricPreconditioner(conjugateResidual, preconditionedResidual);
            searchDirection = preconditionedResidual;
            double residualDotPreconditioned = computeInnerProduct(conjugateResidual, preconditionedResidual);

            for (std::uint32_t conjugateGradientIteration = 0U;
                 conjugateGradientIteration < maximumConjugateGradientIterations; ++conjugateGradientIteration) {
                if (!(residualDotPreconditioned > 0.0)) {
                    break;
                }
                applyHessianVectorProduct(searchDirection, hessianAction);
                const double directionCurvature = computeInnerProduct(searchDirection, hessianAction);
                if (!(directionCurvature > 1.0e-30 * std::max(maximumDiagonal, 1.0e-30))) {
                    break;
                }
                const double stepScale = residualDotPreconditioned / directionCurvature;
                for (std::uint32_t column = 0U; column < mantleColumnCount; ++column) {
                    newtonStep[column] += stepScale * searchDirection[column];
                    conjugateResidual[column] -= stepScale * hessianAction[column];
                }
                if (computeInnerProduct(conjugateResidual, conjugateResidual) <= residualNormSquaredTarget) {
                    break;
                }
                applySymmetricPreconditioner(conjugateResidual, preconditionedResidual);
                const double nextResidualDotPreconditioned =
                    computeInnerProduct(conjugateResidual, preconditionedResidual);
                const double directionBeta = nextResidualDotPreconditioned / residualDotPreconditioned;
                for (std::uint32_t column = 0U; column < mantleColumnCount; ++column) {
                    searchDirection[column] = preconditionedResidual[column] + directionBeta * searchDirection[column];
                }
                residualDotPreconditioned = nextResidualDotPreconditioned;
            }
            subtractVectorMean(newtonStep);

            const double directionalDerivative = computeInnerProduct(dualGradient, newtonStep);
            bool acceptedNewtonStep = false;
            if (directionalDerivative < 0.0) {
                double stepLength = 1.0;
                for (std::uint32_t lineSearchAttempt = 0U; lineSearchAttempt < 12U; ++lineSearchAttempt) {
                    for (std::uint32_t column = 0U; column < mantleColumnCount; ++column) {
                        candidatePotentials[column] = columnLogPotentials[column] + stepLength * newtonStep[column];
                    }
                    subtractVectorMean(candidatePotentials);
                    double candidateObjective = 0.0;
                    double candidateMaximumError = 1.0;
                    evaluateDualState(candidatePotentials, candidateObjective, candidateMaximumError, false);
                    if (candidateObjective <= dualObjective + 1.0e-4 * stepLength * directionalDerivative ||
                        candidateMaximumError < maximumRelativeColumnError) {
                        columnLogPotentials.swap(candidatePotentials);
                        acceptedNewtonStep = true;
                        break;
                    }
                    stepLength *= 0.5;
                }
            }
            if (!acceptedNewtonStep) {
                evaluateDualState(columnLogPotentials, dualObjective, maximumRelativeColumnError, false);
                for (std::uint32_t column = 0U; column < mantleColumnCount; ++column) {
                    if (currentColumnSolidAngles[column] > 0.0 && targetColumnSolidAngles[column] > 0.0) {
                        columnLogPotentials[column] +=
                            std::log(targetColumnSolidAngles[column] / currentColumnSolidAngles[column]);
                    }
                }
                subtractVectorMean(columnLogPotentials);
            }
        }

        evaluateDualState(columnLogPotentials, dualObjective, maximumRelativeColumnError, true);
        for (std::uint32_t column = 0U; column < mantleColumnCount; ++column) {
            const std::uint32_t supportBegin = mapping->barycentricSupportOffsetsByMantleColumn[column];
            const std::uint32_t supportEnd = mapping->barycentricSupportOffsetsByMantleColumn[column + 1U];
            world::CompensatedSum areaPreservingSolidAngleSum{};
            for (std::uint32_t supportSlot = supportBegin; supportSlot < supportEnd; ++supportSlot) {
                const std::uint32_t surfaceCell = mapping->barycentricSupportCellsByMantleColumn[supportSlot];
                const double scaledWeight = normalizedSupportWeights[supportSlot];
                mapping->areaPreservingSupportWeightsByMantleColumn[supportSlot] = scaledWeight;
                world::accumulate(areaPreservingSolidAngleSum,
                                  scaledWeight * surfaceGrid->cellSolidAnglesSteradians[surfaceCell]);
            }
            mapping->areaPreservingSolidAnglesByMantleColumn[column] = world::combined(areaPreservingSolidAngleSum);
        }

        for (std::uint32_t surfaceCell = 0U; surfaceCell < surfaceCellCount; ++surfaceCell) {
            const auto& stencilColumns = mapping->barycentricMantleColumns[surfaceCell];
            const auto& stencilWeights = mapping->barycentricMantleWeights[surfaceCell];
            const double inverseNormalizer =
                surfaceRowNormalizers[surfaceCell] > 0.0 ? (1.0 / surfaceRowNormalizers[surfaceCell]) : 0.0;
            std::array<double, 3> scaledCornerWeights{0.0, 0.0, 0.0};
            for (std::size_t corner = 0U; corner < 3U; ++corner) {
                const double weight = stencilWeights[corner];
                if (weight > 0.0) {
                    scaledCornerWeights[corner] =
                        inverseNormalizer * weight * mantleColumnScales[stencilColumns[corner]];
                }
            }
            mapping->areaPreservingMantleWeights[surfaceCell] = scaledCornerWeights;
        }
    }

    std::shared_ptr<const MantleToSurfaceGridMapping> immutableMapping = std::move(mapping);
    auto& storage = getHierarchyCacheStorage();
    std::scoped_lock lock(storage.cacheMutex);
    const auto [iterator, inserted] = storage.mappings.emplace(cacheKey, immutableMapping);
    return iterator->second;
}

} // namespace derivean::simulation::sphericalMultigrid
