// Cohesive loop-fused 64B-aligned SoA + Highway SIMD surface-flow system assembler (385 lines): packs hot cell SoA,
// precomputes initial specific energies/total thermal energy, eliminates exp->log viscosity round-trips, and batches
// cell & wet-wet edge viscosity exponentials with Google Highway SIMD (see docs/credits.md: Google Highway).
#include "surface-flow/fn/AssembleSurfaceFlowSystem.hpp"

#include "matter/fn/MaterialTotals.hpp"
#include "rheology/constant/RheologyConstants.hpp"
#include "rheology/fn/ShearViscosity.hpp"
#include "surface-flow/constant/SurfaceFlowConstants.hpp"
#include "surface-flow/fn/CellSurfaceThermodynamics.hpp"
#include "surface-flow/fn/SurfaceFlowCompressedMatrix.hpp"
#include "surface-flow/fn/SurfaceFlowDispatch.hpp"

#include <hwy/contrib/math/math-inl.h>
#include <hwy/highway.h>

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>

namespace derivean::simulation::surfaceFlow {
namespace {

inline void evaluateClampedViscosityExponentialTileHighway(const double* logarithmValues, double* viscositiesOut,
                                                           std::size_t count, double maximumViscosity) noexcept {
    namespace highway = hwy::HWY_NAMESPACE;
    const highway::ScalableTag<double> doubleTag;
    const std::size_t laneCount = highway::Lanes(doubleTag);
    const auto maximumViscosityVector = highway::Set(doubleTag, maximumViscosity);
    for (std::size_t offset = 0U; offset < count; offset += laneCount) {
        const auto value = highway::Exp(doubleTag, highway::Load(doubleTag, logarithmValues + offset));
        const auto bounded = highway::IfThenElse(highway::IsFinite(value), highway::Min(value, maximumViscosityVector),
                                                 maximumViscosityVector);
        highway::Store(bounded, doubleTag, viscositiesOut + offset);
    }
}

} // namespace

void assembleSurfaceFlowSystem(const SurfaceFlowGraph& graph, const SurfaceFlowState& state, double stepDurationSeconds,
                               const SurfaceFlowConfiguration& configuration, SurfaceFlowWorkspace& workspace,
                               core::WorkQueue* workQueue) {
    const std::size_t cellCount = state.cells.size();
    const std::size_t edgeCount = graph.edges.size();
    const std::size_t cellChunkCount = (cellCount + parallelCellChunkSize - 1U) / parallelCellChunkSize;

    workspace.cellStructureOfArrays.resize(cellCount);
    workspace.initialHeadsMeters.resize(cellCount);
    workspace.initialSpecificEnergiesJoulesPerKilogram.resize(cellCount);
    workspace.cellEffectiveViscositiesPascalSeconds.resize(cellCount);
    workspace.cellLogEffectiveViscosities.resize(cellCount);
    workspace.chunkPartialSums.resize(cellChunkCount);
    workspace.chunkSecondaryPartialSums.resize(cellChunkCount);
    workspace.chunkTertiaryPartialSums.resize(cellChunkCount);
    workspace.chunkMaximumValues.resize(cellChunkCount);

    static const double logMinimumViscosityFloor = std::log(1.0e-12);
    auto& cellStructureOfArrays = workspace.cellStructureOfArrays;
    const double* cellAreasData = graph.cellAreasSquareMeters.data();

    // Fused Pass 1: pack hot cell SoA, compute initial heads, volumes, masses, specific & total thermal energies, and
    // log-space shear viscosities with Highway SIMD tiled exp (zero exp->log round-trips).
    dispatchSurfaceFlowChunks(cellCount, parallelCellChunkSize, workQueue, [&](std::size_t chunkIndex) {
        const std::size_t begin = chunkIndex * parallelCellChunkSize;
        const std::size_t end = std::min(begin + parallelCellChunkSize, cellCount);
        world::CompensatedSum chunkMobileVolume{};
        world::CompensatedSum chunkTotalVolume{};
        world::CompensatedSum chunkTotalMass{};
        world::CompensatedSum chunkInitialEnergy{};

        double cachedLiquidViscosity = -1.0;
        double cachedLogLiquidViscosity = 0.0;
        double cachedSolidViscosity = -1.0;
        double cachedLogSolidViscosity = 0.0;

        constexpr std::size_t tileSize = 64U;
        alignas(64) std::array<double, tileSize> tileLogarithmViscosity{};
        alignas(64) std::array<double, tileSize> tileEffectiveViscosity{};
        std::array<std::size_t, tileSize> tileWetCellIndices{};

        for (std::size_t tileBegin = begin; tileBegin < end; tileBegin += tileSize) {
            const std::size_t tileEnd = std::min(tileBegin + tileSize, end);
            std::size_t wetCount = 0U;
            for (std::size_t cellIndex = tileBegin; cellIndex < tileEnd; ++cellIndex) {
                const auto& cell = state.cells[cellIndex];
                const double area = cellAreasData[cellIndex];
                const double mobileDepth = cell.mobileDepthMeters;
                const double accretedDepth = cell.accretedBedThicknessMeters;
                const double density = cell.densityKilogramsPerCubicMeter;
                const double gravity = cell.gravityMetersPerSecondSquared;
                const double safeGravity = std::max(gravity, 1.0e-6);

                cellStructureOfArrays.bedElevationMeters[cellIndex] = cell.bedElevationMeters;
                cellStructureOfArrays.mobileDepthMeters[cellIndex] = mobileDepth;
                cellStructureOfArrays.densityKilogramsPerCubicMeter[cellIndex] = density;
                cellStructureOfArrays.gravityMetersPerSecondSquared[cellIndex] = gravity;
                cellStructureOfArrays.boundaryRelaxationRatePerSecond[cellIndex] = cell.boundaryRelaxationRatePerSecond;
                cellStructureOfArrays.boundaryPrescribedHeadMeters[cellIndex] = cell.boundaryPrescribedHeadMeters;

                const double mobileVolume = mobileDepth * area;
                const double totalVolume = (mobileDepth + accretedDepth) * area;
                world::accumulate(chunkMobileVolume, mobileVolume);
                world::accumulate(chunkTotalVolume, totalVolume);
                world::accumulate(chunkTotalMass, totalVolume * density);
                workspace.initialHeadsMeters[cellIndex] =
                    cell.bedElevationMeters + mobileDepth + cell.tidalPotentialJoulesPerKilogram / safeGravity;

                const double specificEnergy =
                    computeCellSpecificInternalEnergyJoulesPerKilogramInline(cell, cell.temperatureKelvin);
                workspace.initialSpecificEnergiesJoulesPerKilogram[cellIndex] = specificEnergy;
                double cellThermalEnergy = 0.0;
                if (mobileDepth > 0.0) {
                    cellThermalEnergy += mobileVolume * density * specificEnergy;
                }
                if (accretedDepth > 0.0) {
                    const double bedTemperatureKelvin = resolveAccretedBedTemperatureKelvin(cell);
                    cellThermalEnergy +=
                        accretedDepth * area * density *
                        computeCellSpecificInternalEnergyJoulesPerKilogramInline(cell, bedTemperatureKelvin);
                }
                world::accumulate(chunkInitialEnergy, cellThermalEnergy);

                if (mobileDepth > configuration.wettingThresholdMeters &&
                    std::isfinite(cell.liquidViscosityPascalSeconds) && cell.liquidViscosityPascalSeconds > 0.0 &&
                    std::isfinite(cell.solidReferenceViscosityPascalSeconds) &&
                    cell.solidReferenceViscosityPascalSeconds > 0.0) {
                    if (cell.liquidViscosityPascalSeconds != cachedLiquidViscosity) {
                        cachedLiquidViscosity = cell.liquidViscosityPascalSeconds;
                        cachedLogLiquidViscosity = std::log(cachedLiquidViscosity);
                    }
                    if (cell.solidReferenceViscosityPascalSeconds != cachedSolidViscosity) {
                        cachedSolidViscosity = cell.solidReferenceViscosityPascalSeconds;
                        cachedLogSolidViscosity = std::log(cachedSolidViscosity);
                    }
                    const double logEffective = rheology::computeLogEffectiveShearViscosityWithCachedLogs(
                        rheology::ShearViscosityInputs{
                            .temperatureKelvin = cell.temperatureKelvin,
                            .solidusTemperatureKelvin = cell.solidusTemperatureKelvin,
                            .liquidusTemperatureKelvin = cell.liquidusTemperatureKelvin,
                            .liquidFraction = cell.liquidMassFraction,
                            .liquidViscosityPascalSeconds = cell.liquidViscosityPascalSeconds,
                            .solidReferenceViscosityPascalSeconds = cell.solidReferenceViscosityPascalSeconds,
                            .meltPercolationThreshold = cell.meltPercolationThreshold,
                        },
                        cachedLogLiquidViscosity, cachedLogSolidViscosity);
                    if (std::isfinite(logEffective)) {
                        workspace.cellLogEffectiveViscosities[cellIndex] =
                            std::max(logEffective, logMinimumViscosityFloor);
                        tileLogarithmViscosity[wetCount] = logEffective;
                        tileWetCellIndices[wetCount] = cellIndex;
                        ++wetCount;
                        continue;
                    }
                }
                workspace.cellEffectiveViscositiesPascalSeconds[cellIndex] = 0.0;
                workspace.cellLogEffectiveViscosities[cellIndex] =
                    (mobileDepth > configuration.wettingThresholdMeters) ? logMinimumViscosityFloor : 0.0;
            }
            if (wetCount > 0U) {
                evaluateClampedViscosityExponentialTileHighway(tileLogarithmViscosity.data(),
                                                               tileEffectiveViscosity.data(), wetCount,
                                                               rheology::maximumShearViscosityPascalSeconds);
                for (std::size_t slot = 0U; slot < wetCount; ++slot) {
                    workspace.cellEffectiveViscositiesPascalSeconds[tileWetCellIndices[slot]] =
                        tileEffectiveViscosity[slot];
                }
            }
        }
        workspace.chunkPartialSums[chunkIndex] = world::combined(chunkMobileVolume);
        workspace.chunkSecondaryPartialSums[chunkIndex] = world::combined(chunkTotalVolume);
        workspace.chunkTertiaryPartialSums[chunkIndex] = world::combined(chunkTotalMass);
        workspace.chunkMaximumValues[chunkIndex] = world::combined(chunkInitialEnergy);
    });
    cellStructureOfArrays.valid = true;
    workspace.hasPreparedInitialCellThermals = true;

    world::CompensatedSum initialMobileVolumeSum{};
    world::CompensatedSum initialTotalVolumeSum{};
    world::CompensatedSum initialTotalMassSum{};
    world::CompensatedSum initialThermalEnergySum{};
    for (std::size_t chunkIndex = 0U; chunkIndex < cellChunkCount; ++chunkIndex) {
        world::accumulate(initialMobileVolumeSum, workspace.chunkPartialSums[chunkIndex]);
        world::accumulate(initialTotalVolumeSum, workspace.chunkSecondaryPartialSums[chunkIndex]);
        world::accumulate(initialTotalMassSum, workspace.chunkTertiaryPartialSums[chunkIndex]);
        world::accumulate(initialThermalEnergySum, workspace.chunkMaximumValues[chunkIndex]);
    }
    workspace.initialMobileVolumeCubicMeters = world::combined(initialMobileVolumeSum);
    workspace.initialTotalVolumeCubicMeters = world::combined(initialTotalVolumeSum);
    workspace.initialTotalMassKilograms = world::combined(initialTotalMassSum);
    workspace.initialTotalThermalEnergyJoules = world::combined(initialThermalEnergySum);

    workspace.edgeWetDepthsMeters.resize(edgeCount);
    workspace.edgeDragFactors.resize(edgeCount);
    workspace.edgeConductivitiesCubicMetersPerSecond.resize(edgeCount);
    workspace.edgeMatrixWeightsSquareMeters.resize(edgeCount);
    workspace.edgeViscositiesPascalSeconds.resize(edgeCount);
    workspace.edgeDensitiesKilogramsPerCubicMeter.resize(edgeCount);
    workspace.edgeExplicitDischargesSquareMetersPerSecond.resize(edgeCount);
    const double implicitTheta = std::isfinite(configuration.freeSurfaceImplicitnessTheta)
                                     ? std::clamp(configuration.freeSurfaceImplicitnessTheta, 0.5, 1.0)
                                     : 1.0;
    const double implicitThetaSquared = implicitTheta * implicitTheta;

    const double* bedElevations = cellStructureOfArrays.bedElevationMeters.data();
    const double* mobileDepths = cellStructureOfArrays.mobileDepthMeters.data();
    const double* densities = cellStructureOfArrays.densityKilogramsPerCubicMeter.data();
    const double* gravities = cellStructureOfArrays.gravityMetersPerSecondSquared.data();
    const double* initialHeads = workspace.initialHeadsMeters.data();
    const double* cellViscosities = workspace.cellEffectiveViscositiesPascalSeconds.data();
    const double* cellLogViscosities = workspace.cellLogEffectiveViscosities.data();
    const double* previousDischarges = state.edgeUnitDischargesSquareMetersPerSecond.data();
    const auto* edgesData = graph.edges.data();

    // Pass 2 (Edges): reads strictly from 64B-aligned cell SoA (zero 200B AoS reads) and batches wet-wet geometric
    // mean viscosity exp via Google Highway SIMD.
    dispatchSurfaceFlowChunks(edgeCount, parallelEdgeChunkSize, workQueue, [&](std::size_t chunkIndex) {
        const std::size_t begin = chunkIndex * parallelEdgeChunkSize;
        const std::size_t end = std::min(begin + parallelEdgeChunkSize, edgeCount);
        constexpr std::size_t tileSize = 64U;
        alignas(64) std::array<double, tileSize> tileLogarithmBlend{};
        alignas(64) std::array<double, tileSize> tileExponentialBlend{};
        std::array<std::size_t, tileSize> tileBlendEdgeIndices{};
        alignas(64) std::array<double, tileSize> tileGravity{};

        for (std::size_t tileBegin = begin; tileBegin < end; tileBegin += tileSize) {
            const std::size_t tileEnd = std::min(tileBegin + tileSize, end);
            std::size_t blendCount = 0U;
            for (std::size_t edgeIndex = tileBegin; edgeIndex < tileEnd; ++edgeIndex) {
                const auto& edge = edgesData[edgeIndex];
                const std::uint32_t firstIndex = edge.firstCellIndex;
                const std::uint32_t secondIndex = edge.secondCellIndex;
                const double firstDepth = mobileDepths[firstIndex];
                const double secondDepth = mobileDepths[secondIndex];
                const bool firstWet = firstDepth > configuration.wettingThresholdMeters;
                const bool secondWet = secondDepth > configuration.wettingThresholdMeters;
                double wetDepth = 0.0;
                double edgeViscosity = 0.0;
                double edgeDensity = 0.0;
                double edgeGravity = 0.0;
                if (firstWet && secondWet) {
                    const double firstBed = bedElevations[firstIndex];
                    const double secondBed = bedElevations[secondIndex];
                    const double sill = std::max(firstBed, secondBed);
                    const double maximumSurface = std::max(firstBed + firstDepth, secondBed + secondDepth);
                    if (maximumSurface > sill) {
                        wetDepth = std::min(0.5 * (firstDepth + secondDepth), maximumSurface - sill);
                    }
                    const double firstViscosity = std::max(cellViscosities[firstIndex], 1.0e-12);
                    const double secondViscosity = std::max(cellViscosities[secondIndex], 1.0e-12);
                    if (firstViscosity == secondViscosity) {
                        edgeViscosity = firstViscosity;
                    } else {
                        const double depthSum = firstDepth + secondDepth;
                        const double firstWeight = depthSum > 0.0 ? (firstDepth / depthSum) : 0.5;
                        tileLogarithmBlend[blendCount] = firstWeight * cellLogViscosities[firstIndex] +
                                                         (1.0 - firstWeight) * cellLogViscosities[secondIndex];
                        tileBlendEdgeIndices[blendCount] = edgeIndex;
                        ++blendCount;
                    }
                    edgeDensity = 0.5 * (densities[firstIndex] + densities[secondIndex]);
                    edgeGravity = 0.5 * (gravities[firstIndex] + gravities[secondIndex]);
                } else if (firstWet || secondWet) {
                    const std::uint32_t wetIndex = firstWet ? firstIndex : secondIndex;
                    const std::uint32_t dryIndex = firstWet ? secondIndex : firstIndex;
                    const double wetHead = initialHeads[wetIndex];
                    const double dryHead = initialHeads[dryIndex];
                    const double wetDepthCell = mobileDepths[wetIndex];
                    const double wetSurface = bedElevations[wetIndex] + wetDepthCell;
                    if (wetHead > dryHead && wetSurface > bedElevations[dryIndex]) {
                        wetDepth = std::min(wetDepthCell, wetSurface - bedElevations[dryIndex]);
                        edgeViscosity = cellViscosities[wetIndex];
                        edgeDensity = densities[wetIndex];
                        edgeGravity = gravities[wetIndex];
                    }
                }
                workspace.edgeWetDepthsMeters[edgeIndex] = wetDepth;
                workspace.edgeViscositiesPascalSeconds[edgeIndex] = edgeViscosity;
                workspace.edgeDensitiesKilogramsPerCubicMeter[edgeIndex] = edgeDensity;
                tileGravity[edgeIndex - tileBegin] = edgeGravity;
            }
            if (blendCount > 0U) {
                evaluateClampedViscosityExponentialTileHighway(tileLogarithmBlend.data(), tileExponentialBlend.data(),
                                                               blendCount,
                                                               rheology::maximumShearViscosityPascalSeconds);
                for (std::size_t slot = 0U; slot < blendCount; ++slot) {
                    workspace.edgeViscositiesPascalSeconds[tileBlendEdgeIndices[slot]] = tileExponentialBlend[slot];
                }
            }
            for (std::size_t edgeIndex = tileBegin; edgeIndex < tileEnd; ++edgeIndex) {
                const double wetDepth = workspace.edgeWetDepthsMeters[edgeIndex];
                const double edgeDensity = workspace.edgeDensitiesKilogramsPerCubicMeter[edgeIndex];
                const double edgeGravity = tileGravity[edgeIndex - tileBegin];
                if (!(wetDepth > 0.0) || !(edgeDensity > 0.0) || !(edgeGravity > 0.0)) {
                    workspace.edgeDragFactors[edgeIndex] = 0.0;
                    workspace.edgeConductivitiesCubicMetersPerSecond[edgeIndex] = 0.0;
                    workspace.edgeMatrixWeightsSquareMeters[edgeIndex] = 0.0;
                    workspace.edgeExplicitDischargesSquareMetersPerSecond[edgeIndex] = 0.0;
                    continue;
                }
                const auto& edge = edgesData[edgeIndex];
                const double effectiveDepth = std::max(wetDepth, configuration.minimumMobileDepthMeters);
                const double inverseDepthSquared = 1.0 / (effectiveDepth * effectiveDepth);
                const double kinematicViscosity = workspace.edgeViscositiesPascalSeconds[edgeIndex] / edgeDensity;
                const double previousDischarge = previousDischarges[edgeIndex];
                const double dragRate =
                    (3.0 * kinematicViscosity + configuration.turbulentDragCoefficient * std::abs(previousDischarge)) *
                    inverseDepthSquared;
                const double dragProduct = stepDurationSeconds * dragRate;
                const double dragFactor =
                    (!std::isfinite(dragProduct) || dragProduct > 1.0e100) ? 0.0 : (1.0 / (1.0 + dragProduct));
                double conductivity = dragFactor * stepDurationSeconds * edgeGravity * wetDepth;
                double matrixWeight = implicitThetaSquared * stepDurationSeconds *
                                      (edge.edgeLengthMeters / edge.centerDistanceMeters) * conductivity;
                const double minimumArea =
                    std::min(cellAreasData[edge.firstCellIndex], cellAreasData[edge.secondCellIndex]);
                const double maximumMatrixWeight = 1.0e8 * minimumArea;
                if (matrixWeight > maximumMatrixWeight) {
                    conductivity *= (maximumMatrixWeight / matrixWeight);
                    matrixWeight = maximumMatrixWeight;
                }
                workspace.edgeDragFactors[edgeIndex] = dragFactor;
                workspace.edgeConductivitiesCubicMetersPerSecond[edgeIndex] = conductivity;
                workspace.edgeMatrixWeightsSquareMeters[edgeIndex] = matrixWeight;
                const double explicitDischarge =
                    dragFactor * previousDischarge -
                    conductivity * ((initialHeads[edge.secondCellIndex] - initialHeads[edge.firstCellIndex]) /
                                    edge.centerDistanceMeters);
                workspace.edgeExplicitDischargesSquareMetersPerSecond[edgeIndex] =
                    implicitTheta < 1.0
                        ? (implicitTheta * explicitDischarge + (1.0 - implicitTheta) * previousDischarge)
                        : explicitDischarge;
            }
        }
    });

    const std::size_t totalIncidences = graph.cellEdgeIndices.size();
    detail::ensureCachedCompressedTopology(graph, workspace, workQueue);
    workspace.diagonalEntriesSquareMeters.resize(cellCount);
    workspace.rightHandSideCubicMeters.resize(cellCount);
    workspace.compressedNeighborWeights.resize(totalIncidences);

    const auto* edgeWeightsData = workspace.edgeMatrixWeightsSquareMeters.data();
    const auto* explicitDischargesData = workspace.edgeExplicitDischargesSquareMetersPerSecond.data();
    const auto* offsetsData = graph.cellEdgeOffsets.data();
    const auto* edgeIndicesData = graph.cellEdgeIndices.data();
    const auto* edgeSignsData = graph.cellEdgeSigns.data();
    const auto* sortedEdgeIndicesData = workspace.compressedSortedEdgeIndices.data();
    const double* boundaryRelaxations = cellStructureOfArrays.boundaryRelaxationRatePerSecond.data();
    const double* boundaryHeads = cellStructureOfArrays.boundaryPrescribedHeadMeters.data();

    // Pass 3 (Cell Matrix): reads strictly from 64B-aligned cell SoA (zero 200B AoS reads).
    dispatchSurfaceFlowChunks(cellCount, parallelCellChunkSize, workQueue, [&](std::size_t chunkIndex) {
        const std::size_t begin = chunkIndex * parallelCellChunkSize;
        const std::size_t end = std::min(begin + parallelCellChunkSize, cellCount);
        for (std::size_t cellIndex = begin; cellIndex < end; ++cellIndex) {
            const double area = cellAreasData[cellIndex];
            const double relaxationRate = boundaryRelaxations[cellIndex];
            const bool activeBoundary = relaxationRate > 0.0 && (mobileDepths[cellIndex] > 0.0 ||
                                                                 boundaryHeads[cellIndex] > bedElevations[cellIndex]);
            const double relaxation = activeBoundary ? relaxationRate : 0.0;
            double diagonal = area * (1.0 + stepDurationSeconds * relaxation);
            double rightHandSide =
                activeBoundary
                    ? (-area * stepDurationSeconds * relaxation * (initialHeads[cellIndex] - boundaryHeads[cellIndex]))
                    : 0.0;
            const std::uint32_t incidenceBegin = offsetsData[cellIndex];
            const std::uint32_t incidenceEnd = offsetsData[cellIndex + 1U];
            for (std::uint32_t incidence = incidenceBegin; incidence < incidenceEnd; ++incidence) {
                const std::uint32_t edgeIndex = edgeIndicesData[incidence];
                const double sign = static_cast<double>(edgeSignsData[incidence]);
                diagonal += edgeWeightsData[edgeIndex];
                rightHandSide -= stepDurationSeconds * sign * edgesData[edgeIndex].edgeLengthMeters *
                                 explicitDischargesData[edgeIndex];
                workspace.compressedNeighborWeights[incidence] = edgeWeightsData[sortedEdgeIndicesData[incidence]];
            }
            workspace.diagonalEntriesSquareMeters[cellIndex] = diagonal;
            workspace.rightHandSideCubicMeters[cellIndex] = rightHandSide;
        }
    });
    workspace.hasPreparedCompressedMatrix = true;
}

} // namespace derivean::simulation::surfaceFlow
