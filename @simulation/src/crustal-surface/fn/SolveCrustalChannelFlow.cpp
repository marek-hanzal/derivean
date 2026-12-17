// Cohesive implicit backward-Euler ductile crustal channel-flow solver (~731 lines): EOS brittle-ductile quadrature,
// active-set symmetric positive-definite M-matrix solved via spherical geometric multigrid PCG, and conservative
// multi-species parallel gather with exact 1T == NT determinism (Bird 1991; Clark & Royden 2000; Rey et al. 2001).
#include "crustal-surface/fn/SolveCrustalChannelFlow.hpp"

#include "crustal-surface/fn/StratigraphyMultiSpeciesInventory.hpp"
#include "matter/fn/MaterialTotals.hpp"
#include "rheology/fn/ShearViscosity.hpp"
#include "spherical-multigrid/fn/BuildScalarMultigrid.hpp"
#include "vector/fn/Vector3DoubleOperations.hpp"
#include "work-queue/service/WorkQueue.hpp"

#include <algorithm>
#include <array>
#include <bit>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <optional>
#include <vector>

namespace derivean::simulation::crustalSurface {
namespace {

constexpr std::size_t channelFlowChunkSize = 2048U;
constexpr std::uint32_t quadratureSliceCount = 6U;
constexpr double referenceChannelStrainRatePerSecond = 1.0e-15;
constexpr double poiseuilleChannelFactor = 12.0;
constexpr std::uint32_t maximumChannelActiveSetIterations = 4U;
constexpr std::uint32_t maximumChannelLinearIterations = 48U;
constexpr double channelLinearRelativeTolerance = 1.0e-6;
constexpr std::size_t maximumChannelNeighborsPerCell = 6U;

template <typename Callback>
void dispatchChannelChunks(std::size_t count, core::WorkQueue* workQueue, Callback&& callback) {
    const std::size_t chunkCount =
        std::max<std::size_t>(1U, (count + channelFlowChunkSize - 1U) / channelFlowChunkSize);
    if (workQueue != nullptr && chunkCount >= 2U) {
        workQueue->runBatch(chunkCount, [&](std::size_t chunkIndex) {
            const std::size_t begin = chunkIndex * channelFlowChunkSize;
            const std::size_t end = std::min(begin + channelFlowChunkSize, count);
            callback(chunkIndex, begin, end);
        });
    } else {
        for (std::size_t chunkIndex = 0U; chunkIndex < chunkCount; ++chunkIndex) {
            const std::size_t begin = chunkIndex * channelFlowChunkSize;
            const std::size_t end = std::min(begin + channelFlowChunkSize, count);
            callback(chunkIndex, begin, end);
        }
    }
}

[[nodiscard]] double computeDeterministicDotProduct(std::span<const double> left, std::span<const double> right,
                                                    std::vector<double>& chunkSums, core::WorkQueue* workQueue) {
    const std::size_t count = left.size();
    const std::size_t chunkCount =
        std::max<std::size_t>(1U, (count + channelFlowChunkSize - 1U) / channelFlowChunkSize);
    chunkSums.resize(chunkCount);
    dispatchChannelChunks(count, workQueue, [&](std::size_t chunkIndex, std::size_t begin, std::size_t end) noexcept {
        world::CompensatedSum localSum{};
        for (std::size_t index = begin; index < end; ++index) {
            world::accumulate(localSum, left[index] * right[index]);
        }
        chunkSums[chunkIndex] = world::combined(localSum);
    });
    world::CompensatedSum totalSum{};
    for (double value : chunkSums) {
        world::accumulate(totalSum, value);
    }
    return world::combined(totalSum);
}

void multiplyScalarMatrixParallel(const sphericalMultigrid::ScalarMatrixView& matrix, std::span<const double> input,
                                  std::span<double> output, core::WorkQueue* workQueue) {
    const double* diagonals = matrix.diagonalEntries.data();
    const std::size_t* rowOffsets = matrix.rowOffsets.data();
    const std::uint32_t* neighbors = matrix.neighborCells.data();
    const double* conductances = matrix.neighborConductances.data();
    const double* inputData = input.data();
    double* outputData = output.data();
    dispatchChannelChunks(matrix.cellCount, workQueue,
                          [&](std::size_t /*chunkIndex*/, std::size_t begin, std::size_t end) noexcept {
                              for (std::size_t row = begin; row < end; ++row) {
                                  double value = diagonals[row] * inputData[row];
                                  const std::size_t rowBegin = rowOffsets[row];
                                  const std::size_t rowEnd = rowOffsets[row + 1U];
                                  for (std::size_t slot = rowBegin; slot < rowEnd; ++slot) {
                                      value -= conductances[slot] * inputData[neighbors[slot]];
                                  }
                                  outputData[row] = value;
                              }
                          });
}

void solveSymmetricPositiveDefiniteParallel(const sphericalMultigrid::ScalarMatrixView& matrixView,
                                            std::uint32_t subdivisionLevel, std::span<const double> rightHandSide,
                                            std::span<double> solutionInOut, core::WorkQueue* workQueue) {
    const std::size_t count = matrixView.cellCount;
    std::vector<double> residual(count, 0.0);
    std::vector<double> preconditioned(count, 0.0);
    std::vector<double> searchDirection(count, 0.0);
    std::vector<double> matrixProduct(count, 0.0);
    std::vector<double> dotScratch;

    multiplyScalarMatrixParallel(matrixView, solutionInOut, matrixProduct, workQueue);
    dispatchChannelChunks(count, workQueue,
                          [&](std::size_t /*chunkIndex*/, std::size_t begin, std::size_t end) noexcept {
                              for (std::size_t index = begin; index < end; ++index) {
                                  residual[index] = rightHandSide[index] - matrixProduct[index];
                              }
                          });

    const double rightHandSideNorm =
        std::sqrt(std::max(0.0, computeDeterministicDotProduct(rightHandSide, rightHandSide, dotScratch, workQueue)));
    const double initialResidualNorm =
        std::sqrt(std::max(0.0, computeDeterministicDotProduct(residual, residual, dotScratch, workQueue)));
    if (!(rightHandSideNorm > 0.0) || initialResidualNorm <= channelLinearRelativeTolerance * rightHandSideNorm) {
        return;
    }

    std::optional<sphericalMultigrid::ScalarMultigridHierarchy> multigridHierarchy;
    sphericalMultigrid::ScalarMultigridWorkspace workspace{};
    if (subdivisionLevel >= 2U) {
        auto builtHierarchy =
            sphericalMultigrid::buildScalarMultigridHierarchy(matrixView, subdivisionLevel, 1U, workQueue);
        if (builtHierarchy) {
            multigridHierarchy = std::move(*builtHierarchy);
        }
    }

    const auto applyPreconditioner = [&](std::span<const double> input, std::span<double> output) {
        if (multigridHierarchy) {
            sphericalMultigrid::applyScalarMultigridPreconditioner(matrixView, *multigridHierarchy, input, output,
                                                                   workspace, workQueue);
            return;
        }
        dispatchChannelChunks(count, workQueue,
                              [&](std::size_t /*chunkIndex*/, std::size_t begin, std::size_t end) noexcept {
                                  for (std::size_t index = begin; index < end; ++index) {
                                      const double diagonal = matrixView.diagonalEntries[index];
                                      output[index] = diagonal > 0.0 ? (input[index] / diagonal) : 0.0;
                                  }
                              });
    };

    applyPreconditioner(residual, preconditioned);
    searchDirection = preconditioned;
    double residualDotPreconditioned = computeDeterministicDotProduct(residual, preconditioned, dotScratch, workQueue);
    const double targetResidualNorm = channelLinearRelativeTolerance * rightHandSideNorm;

    for (std::uint32_t iteration = 0U; iteration < maximumChannelLinearIterations; ++iteration) {
        if (!(residualDotPreconditioned > 0.0) || !std::isfinite(residualDotPreconditioned)) {
            break;
        }
        multiplyScalarMatrixParallel(matrixView, searchDirection, matrixProduct, workQueue);
        const double denominator =
            computeDeterministicDotProduct(searchDirection, matrixProduct, dotScratch, workQueue);
        if (!(denominator > 0.0) || !std::isfinite(denominator)) {
            break;
        }
        const double stepLength = residualDotPreconditioned / denominator;
        dispatchChannelChunks(count, workQueue,
                              [&](std::size_t /*chunkIndex*/, std::size_t begin, std::size_t end) noexcept {
                                  for (std::size_t index = begin; index < end; ++index) {
                                      solutionInOut[index] += stepLength * searchDirection[index];
                                      residual[index] -= stepLength * matrixProduct[index];
                                  }
                              });
        const double residualNorm =
            std::sqrt(std::max(0.0, computeDeterministicDotProduct(residual, residual, dotScratch, workQueue)));
        if (residualNorm <= targetResidualNorm) {
            break;
        }
        applyPreconditioner(residual, preconditioned);
        const double nextDot = computeDeterministicDotProduct(residual, preconditioned, dotScratch, workQueue);
        if (!(nextDot > 0.0) || !std::isfinite(nextDot)) {
            break;
        }
        const double directionScale = nextDot / residualDotPreconditioned;
        dispatchChannelChunks(
            count, workQueue, [&](std::size_t /*chunkIndex*/, std::size_t begin, std::size_t end) noexcept {
                for (std::size_t index = begin; index < end; ++index) {
                    searchDirection[index] = preconditioned[index] + directionScale * searchDirection[index];
                }
            });
        residualDotPreconditioned = nextDot;
    }
}

struct IncomingChannelFlux {
    std::uint32_t donorCellIndex = 0U;
    double crustVolumeCubicMeters = 0.0;
};

void applyConservativeChannelLayerTransfer(std::uint32_t cellCount, std::uint32_t layerIndex,
                                           std::span<const double> inverseCellAreas,
                                           std::span<const double> donorOutflowFractions,
                                           std::span<const std::uint8_t> incomingCounts,
                                           std::span<const IncomingChannelFlux> incomingFluxes,
                                           std::span<const double> donorMobileThicknesses,
                                           CrustalSurfaceState& stateInOut, core::WorkQueue* workQueue) {
    StratigraphyLayerSnapshot snapshot{};
    captureStratigraphyLayerSnapshot(stateInOut, layerIndex, snapshot, workQueue);

    const std::size_t chunkCount = std::max<std::size_t>(
        1U, (static_cast<std::size_t>(cellCount) + channelFlowChunkSize - 1U) / channelFlowChunkSize);
    std::vector<StratigraphyChunkInventory> chunkInventories(chunkCount);

    dispatchChannelChunks(cellCount, workQueue, [&](std::size_t chunkIndex, std::size_t begin, std::size_t end) {
        auto& localChunk = chunkInventories[chunkIndex];
        std::array<double, maximumIndexedSpeciesKey> speciesThicknessByKey{};

        for (std::size_t cellIndex = begin; cellIndex < end; ++cellIndex) {
            const auto currentCell = static_cast<std::uint32_t>(cellIndex);
            const std::uint32_t priorSlot = snapshot.priorInventorySlots.empty()
                                                ? invalidStratigraphyInventorySlot
                                                : snapshot.priorInventorySlots[currentCell];
            const auto preservePrior = [&]() {
                if (priorSlot != invalidStratigraphyInventorySlot &&
                    priorSlot + 1U < snapshot.priorInventory.entryOffsets.size()) {
                    const std::uint32_t beginOffset = snapshot.priorInventory.entryOffsets[priorSlot];
                    const std::uint32_t endOffset = snapshot.priorInventory.entryOffsets[priorSlot + 1U];
                    if (endOffset > beginOffset) {
                        localChunk.cellIndices.push_back(currentCell);
                        localChunk.entryCounts.push_back(endOffset - beginOffset);
                        localChunk.speciesEntries.insert(localChunk.speciesEntries.end(),
                                                         snapshot.priorInventory.speciesEntries.begin() + beginOffset,
                                                         snapshot.priorInventory.speciesEntries.begin() + endOffset);
                    }
                }
            };

            const double outflowFraction = donorOutflowFractions[currentCell];
            const std::uint8_t incomingCount = incomingCounts[currentCell];
            if (!(outflowFraction > 0.0) && incomingCount == 0U) {
                preservePrior();
                continue;
            }

            const double priorCellThickness =
                std::max(static_cast<double>(snapshot.priorThicknessMeters[currentCell]), 0.0);
            const double retainedThickness = priorCellThickness * std::clamp(1.0 - outflowFraction, 0.0, 1.0);
            std::uint32_t activeMask = 0U;
            if (retainedThickness > 0.0) {
                accumulateSnapshotLayerSpecies(snapshot, currentCell, priorCellThickness, retainedThickness,
                                               speciesThicknessByKey, activeMask);
            }

            const double inverseArea = inverseCellAreas[currentCell];
            const IncomingChannelFlux* incoming = incomingFluxes.data() + cellIndex * maximumChannelNeighborsPerCell;
            for (std::uint8_t slot = 0U; slot < incomingCount; ++slot) {
                const std::uint32_t donorCell = incoming[slot].donorCellIndex;
                const double donorTotalMobile = donorMobileThicknesses[donorCell];
                const double donorLayerThickness =
                    std::max(static_cast<double>(snapshot.priorThicknessMeters[donorCell]), 0.0);
                if (!(donorTotalMobile > 0.0) || !(donorLayerThickness > 0.0)) {
                    continue;
                }
                const double layerShare = donorLayerThickness / donorTotalMobile;
                const double incomingThickness = (incoming[slot].crustVolumeCubicMeters * layerShare) * inverseArea;
                if (incomingThickness > 0.0) {
                    accumulateSnapshotLayerSpecies(snapshot, donorCell, donorLayerThickness, incomingThickness,
                                                   speciesThicknessByKey, activeMask);
                }
            }

            commitActiveSpeciesMaskToChunk(stateInOut, layerIndex, currentCell, speciesThicknessByKey, activeMask,
                                           localChunk);
        }
    });

    assembleStratigraphyChunkInventories(stateInOut.layerMultiSpeciesInventories[layerIndex], chunkInventories,
                                         workQueue);
}

} // namespace

CrustalChannelFlowSummary solveImplicitCrustalChannelFlow(const world::voronoiSphere::VoronoiSphereGrid& surfaceGrid,
                                                          const SpeciesPropertyLookup& lookup,
                                                          const StratigraphyEvolutionInputs& inputs,
                                                          double durationSeconds, CrustalSurfaceState& stateInOut,
                                                          core::WorkQueue* workQueue) {
    CrustalChannelFlowSummary summary{};
    const std::uint32_t cellCount = surfaceGrid.totalCellCount;
    const std::size_t edgeCount = surfaceGrid.edges.size();
    if (!(durationSeconds > 0.0) || cellCount <= 1U || edgeCount == 0U ||
        inputs.surfaceGravityMetersPerSecondSquared.size() != cellCount ||
        inputs.lithosphereThicknessMeters.size() != cellCount ||
        inputs.upperMantleTemperatureKelvin.size() != cellCount ||
        inputs.upperMantleDensityKilogramsPerCubicMeter.size() != cellCount) {
        return summary;
    }

    const double planetRadiusMeters = std::max(stateInOut.planetRadiusMeters, 1.0);
    const double radiusSquared = planetRadiusMeters * planetRadiusMeters;

    std::vector<double> cellAreas(cellCount, 0.0);
    std::vector<double> inverseCellAreas(cellCount, 0.0);
    std::vector<double> airyElevations(cellCount, 0.0);
    std::vector<double> mobileThicknesses(cellCount, 0.0);
    std::vector<double> crustalDensities(cellCount, lookup.defaultMantleDensityKilogramsPerCubicMeter);
    std::vector<double> buoyancyContrasts(cellCount, 0.0);
    std::vector<double> ductileChannelThicknesses(cellCount, 0.0);
    std::vector<double> ductileInverseViscositySums(cellCount, 0.0);
    std::vector<double> columnYieldStresses(cellCount, 5.0e8);

    const auto& lowerCells = stateInOut.layerMultiSpeciesInventories[lowerCrustLayerIndex].cellIndices;
    const auto& upperCells = stateInOut.layerMultiSpeciesInventories[upperCrustLayerIndex].cellIndices;
    const auto& capCells = stateInOut.layerMultiSpeciesInventories[surfaceCapLayerIndex].cellIndices;

    // Pass 1: Evaluate local Airy elevation, EOS ductile lower-crustal channel thickness & harmonic viscosity,
    // and brittle-ductile crustal yield stress across each cell.
    dispatchChannelChunks(
        cellCount, workQueue, [&](std::size_t /*chunkIndex*/, std::size_t begin, std::size_t end) noexcept {
            std::size_t lowerCursor =
                findStratigraphyInventoryCursorStart(lowerCells, static_cast<std::uint32_t>(begin));
            std::size_t upperCursor =
                findStratigraphyInventoryCursorStart(upperCells, static_cast<std::uint32_t>(begin));
            std::size_t capCursor = findStratigraphyInventoryCursorStart(capCells, static_cast<std::uint32_t>(begin));

            for (std::size_t index = begin; index < end; ++index) {
                const auto currentCell = static_cast<std::uint32_t>(index);
                const double area = radiusSquared * surfaceGrid.cellSolidAnglesSteradians[currentCell];
                cellAreas[currentCell] = area;
                inverseCellAreas[currentCell] = area > 0.0 ? (1.0 / area) : 0.0;

                const double lowerThickness = std::max(
                    static_cast<double>(stateInOut.layerThicknessMeters[lowerCrustLayerIndex][currentCell]), 0.0);
                const double upperThickness = std::max(
                    static_cast<double>(stateInOut.layerThicknessMeters[upperCrustLayerIndex][currentCell]), 0.0);
                const double capThickness = std::max(
                    static_cast<double>(stateInOut.layerThicknessMeters[surfaceCapLayerIndex][currentCell]), 0.0);

                const std::uint32_t lowerSlot =
                    lowerThickness > 0.0 ? advanceStratigraphyInventoryCursor(lowerCells, lowerCursor, currentCell)
                                         : invalidStratigraphyInventorySlot;
                const std::uint32_t upperSlot =
                    upperThickness > 0.0 ? advanceStratigraphyInventoryCursor(upperCells, upperCursor, currentCell)
                                         : invalidStratigraphyInventorySlot;
                const std::uint32_t capSlot = capThickness > 0.0
                                                  ? advanceStratigraphyInventoryCursor(capCells, capCursor, currentCell)
                                                  : invalidStratigraphyInventorySlot;

                const double mantleDensity =
                    std::max(inputs.upperMantleDensityKilogramsPerCubicMeter[currentCell], 1.0);
                const double lowerDensity =
                    lowerThickness > 0.0 ? computeLayerDensityKilogramsPerCubicMeterWithSlot(
                                               stateInOut, lookup, lowerCrustLayerIndex, currentCell, lowerSlot, true)
                                         : mantleDensity;
                const double upperDensity =
                    upperThickness > 0.0 ? computeLayerDensityKilogramsPerCubicMeterWithSlot(
                                               stateInOut, lookup, upperCrustLayerIndex, currentCell, upperSlot, true)
                                         : mantleDensity;
                const double capDensity =
                    capThickness > 0.0 ? computeLayerDensityKilogramsPerCubicMeterWithSlot(
                                             stateInOut, lookup, surfaceCapLayerIndex, currentCell, capSlot, true)
                                       : mantleDensity;

                const double totalThickness = lowerThickness + upperThickness + capThickness;
                const double mobileThickness = lowerThickness + upperThickness;
                mobileThicknesses[currentCell] = mobileThickness;

                const double mobileAiry = ((mantleDensity - lowerDensity) / mantleDensity) * lowerThickness +
                                          ((mantleDensity - upperDensity) / mantleDensity) * upperThickness;
                const double capAiry = ((mantleDensity - capDensity) / mantleDensity) * capThickness;
                airyElevations[currentCell] = mobileAiry + capAiry;

                if (totalThickness > 1.0) {
                    crustalDensities[currentCell] =
                        (lowerThickness * lowerDensity + upperThickness * upperDensity + capThickness * capDensity) /
                        totalThickness;
                }
                buoyancyContrasts[currentCell] =
                    mobileThickness > 1.0 ? std::clamp(mobileAiry / mobileThickness, 0.0, 0.5) : 0.0;

                const double gravity = std::max(inputs.surfaceGravityMetersPerSecondSquared[currentCell], 0.0);
                if (!(mobileThickness > 1000.0) || !(gravity > 0.0)) {
                    continue;
                }

                const double skinTemperature =
                    std::max(static_cast<double>(stateInOut.surfaceSkinTemperatureKelvin[currentCell]), 100.0);
                const double mantleTemperature =
                    std::max(inputs.upperMantleTemperatureKelvin[currentCell], skinTemperature);
                const double lithosphereThickness = std::max(inputs.lithosphereThicknessMeters[currentCell], 1000.0);
                const double asthenosphereViscosity =
                    currentCell < inputs.asthenosphereViscosityPascalSeconds.size()
                        ? std::max(inputs.asthenosphereViscosityPascalSeconds[currentCell], 1.0e17)
                        : 1.0e19;

                const auto resolveLayerEquation =
                    [&](std::uint32_t layerIndex) noexcept -> const thermodynamics::MaterialEquationOfState* {
                    const std::uint8_t primaryKey = stateInOut.layerPrimarySpeciesKeys[layerIndex][currentCell];
                    if (primaryKey < maximumIndexedSpeciesKey && lookup.equations[primaryKey] != nullptr) {
                        return lookup.equations[primaryKey];
                    }
                    return (lookup.defaultMantleSpeciesKey < maximumIndexedSpeciesKey)
                               ? lookup.equations[lookup.defaultMantleSpeciesKey]
                               : nullptr;
                };

                const double sliceThickness = totalThickness / static_cast<double>(quadratureSliceCount);
                double pressurePascals = 0.0;
                double integratedStrength = 0.0;
                double channelThickness = 0.0;
                double inverseViscosityIntegral = 0.0;

                for (std::uint32_t sliceIndex = 0U; sliceIndex < quadratureSliceCount; ++sliceIndex) {
                    const double depthMeters = (static_cast<double>(sliceIndex) + 0.5) * sliceThickness;
                    std::uint32_t sliceLayer = lowerCrustLayerIndex;
                    double sliceDensity = lowerDensity;
                    if (depthMeters < capThickness) {
                        sliceLayer = surfaceCapLayerIndex;
                        sliceDensity = capDensity;
                    } else if (depthMeters < capThickness + upperThickness) {
                        sliceLayer = upperCrustLayerIndex;
                        sliceDensity = upperDensity;
                    }
                    const double midpointPressure = pressurePascals + 0.5 * sliceDensity * gravity * sliceThickness;
                    pressurePascals += sliceDensity * gravity * sliceThickness;

                    const double depthFraction = std::clamp(depthMeters / lithosphereThickness, 0.0, 1.0);
                    const double localTemperature =
                        skinTemperature + depthFraction * (mantleTemperature - skinTemperature);

                    const auto* equation = resolveLayerEquation(sliceLayer);
                    if (equation == nullptr) {
                        continue;
                    }
                    const double brittleStress =
                        equation->cohesionPascals + equation->internalFrictionCoefficient * midpointPressure;
                    const double creepViscosity = std::max(rheology::computeSolidCreepViscosityFromEquationOfState(
                                                               *equation, midpointPressure, localTemperature),
                                                           asthenosphereViscosity);
                    const double ductileStress = 2.0 * creepViscosity * referenceChannelStrainRatePerSecond;
                    integratedStrength += std::min(brittleStress, ductileStress) * sliceThickness;
                    if (ductileStress < brittleStress) {
                        channelThickness += sliceThickness;
                        inverseViscosityIntegral += sliceThickness / creepViscosity;
                    }
                }

                columnYieldStresses[currentCell] = std::max(1.0e6, integratedStrength / totalThickness);
                ductileChannelThicknesses[currentCell] = channelThickness;
                ductileInverseViscositySums[currentCell] = inverseViscosityIntegral;
            }
        });

    // Global area-weighted mean Airy elevation to evaluate each column's excess GPE height above planetary mean.
    world::CompensatedSum weightedAirySum{};
    world::CompensatedSum totalAreaSum{};
    for (std::uint32_t currentCell = 0U; currentCell < cellCount; ++currentCell) {
        world::accumulate(weightedAirySum, cellAreas[currentCell] * airyElevations[currentCell]);
        world::accumulate(totalAreaSum, cellAreas[currentCell]);
    }
    const double totalArea = world::combined(totalAreaSum);
    const double meanAiryElevation = totalArea > 0.0 ? (world::combined(weightedAirySum) / totalArea) : 0.0;

    std::vector<double> currentOffsets(cellCount, 0.0);
    for (std::uint32_t currentCell = 0U; currentCell < cellCount; ++currentCell) {
        currentOffsets[currentCell] = airyElevations[currentCell] - meanAiryElevation;
    }

    // Pass 2: Evaluate per-edge Poiseuille channel-flow conductance and Bingham yield height (Rey et al. 2001).
    std::vector<double> edgeConductances(edgeCount, 0.0);
    std::vector<double> edgeYieldHeights(edgeCount, 1.0e9);
    bool anyPotentiallyActiveEdge = false;
    for (std::size_t edgeIndex = 0U; edgeIndex < edgeCount; ++edgeIndex) {
        const auto& edge = surfaceGrid.edges[edgeIndex];
        const std::uint32_t first = edge.firstCellIndex;
        const std::uint32_t second = edge.secondCellIndex;
        const double edgeChannelThickness =
            0.5 * (ductileChannelThicknesses[first] + ductileChannelThicknesses[second]);
        const double edgeInverseViscositySum =
            0.5 * (ductileInverseViscositySums[first] + ductileInverseViscositySums[second]);
        if (!(edgeChannelThickness > 100.0) || !(edgeInverseViscositySum > 0.0)) {
            continue;
        }
        const double edgeViscosity = edgeChannelThickness / edgeInverseViscositySum;
        const double edgeDensity = 0.5 * (crustalDensities[first] + crustalDensities[second]);
        const double edgeGravity = 0.5 * (inputs.surfaceGravityMetersPerSecondSquared[first] +
                                          inputs.surfaceGravityMetersPerSecondSquared[second]);
        const double edgeBuoyancy = std::max(0.05, 0.5 * (buoyancyContrasts[first] + buoyancyContrasts[second]));
        const double centerArc = edge.centerArcRadians > 0.0
                                     ? edge.centerArcRadians
                                     : std::acos(std::clamp(core::computeDotProduct(surfaceGrid.cellDirections[first],
                                                                                    surfaceGrid.cellDirections[second]),
                                                            -1.0, 1.0));
        if (!(centerArc > 0.0) || !(edge.edgeArcRadians > 0.0)) {
            continue;
        }
        const double geometryRatio = edge.edgeArcRadians / centerArc;
        // Exact Bird (1991) / Clark & Royden (2000) Poiseuille lower-crustal channel conductance G_e [m^2].
        const double conductance = durationSeconds *
                                   ((edgeDensity * edgeGravity * edgeBuoyancy * edgeChannelThickness *
                                     edgeChannelThickness * edgeChannelThickness) /
                                    (poiseuilleChannelFactor * edgeViscosity)) *
                                   geometryRatio;
        if (!(conductance > 1.0)) {
            continue;
        }

        const std::uint32_t higherCell = (currentOffsets[first] >= currentOffsets[second]) ? first : second;
        const double stressPerMeter = std::max(edgeDensity * edgeGravity, 1.0);
        const double baseYieldHeight =
            (0.5 * (columnYieldStresses[first] + columnYieldStresses[second])) / stressPerMeter;
        // Rey, Vanderhaeghe & Teyssier (2001) / Molnar & Lyon-Caen (1988): normal 35-45 km continents (+2-4.5 km) and
        // cold 4 km mountains remain confined by their brittle upper-crustal lid (ratio < 1.65 -> zero pancaking);
        // once collisional orogenic thickening drives a warm welt above ~55-70 km (+6-9 km, ratio > 1.65), GPE stress
        // overcomes lid confinement and activates smooth Poiseuille lower-crustal plateau spreading.
        const double columnGravitationalPotentialStress = stressPerMeter * std::max(0.0, currentOffsets[higherCell]);
        const double higherYieldStress = std::max(columnYieldStresses[higherCell], 1.0e6);
        const double gravitationalStressToStrengthRatio = columnGravitationalPotentialStress / higherYieldStress;
        const double lidConfinementFactor =
            std::clamp(1.0 - (gravitationalStressToStrengthRatio - 1.65) / 0.65, 0.0, 1.0);
        const double yieldHeight = baseYieldHeight * lidConfinementFactor;

        edgeConductances[edgeIndex] = conductance;
        edgeYieldHeights[edgeIndex] = yieldHeight;
        if (std::abs(currentOffsets[first] - currentOffsets[second]) > yieldHeight) {
            anyPotentiallyActiveEdge = true;
        }
    }

    if (!anyPotentiallyActiveEdge) {
        return summary;
    }

    // Build canonical sorted CSR adjacency for spherical geometric multigrid PCG.
    std::vector<std::size_t> rowOffsets(static_cast<std::size_t>(cellCount) + 1U, 0U);
    for (std::uint32_t currentCell = 0U; currentCell < cellCount; ++currentCell) {
        rowOffsets[currentCell + 1U] = rowOffsets[currentCell] + surfaceGrid.cellPolygonVertexCounts[currentCell];
    }
    const std::size_t entryCount = rowOffsets.back();
    std::vector<std::uint32_t> neighborCells(entryCount, 0U);
    std::vector<std::uint32_t> neighborEdgeIndices(entryCount, 0U);

    struct NeighborEdgeSlot {
        std::uint32_t neighborCell = 0U;
        std::uint32_t edgeIndex = 0U;
    };

    std::array<NeighborEdgeSlot, maximumChannelNeighborsPerCell> sortedNeighbors{};
    for (std::uint32_t currentCell = 0U; currentCell < cellCount; ++currentCell) {
        const std::size_t begin = rowOffsets[currentCell];
        const std::uint8_t neighborCount = surfaceGrid.cellPolygonVertexCounts[currentCell];
        for (std::uint8_t slot = 0U; slot < neighborCount; ++slot) {
            const std::uint32_t edgeIndex = surfaceGrid.cellIncidentEdgeIndices[currentCell][slot];
            const auto& edge = surfaceGrid.edges[edgeIndex];
            sortedNeighbors[slot] = NeighborEdgeSlot{
                .neighborCell = (edge.firstCellIndex == currentCell) ? edge.secondCellIndex : edge.firstCellIndex,
                .edgeIndex = edgeIndex,
            };
        }
        std::sort(sortedNeighbors.begin(), sortedNeighbors.begin() + neighborCount,
                  [](const NeighborEdgeSlot& left, const NeighborEdgeSlot& right) noexcept {
                      return left.neighborCell < right.neighborCell;
                  });
        for (std::uint8_t slot = 0U; slot < neighborCount; ++slot) {
            neighborCells[begin + slot] = sortedNeighbors[slot].neighborCell;
            neighborEdgeIndices[begin + slot] = sortedNeighbors[slot].edgeIndex;
        }
    }

    const std::vector<double> initialOffsets = currentOffsets;
    std::vector<std::int8_t> activeSigns(edgeCount, 0);
    std::vector<std::int8_t> previousActiveSigns(edgeCount, 0);
    std::vector<double> diagonalEntries(cellCount, 0.0);
    std::vector<double> neighborConductances(entryCount, 0.0);
    std::vector<double> rightHandSide(cellCount, 0.0);

    for (std::uint32_t activeIteration = 0U; activeIteration < maximumChannelActiveSetIterations; ++activeIteration) {
        std::uint32_t activeCount = 0U;
        for (std::size_t edgeIndex = 0U; edgeIndex < edgeCount; ++edgeIndex) {
            if (!(edgeConductances[edgeIndex] > 0.0)) {
                activeSigns[edgeIndex] = 0;
                continue;
            }
            const auto& edge = surfaceGrid.edges[edgeIndex];
            const double difference = currentOffsets[edge.firstCellIndex] - currentOffsets[edge.secondCellIndex];
            if (std::abs(difference) > edgeYieldHeights[edgeIndex]) {
                activeSigns[edgeIndex] = difference >= 0.0 ? 1 : -1;
                ++activeCount;
            } else {
                activeSigns[edgeIndex] = 0;
            }
        }
        summary.activeEdgeCount = activeCount;
        summary.activeSetIterationsCompleted = activeIteration + 1U;
        if (activeIteration > 0U && activeSigns == previousActiveSigns) {
            break;
        }
        previousActiveSigns = activeSigns;
        if (activeCount == 0U) {
            currentOffsets = initialOffsets;
            break;
        }

        dispatchChannelChunks(
            cellCount, workQueue, [&](std::size_t /*chunkIndex*/, std::size_t begin, std::size_t end) noexcept {
                for (std::size_t cellIndex = begin; cellIndex < end; ++cellIndex) {
                    const auto currentCell = static_cast<std::uint32_t>(cellIndex);
                    const std::size_t rowBegin = rowOffsets[currentCell];
                    const std::size_t rowEnd = rowOffsets[currentCell + 1U];
                    double conductanceSum = 0.0;
                    double yieldOffsetSum = 0.0;
                    for (std::size_t slot = rowBegin; slot < rowEnd; ++slot) {
                        const std::uint32_t edgeIndex = neighborEdgeIndices[slot];
                        const std::int8_t sign = activeSigns[edgeIndex];
                        if (sign == 0) {
                            neighborConductances[slot] = 0.0;
                            continue;
                        }
                        const double conductance = edgeConductances[edgeIndex];
                        neighborConductances[slot] = conductance;
                        conductanceSum += conductance;
                        const auto& edge = surfaceGrid.edges[edgeIndex];
                        const double rowSign = (edge.firstCellIndex == currentCell) ? static_cast<double>(sign)
                                                                                    : -static_cast<double>(sign);
                        yieldOffsetSum += rowSign * conductance * edgeYieldHeights[edgeIndex];
                    }
                    diagonalEntries[currentCell] = std::max(cellAreas[currentCell] + conductanceSum, 1.0);
                    rightHandSide[currentCell] = cellAreas[currentCell] * initialOffsets[currentCell] + yieldOffsetSum;
                }
            });

        const sphericalMultigrid::ScalarMatrixView matrixView{
            .cellCount = cellCount,
            .columnCount = cellCount,
            .radialLayerCount = 1U,
            .hasCentralCore = false,
            .conductanceScale = 1.0,
            .diagonalEntries = diagonalEntries,
            .rowOffsets = rowOffsets,
            .neighborCells = neighborCells,
            .neighborConductances = neighborConductances,
        };
        solveSymmetricPositiveDefiniteParallel(matrixView, surfaceGrid.subdivisionLevel, rightHandSide, currentOffsets,
                                               workQueue);
    }

    // Pass 3: Convert implicit Airy-height fluxes to donor-bounded conservative crustal volume fluxes across edges.
    std::vector<double> signedEdgeCrustVolumes(edgeCount, 0.0);
    std::vector<double> donorRequestedOutflows(cellCount, 0.0);
    for (std::size_t edgeIndex = 0U; edgeIndex < edgeCount; ++edgeIndex) {
        const std::int8_t sign = activeSigns[edgeIndex];
        if (sign == 0) {
            continue;
        }
        const auto& edge = surfaceGrid.edges[edgeIndex];
        const double directionSign = static_cast<double>(sign);
        const double excessHeight =
            directionSign * (currentOffsets[edge.firstCellIndex] - currentOffsets[edge.secondCellIndex]) -
            edgeYieldHeights[edgeIndex];
        if (!(excessHeight > 0.0)) {
            continue;
        }
        const std::uint32_t donorCell = (sign > 0) ? edge.firstCellIndex : edge.secondCellIndex;
        const double donorBuoyancy = std::max(buoyancyContrasts[donorCell], 0.05);
        const double airyFluxVolume = edgeConductances[edgeIndex] * excessHeight;
        const double crustFluxVolume = airyFluxVolume / donorBuoyancy;
        if (crustFluxVolume > 0.0) {
            signedEdgeCrustVolumes[edgeIndex] = directionSign * crustFluxVolume;
            donorRequestedOutflows[donorCell] += crustFluxVolume;
        }
    }

    std::vector<double> donorScales(cellCount, 1.0);
    std::vector<double> donorOutflowFractions(cellCount, 0.0);
    world::CompensatedSum totalTransportedVolume{};
    for (std::uint32_t currentCell = 0U; currentCell < cellCount; ++currentCell) {
        const double requested = donorRequestedOutflows[currentCell];
        if (!(requested > 0.0)) {
            continue;
        }
        const double availableVolume = mobileThicknesses[currentCell] * cellAreas[currentCell];
        const double maximumSafeOutflow = 0.85 * availableVolume;
        const double scale = (requested > maximumSafeOutflow) ? (maximumSafeOutflow / requested) : 1.0;
        donorScales[currentCell] = scale;
        const double actualOutflow = scale * requested;
        donorOutflowFractions[currentCell] =
            availableVolume > 0.0 ? std::clamp(actualOutflow / availableVolume, 0.0, 0.85) : 0.0;
        world::accumulate(totalTransportedVolume, actualOutflow);
    }

    summary.transportedCrustVolumeCubicMeters = world::combined(totalTransportedVolume);
    if (!(summary.transportedCrustVolumeCubicMeters > 0.0)) {
        return summary;
    }

    // Pack canonical incoming channel-flow stencils for lock-free deterministic parallel multi-species gather.
    std::vector<std::uint8_t> incomingCounts(cellCount, 0U);
    std::vector<IncomingChannelFlux> incomingFluxes(static_cast<std::size_t>(cellCount) *
                                                    maximumChannelNeighborsPerCell);
    dispatchChannelChunks(
        cellCount, workQueue, [&](std::size_t /*chunkIndex*/, std::size_t begin, std::size_t end) noexcept {
            for (std::size_t cellIndex = begin; cellIndex < end; ++cellIndex) {
                const auto currentCell = static_cast<std::uint32_t>(cellIndex);
                const std::uint8_t neighborCount = surfaceGrid.cellPolygonVertexCounts[currentCell];
                const std::size_t baseSlot = cellIndex * maximumChannelNeighborsPerCell;
                std::uint8_t count = 0U;
                for (std::uint8_t slot = 0U; slot < neighborCount; ++slot) {
                    const std::uint32_t edgeIndex = surfaceGrid.cellIncidentEdgeIndices[currentCell][slot];
                    const double edgeSign = static_cast<double>(surfaceGrid.cellIncidentEdgeSigns[currentCell][slot]);
                    const double outwardVolume = edgeSign * signedEdgeCrustVolumes[edgeIndex];
                    if (!(outwardVolume < 0.0)) {
                        continue;
                    }
                    const auto& edge = surfaceGrid.edges[edgeIndex];
                    const std::uint32_t donorCell =
                        (edge.firstCellIndex == currentCell) ? edge.secondCellIndex : edge.firstCellIndex;
                    const double incomingVolume = donorScales[donorCell] * (-outwardVolume);
                    if (incomingVolume > 0.0 && count < maximumChannelNeighborsPerCell) {
                        incomingFluxes[baseSlot + count] = IncomingChannelFlux{
                            .donorCellIndex = donorCell,
                            .crustVolumeCubicMeters = incomingVolume,
                        };
                        ++count;
                    }
                }
                incomingCounts[currentCell] = count;
            }
        });

    for (std::uint32_t layerIndex : {lowerCrustLayerIndex, upperCrustLayerIndex}) {
        const bool layerHasMatter =
            std::ranges::any_of(stateInOut.layerThicknessMeters[layerIndex], [](float thickness) noexcept {
                return thickness > 0.0F;
            });
        if (!layerHasMatter) {
            continue;
        }
        applyConservativeChannelLayerTransfer(cellCount, layerIndex, inverseCellAreas, donorOutflowFractions,
                                              incomingCounts, incomingFluxes, mobileThicknesses, stateInOut, workQueue);
    }

    return summary;
}

} // namespace derivean::simulation::crustalSurface
