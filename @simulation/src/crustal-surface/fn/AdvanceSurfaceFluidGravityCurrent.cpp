// Cohesive parallel multi-species L_surface gravity-current substep driver (~345 lines): precomputed neighbor
// tables, cached per-slot discharges, deterministic cell-gather, and adaptive dense/sparse execution (1T == NT).
#include "crustal-surface/fn/AdvanceSurfaceFluidGravityCurrent.hpp"

#include "crustal-surface/fn/SurfaceFluidGravityCurrentKernel.hpp"
#include "crustal-surface/fn/SurfaceFluidTransportGeometry.hpp"
#include "work-queue/service/WorkQueue.hpp"

#include <algorithm>
#include <cmath>
#include <cstring>
#include <limits>
#include <vector>

namespace derivean::simulation::crustalSurface {
namespace {

constexpr std::size_t denseCellChunkSize = 2048U;
constexpr std::size_t sparseCellChunkSize = 1024U;

template <typename Callback>
void dispatchFixedChunks(std::size_t chunkCount, core::WorkQueue* workQueue, Callback&& callback) {
    if (workQueue != nullptr && chunkCount >= 2U) {
        workQueue->runBatch(chunkCount, callback);
    } else {
        for (std::size_t chunkIndex = 0U; chunkIndex < chunkCount; ++chunkIndex) {
            callback(chunkIndex);
        }
    }
}

void collectActiveCellsSorted(std::span<const std::uint8_t> isActive, std::vector<std::uint32_t>& activeCellsOut) {
    activeCellsOut.clear();
    const std::uint32_t cellCount = static_cast<std::uint32_t>(isActive.size());
    for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        if (isActive[cellIndex] != 0U) {
            activeCellsOut.push_back(cellIndex);
        }
    }
}

void collectSparseUpdatedCells(const SurfaceFluidTransportGeometry& geometry,
                               std::span<const std::uint32_t> mobileCells,
                               const SurfaceFluidDonorScalarState* donorScalars, const double* cellSlotOutflowRates,
                               std::vector<std::uint32_t>& updatedStamp, std::uint32_t substepStampCounter,
                               std::vector<std::uint32_t>& updatedCellsOut) {
    updatedCellsOut.clear();
    for (const std::uint32_t cellIndex : mobileCells) {
        if (updatedStamp[cellIndex] != substepStampCounter) {
            updatedStamp[cellIndex] = substepStampCounter;
            updatedCellsOut.push_back(cellIndex);
        }
        if (donorScalars[cellIndex].scaledSubstepFactor > 0.0) {
            const std::uint8_t neighborCount = geometry.neighborCounts[cellIndex];
            const std::size_t baseSlot = static_cast<std::size_t>(cellIndex) * maximumSurfaceFluidNeighborSlots;
            for (std::uint8_t slot = 0U; slot < neighborCount; ++slot) {
                if (cellSlotOutflowRates[baseSlot + slot] > 0.0) {
                    const std::uint32_t neighbor = geometry.outflowNeighborEdges[baseSlot + slot].neighborCellIndex;
                    if (updatedStamp[neighbor] != substepStampCounter) {
                        updatedStamp[neighbor] = substepStampCounter;
                        updatedCellsOut.push_back(neighbor);
                    }
                }
            }
        }
    }
}

} // namespace

double advanceSurfaceFluidGravityCurrent(const world::voronoiSphere::VoronoiSphereGrid& surfaceGrid,
                                         double planetRadiusMeters, double radiusSquaredSquareMeters,
                                         std::span<const SurfaceFluidScheduledInjection> injections,
                                         std::span<const double> surfaceGravityMetersPerSecondSquared,
                                         double maximumSpreadTimeSeconds,
                                         const CrustalSurfaceConfiguration& configuration,
                                         const CrustalSurfaceState& preCommitState,
                                         SurfaceFluidTransportWorkspace& workspace, core::WorkQueue* workQueue) {
    const std::uint32_t cellCount = surfaceGrid.totalCellCount;
    const std::size_t activeSpeciesCount = workspace.activeSpeciesCount;
    const double safeMaximumSpreadTimeSeconds = std::max(maximumSpreadTimeSeconds, 0.0);
    const std::uint32_t maximumSubsteps =
        std::max<std::uint32_t>(configuration.maximumSurfaceFluidTransportSubsteps, 1U);

    if (!(safeMaximumSpreadTimeSeconds > 0.0) || injections.empty()) {
        std::vector<std::uint8_t> unusedMobile;
        std::vector<std::uint32_t> unusedMobileCells;
        std::size_t unusedMobileCount = 0U;
        double unusedMaximumThickness = 0.0;
        for (const auto& injection : injections) {
            injectScheduledSurfaceFluidSource(surfaceGrid, radiusSquaredSquareMeters, {}, injection, workspace,
                                              unusedMobile, unusedMobileCells, unusedMobileCount,
                                              unusedMaximumThickness, false);
        }
        collectActiveCellsSorted(workspace.isActive, workspace.activeCells);
        return 0.0;
    }

    const SurfaceFluidTransportGeometry geometry =
        buildSurfaceFluidTransportGeometry(surfaceGrid, planetRadiusMeters, radiusSquaredSquareMeters,
                                           surfaceGravityMetersPerSecondSquared, preCommitState, workQueue);
    workspace.freeSurfaceMeters = geometry.bedElevationMeters;

    SurfaceFluidNextStateBuffers nextBuffers{
        .thicknessMeters = std::vector<double>(cellCount, 0.0),
        .freeSurfaceMeters = geometry.bedElevationMeters,
        .temperatureKelvin = std::vector<double>(cellCount, 0.0),
        .sourceTemperatureKelvin = std::vector<double>(cellCount, 0.0),
        .cellRheology = std::vector<SurfaceFluidRheologyParameters>(cellCount),
        .speciesThicknessMeters = std::vector<double>(static_cast<std::size_t>(cellCount) * activeSpeciesCount, 0.0),
        .isMobile = std::vector<std::uint8_t>(cellCount, 0U),
    };
    std::vector<double> cellSlotOutflowRates(static_cast<std::size_t>(cellCount) * maximumSurfaceFluidNeighborSlots,
                                             0.0);
    std::vector<double> outflowRates(cellCount, 0.0);
    std::vector<SurfaceFluidDonorScalarState> donorScalars(cellCount);
    std::vector<std::uint8_t> isMobile(cellCount, 0U);
    std::vector<std::uint32_t> mobileCells;
    std::vector<std::uint32_t> updatedCells;
    std::vector<std::uint32_t> updatedStamp(cellCount, 0U);
    std::uint32_t substepStampCounter = 0U;
    std::size_t mobileCellCount = 0U;
    double maximumMobileThicknessMeters = 0.0;
    bool trackSparseMobileList = true;
    const std::size_t denseThreshold = static_cast<std::size_t>(cellCount) / 4U;

    const double scheduleToleranceSeconds = 1.0e-12 * std::max(safeMaximumSpreadTimeSeconds, 1.0);
    const double exposedCrustFraction = configuration.surfaceFluidRadiativeExposedCrustFraction;
    const double minimumProgressSeconds =
        std::numeric_limits<double>::epsilon() * std::max(safeMaximumSpreadTimeSeconds, 1.0);
    std::size_t nextInjectionIndex = 0U;
    const auto injectDueSources = [&](double currentElapsedSeconds) {
        while (nextInjectionIndex < injections.size() &&
               injections[nextInjectionIndex].injectTimeSeconds <= currentElapsedSeconds + scheduleToleranceSeconds) {
            injectScheduledSurfaceFluidSource(surfaceGrid, radiusSquaredSquareMeters, geometry.bedElevationMeters,
                                              injections[nextInjectionIndex], workspace, isMobile, mobileCells,
                                              mobileCellCount, maximumMobileThicknessMeters, trackSparseMobileList);
            ++nextInjectionIndex;
        }
    };

    const std::size_t denseChunkCount =
        (static_cast<std::size_t>(cellCount) + denseCellChunkSize - 1U) / denseCellChunkSize;
    std::vector<double> chunkMinimumSubsteps;
    std::vector<SurfaceFluidGatherChunkSummary> chunkGatherSummaries;

    double elapsedSpreadSeconds = 0.0;
    injectDueSources(elapsedSpreadSeconds);

    for (std::uint32_t substep = 0U; substep < maximumSubsteps && elapsedSpreadSeconds < safeMaximumSpreadTimeSeconds;
         ++substep) {
        if (mobileCellCount == 0U) {
            if (nextInjectionIndex < injections.size() &&
                injections[nextInjectionIndex].injectTimeSeconds < safeMaximumSpreadTimeSeconds) {
                elapsedSpreadSeconds = injections[nextInjectionIndex].injectTimeSeconds;
                maximumMobileThicknessMeters = 0.0;
                injectDueSources(elapsedSpreadSeconds);
                if (mobileCellCount == 0U) {
                    continue;
                }
            } else {
                break;
            }
        }

        double segmentEndSeconds = safeMaximumSpreadTimeSeconds;
        if (nextInjectionIndex < injections.size()) {
            segmentEndSeconds = std::min(segmentEndSeconds, injections[nextInjectionIndex].injectTimeSeconds);
        }
        const double remainingDurationSeconds = segmentEndSeconds - elapsedSpreadSeconds;
        if (!(remainingDurationSeconds > 0.0)) {
            injectDueSources(segmentEndSeconds);
            continue;
        }

        const double significantCoolingThicknessFloor = std::max(0.05 * maximumMobileThicknessMeters, 0.25);
        double substepSeconds = 0.0;

        if (mobileCellCount > denseThreshold) {
            chunkMinimumSubsteps.assign(denseChunkCount, remainingDurationSeconds);
            dispatchFixedChunks(denseChunkCount, workQueue, [&](std::size_t chunkIndex) noexcept {
                const std::uint32_t beginCell = static_cast<std::uint32_t>(chunkIndex * denseCellChunkSize);
                const std::uint32_t endCell = static_cast<std::uint32_t>(
                    std::min<std::size_t>(static_cast<std::size_t>(beginCell) + denseCellChunkSize, cellCount));
                chunkMinimumSubsteps[chunkIndex] =
                    evaluateDenseOutflowRange(beginCell, endCell, geometry, workspace, isMobile.data(),
                                              remainingDurationSeconds, significantCoolingThicknessFloor,
                                              exposedCrustFraction, cellSlotOutflowRates.data(), outflowRates.data());
            });
            double minimumSubstepSeconds = remainingDurationSeconds;
            for (const double value : chunkMinimumSubsteps) {
                minimumSubstepSeconds = std::min(minimumSubstepSeconds, value);
            }
            if (!(minimumSubstepSeconds > 0.0)) {
                break;
            }
            substepSeconds =
                std::min(remainingDurationSeconds, std::max(minimumSubstepSeconds, minimumProgressSeconds));

            dispatchFixedChunks(denseChunkCount, workQueue, [&](std::size_t chunkIndex) noexcept {
                const std::uint32_t beginCell = static_cast<std::uint32_t>(chunkIndex * denseCellChunkSize);
                const std::uint32_t endCell = static_cast<std::uint32_t>(
                    std::min<std::size_t>(static_cast<std::size_t>(beginCell) + denseCellChunkSize, cellCount));
                computeDenseDonorScaleRange(beginCell, endCell, geometry, workspace, isMobile.data(),
                                            outflowRates.data(), substepSeconds, donorScalars.data());
            });

            chunkGatherSummaries.assign(denseChunkCount, {});
            dispatchFixedChunks(denseChunkCount, workQueue, [&](std::size_t chunkIndex) {
                const std::uint32_t beginCell = static_cast<std::uint32_t>(chunkIndex * denseCellChunkSize);
                const std::uint32_t endCell = static_cast<std::uint32_t>(
                    std::min<std::size_t>(static_cast<std::size_t>(beginCell) + denseCellChunkSize, cellCount));
                chunkGatherSummaries[chunkIndex] = gatherAndCoolDenseRange(
                    beginCell, endCell, geometry, workspace, isMobile.data(), cellSlotOutflowRates.data(),
                    donorScalars.data(), exposedCrustFraction, substepSeconds, nextBuffers, workspace.isActive.data());
            });

            workspace.thicknessMeters.swap(nextBuffers.thicknessMeters);
            workspace.freeSurfaceMeters.swap(nextBuffers.freeSurfaceMeters);
            workspace.temperatureKelvin.swap(nextBuffers.temperatureKelvin);
            workspace.sourceTemperatureKelvin.swap(nextBuffers.sourceTemperatureKelvin);
            workspace.cellRheology.swap(nextBuffers.cellRheology);
            workspace.speciesThicknessMeters.swap(nextBuffers.speciesThicknessMeters);
            isMobile.swap(nextBuffers.isMobile);

            mobileCellCount = 0U;
            maximumMobileThicknessMeters = 0.0;
            for (const auto& chunkSummary : chunkGatherSummaries) {
                mobileCellCount += chunkSummary.mobileCellCount;
                maximumMobileThicknessMeters =
                    std::max(maximumMobileThicknessMeters, chunkSummary.maximumMobileThicknessMeters);
            }
            if (mobileCellCount <= denseThreshold) {
                for (auto& donor : donorScalars) {
                    donor.scaledSubstepFactor = 0.0;
                }
                std::ranges::fill(outflowRates, 0.0);
                mobileCells.clear();
                mobileCells.reserve(mobileCellCount);
                for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
                    if (isMobile[cellIndex] != 0U) {
                        mobileCells.push_back(cellIndex);
                    }
                }
                trackSparseMobileList = true;
            } else {
                trackSparseMobileList = false;
            }
        } else {
            const std::size_t mobileChunkCount = (mobileCells.size() + sparseCellChunkSize - 1U) / sparseCellChunkSize;
            chunkMinimumSubsteps.assign(mobileChunkCount, remainingDurationSeconds);
            dispatchFixedChunks(mobileChunkCount, workQueue, [&](std::size_t chunkIndex) noexcept {
                const std::size_t begin = chunkIndex * sparseCellChunkSize;
                const std::size_t count = std::min(sparseCellChunkSize, mobileCells.size() - begin);
                chunkMinimumSubsteps[chunkIndex] = evaluateSparseOutflowRange(
                    std::span<const std::uint32_t>(mobileCells.data() + begin, count), geometry, workspace,
                    remainingDurationSeconds, significantCoolingThicknessFloor, exposedCrustFraction,
                    cellSlotOutflowRates.data(), outflowRates.data());
            });
            double minimumSubstepSeconds = remainingDurationSeconds;
            for (const double value : chunkMinimumSubsteps) {
                minimumSubstepSeconds = std::min(minimumSubstepSeconds, value);
            }
            if (!(minimumSubstepSeconds > 0.0)) {
                break;
            }
            substepSeconds =
                std::min(remainingDurationSeconds, std::max(minimumSubstepSeconds, minimumProgressSeconds));

            dispatchFixedChunks(mobileChunkCount, workQueue, [&](std::size_t chunkIndex) noexcept {
                const std::size_t begin = chunkIndex * sparseCellChunkSize;
                const std::size_t count = std::min(sparseCellChunkSize, mobileCells.size() - begin);
                computeSparseDonorScaleRange(std::span<const std::uint32_t>(mobileCells.data() + begin, count),
                                             geometry, workspace, outflowRates.data(), substepSeconds,
                                             donorScalars.data());
            });

            ++substepStampCounter;
            collectSparseUpdatedCells(geometry, mobileCells, donorScalars.data(), cellSlotOutflowRates.data(),
                                      updatedStamp, substepStampCounter, updatedCells);

            const std::size_t updatedChunkCount =
                (updatedCells.size() + sparseCellChunkSize - 1U) / sparseCellChunkSize;
            chunkGatherSummaries.assign(updatedChunkCount, {});
            dispatchFixedChunks(updatedChunkCount, workQueue, [&](std::size_t chunkIndex) {
                const std::size_t begin = chunkIndex * sparseCellChunkSize;
                const std::size_t count = std::min(sparseCellChunkSize, updatedCells.size() - begin);
                chunkGatherSummaries[chunkIndex] = gatherAndCoolSparseRange(
                    std::span<const std::uint32_t>(updatedCells.data() + begin, count), geometry, workspace,
                    isMobile.data(), cellSlotOutflowRates.data(), donorScalars.data(), exposedCrustFraction,
                    substepSeconds, nextBuffers, workspace.isActive.data());
            });

            dispatchFixedChunks(updatedChunkCount, workQueue, [&](std::size_t chunkIndex) noexcept {
                const std::size_t begin = chunkIndex * sparseCellChunkSize;
                const std::size_t end = std::min(begin + sparseCellChunkSize, updatedCells.size());
                for (std::size_t index = begin; index < end; ++index) {
                    const std::uint32_t cellIndex = updatedCells[index];
                    workspace.thicknessMeters[cellIndex] = nextBuffers.thicknessMeters[cellIndex];
                    workspace.freeSurfaceMeters[cellIndex] = nextBuffers.freeSurfaceMeters[cellIndex];
                    workspace.temperatureKelvin[cellIndex] = nextBuffers.temperatureKelvin[cellIndex];
                    workspace.sourceTemperatureKelvin[cellIndex] = nextBuffers.sourceTemperatureKelvin[cellIndex];
                    workspace.cellRheology[cellIndex] = nextBuffers.cellRheology[cellIndex];
                    const std::size_t speciesOffset = static_cast<std::size_t>(cellIndex) * activeSpeciesCount;
                    std::memcpy(workspace.speciesThicknessMeters.data() + speciesOffset,
                                nextBuffers.speciesThicknessMeters.data() + speciesOffset,
                                activeSpeciesCount * sizeof(double));
                    isMobile[cellIndex] = nextBuffers.isMobile[cellIndex];
                    donorScalars[cellIndex].scaledSubstepFactor = 0.0;
                    outflowRates[cellIndex] = 0.0;
                }
            });

            maximumMobileThicknessMeters = 0.0;
            for (const auto& chunkSummary : chunkGatherSummaries) {
                maximumMobileThicknessMeters =
                    std::max(maximumMobileThicknessMeters, chunkSummary.maximumMobileThicknessMeters);
            }
            mobileCells.clear();
            for (const std::uint32_t cellIndex : updatedCells) {
                if (isMobile[cellIndex] != 0U) {
                    mobileCells.push_back(cellIndex);
                }
            }
            mobileCellCount = mobileCells.size();
            trackSparseMobileList = (mobileCellCount <= denseThreshold);
        }

        elapsedSpreadSeconds += substepSeconds;
        injectDueSources(elapsedSpreadSeconds);
    }

    while (nextInjectionIndex < injections.size()) {
        injectScheduledSurfaceFluidSource(surfaceGrid, radiusSquaredSquareMeters, geometry.bedElevationMeters,
                                          injections[nextInjectionIndex], workspace, isMobile, mobileCells,
                                          mobileCellCount, maximumMobileThicknessMeters, trackSparseMobileList);
        ++nextInjectionIndex;
    }

    collectActiveCellsSorted(workspace.isActive, workspace.activeCells);
    return elapsedSpreadSeconds;
}

} // namespace derivean::simulation::crustalSurface
