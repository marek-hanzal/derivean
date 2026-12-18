// Cohesive per-reservoir conservative continuous-matter provenance transport (~1200 lines): owns per-layer
// (lowerCrust, upperCrust, surfaceCap, mobileSurfaceFluid) age-moment initialization, exact epoch shifting,
// ScratchArena-backed parallel flux transport (q_ij * Z_i / M_i) with zero cross-layer tag jumping, exposure-time
// significance filtering, subduction/arc splitting, petrologic exit ledgers, impact/fluid parcel redistribution, and
// exact conservation queries with zero physics feedback.
#include "crustal-surface/fn/TransportCrustalProvenance.hpp"

#include "crustal-surface/fn/StratigraphyMultiSpeciesInventory.hpp"
#include "history/service/ScratchArena.hpp"
#include "matter/fn/MaterialTotals.hpp"
#include "work-queue/service/WorkQueue.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstring>
#include <vector>

namespace derivean::simulation::crustalSurface {
namespace {

constexpr std::size_t provenanceChunkSize = 2048U;

template <typename Callback>
void dispatchProvenanceChunks(std::size_t count, core::WorkQueue* workQueue, Callback&& callback) {
    const std::size_t chunkCount = std::max<std::size_t>(1U, (count + provenanceChunkSize - 1U) / provenanceChunkSize);
    if (workQueue != nullptr && chunkCount >= 2U) {
        workQueue->runBatch(chunkCount, [&](std::size_t chunkIndex) {
            const std::size_t begin = chunkIndex * provenanceChunkSize;
            const std::size_t end = std::min(begin + provenanceChunkSize, count);
            callback(chunkIndex, begin, end);
        });
    } else {
        for (std::size_t chunkIndex = 0U; chunkIndex < chunkCount; ++chunkIndex) {
            const std::size_t begin = chunkIndex * provenanceChunkSize;
            const std::size_t end = std::min(begin + provenanceChunkSize, count);
            callback(chunkIndex, begin, end);
        }
    }
}

void shiftSingleMomentPair(double massKilograms, double epochShiftSeconds, double& firstMomentInOut,
                           double& secondMomentInOut) noexcept {
    if (!(massKilograms > 0.0)) {
        firstMomentInOut = 0.0;
        secondMomentInOut = 0.0;
        return;
    }
    const double shiftedFirstMoment = firstMomentInOut - (epochShiftSeconds * massKilograms);
    const double rawShiftedSecondMoment = secondMomentInOut - (2.0 * epochShiftSeconds * firstMomentInOut) +
                                          (epochShiftSeconds * epochShiftSeconds * massKilograms);
    const double minimumValidSecondMoment = (shiftedFirstMoment * shiftedFirstMoment) / massKilograms;
    firstMomentInOut = shiftedFirstMoment;
    secondMomentInOut = std::max(rawShiftedSecondMoment, minimumValidSecondMoment);
}

void initializeReservoirArrays(CrustalProvenanceReservoirState& reservoir, std::uint32_t cellCount,
                               double initialElapsedSeconds) {
    reservoir.extractionMassKilograms.assign(cellCount, 0.0);
    reservoir.extractionFirstTimeMomentKilogramSeconds.assign(cellCount, 0.0);
    reservoir.extractionSecondTimeMomentKilogramSecondsSquared.assign(cellCount, 0.0);
    reservoir.crystallizationFirstTimeMomentKilogramSeconds.assign(cellCount, 0.0);
    reservoir.crystallizationSecondTimeMomentKilogramSecondsSquared.assign(cellCount, 0.0);
    reservoir.lastExposureTimeSeconds.assign(cellCount, initialElapsedSeconds);
    reservoir.cohortMassesKilograms.clear();
}

void appendCohortSlotMetadata(CrustalProvenanceState& provenanceInOut) {
    provenanceInOut.subductedToMantleMassKilograms.push_back(0.0);
    provenanceInOut.delaminatedToMantleMassKilograms.push_back(0.0);
    provenanceInOut.ablatedMassKilograms.push_back(0.0);
    provenanceInOut.petrologyConvertedNonBuoyantMassKilograms.push_back(0.0);
    ++provenanceInOut.cohortCount;
}

void applyExposureUpdateOnAddition(double priorMassKilograms, double addedMassKilograms, double incomingExposureTime,
                                   double& reservoirExposureTimeInOut) noexcept {
    const double updatedMass = priorMassKilograms + addedMassKilograms;
    if (!(updatedMass > 0.0) || !(addedMassKilograms > 0.0)) {
        return;
    }
    if (!(priorMassKilograms > 0.0)) {
        reservoirExposureTimeInOut = incomingExposureTime;
    } else if ((addedMassKilograms / updatedMass) >= significantSurfaceExposureMassFraction) {
        reservoirExposureTimeInOut = std::max(reservoirExposureTimeInOut, incomingExposureTime);
    }
}

void addScaledParcelToReservoirCell(CrustalProvenanceState& provenanceInOut, std::uint32_t reservoirIndex,
                                    std::uint32_t cellIndex, double addedMass, double extractionFirst,
                                    double extractionSecond, double crystallizationFirst, double crystallizationSecond,
                                    std::span<const double> sourceCohorts, double cohortScale, bool updateExposureTime,
                                    double incomingExposureTime) noexcept {
    auto& reservoir = provenanceInOut.reservoirs[reservoirIndex];
    const double priorMass = reservoir.extractionMassKilograms[cellIndex];
    reservoir.extractionMassKilograms[cellIndex] = priorMass + addedMass;
    reservoir.extractionFirstTimeMomentKilogramSeconds[cellIndex] += extractionFirst;
    reservoir.extractionSecondTimeMomentKilogramSecondsSquared[cellIndex] += extractionSecond;
    reservoir.crystallizationFirstTimeMomentKilogramSeconds[cellIndex] += crystallizationFirst;
    reservoir.crystallizationSecondTimeMomentKilogramSecondsSquared[cellIndex] += crystallizationSecond;
    if (updateExposureTime) {
        applyExposureUpdateOnAddition(priorMass, addedMass, incomingExposureTime,
                                      reservoir.lastExposureTimeSeconds[cellIndex]);
    }
    const std::uint32_t cellCount = provenanceInOut.cellCount;
    const std::uint32_t cohortCount = provenanceInOut.cohortCount;
    for (std::uint32_t cohortIndex = 0U; cohortIndex < cohortCount && cohortIndex < sourceCohorts.size();
         ++cohortIndex) {
        const std::size_t rowOffset = static_cast<std::size_t>(cohortIndex) * cellCount;
        reservoir.cohortMassesKilograms[rowOffset + cellIndex] += cohortScale * sourceCohorts[cohortIndex];
    }
}

} // namespace

bool isCrustalProvenanceActive(const CrustalProvenanceState& provenance, std::uint32_t expectedCellCount) noexcept {
    if (expectedCellCount == 0U || provenance.cellCount != expectedCellCount) {
        return false;
    }
    const auto expectedSize = static_cast<std::size_t>(expectedCellCount);
    const std::size_t expectedCohortEntries = static_cast<std::size_t>(provenance.cohortCount) * expectedSize;
    if (provenance.extractionMassKilograms.size() != expectedSize ||
        provenance.lastExposureTimeSeconds.size() != expectedSize ||
        provenance.subductedToMantleMassKilograms.size() != provenance.cohortCount ||
        provenance.delaminatedToMantleMassKilograms.size() != provenance.cohortCount ||
        provenance.ablatedMassKilograms.size() != provenance.cohortCount ||
        provenance.petrologyConvertedNonBuoyantMassKilograms.size() != provenance.cohortCount) {
        return false;
    }
    for (std::uint32_t reservoirIndex = 0U; reservoirIndex < provenanceReservoirCount; ++reservoirIndex) {
        const auto& reservoir = provenance.reservoirs[reservoirIndex];
        if (reservoir.extractionMassKilograms.size() != expectedSize ||
            reservoir.extractionFirstTimeMomentKilogramSeconds.size() != expectedSize ||
            reservoir.extractionSecondTimeMomentKilogramSecondsSquared.size() != expectedSize ||
            reservoir.crystallizationFirstTimeMomentKilogramSeconds.size() != expectedSize ||
            reservoir.crystallizationSecondTimeMomentKilogramSecondsSquared.size() != expectedSize ||
            reservoir.lastExposureTimeSeconds.size() != expectedSize ||
            reservoir.cohortMassesKilograms.size() != expectedCohortEntries) {
            return false;
        }
    }
    return true;
}

void synchronizeProvenanceCellSummary(CrustalProvenanceState& provenanceInOut, std::uint32_t cellIndex) noexcept {
    if (cellIndex >= provenanceInOut.cellCount) {
        return;
    }
    const double lowerMass =
        provenanceInOut.reservoirs[provenanceLowerCrustReservoirIndex].extractionMassKilograms[cellIndex];
    const double upperMass =
        provenanceInOut.reservoirs[provenanceUpperCrustReservoirIndex].extractionMassKilograms[cellIndex];
    const double surfaceCapMass =
        provenanceInOut.reservoirs[provenanceSurfaceCapReservoirIndex].extractionMassKilograms[cellIndex];
    const double totalSolidMass = lowerMass + upperMass + surfaceCapMass;
    provenanceInOut.extractionMassKilograms[cellIndex] = totalSolidMass;

    // Select the topmost materially exposed solid crustal reservoir (>= significantSurfaceExposureMassFraction of
    // solid column mass) so trace 1e-8 kg surface dusting cannot overwrite the exposure age of exposed crust below.
    const double coverThresholdMass = significantSurfaceExposureMassFraction * totalSolidMass;
    if (surfaceCapMass > 0.0 && surfaceCapMass >= coverThresholdMass) {
        provenanceInOut.lastExposureTimeSeconds[cellIndex] =
            provenanceInOut.reservoirs[provenanceSurfaceCapReservoirIndex].lastExposureTimeSeconds[cellIndex];
    } else if (upperMass > 0.0 && (upperMass + surfaceCapMass) >= coverThresholdMass) {
        provenanceInOut.lastExposureTimeSeconds[cellIndex] =
            provenanceInOut.reservoirs[provenanceUpperCrustReservoirIndex].lastExposureTimeSeconds[cellIndex];
    } else if (lowerMass > 0.0) {
        provenanceInOut.lastExposureTimeSeconds[cellIndex] =
            provenanceInOut.reservoirs[provenanceLowerCrustReservoirIndex].lastExposureTimeSeconds[cellIndex];
    } else if (upperMass > 0.0) {
        provenanceInOut.lastExposureTimeSeconds[cellIndex] =
            provenanceInOut.reservoirs[provenanceUpperCrustReservoirIndex].lastExposureTimeSeconds[cellIndex];
    } else if (surfaceCapMass > 0.0) {
        provenanceInOut.lastExposureTimeSeconds[cellIndex] =
            provenanceInOut.reservoirs[provenanceSurfaceCapReservoirIndex].lastExposureTimeSeconds[cellIndex];
    } else {
        provenanceInOut.lastExposureTimeSeconds[cellIndex] = provenanceInOut.currentElapsedSeconds;
    }
}

CrustalProvenanceState initializeCrustalProvenanceState(const world::voronoiSphere::VoronoiSphereGrid& surfaceGrid,
                                                        const SpeciesPropertyLookup& lookup,
                                                        const CrustalSurfaceState& state,
                                                        double initialElapsedSeconds) {
    CrustalProvenanceState provenance{};
    const std::uint32_t cellCount = surfaceGrid.totalCellCount;
    if (cellCount == 0U || state.cellCount != cellCount) {
        return provenance;
    }

    provenance.cellCount = cellCount;
    provenance.referenceEpochSeconds = initialElapsedSeconds;
    provenance.currentElapsedSeconds = initialElapsedSeconds;
    provenance.truncatedTransferMassKilograms = 0.0;
    provenance.extractionMassKilograms.assign(cellCount, 0.0);
    provenance.lastExposureTimeSeconds.assign(cellCount, initialElapsedSeconds);
    for (std::uint32_t reservoirIndex = 0U; reservoirIndex < provenanceReservoirCount; ++reservoirIndex) {
        initializeReservoirArrays(provenance.reservoirs[reservoirIndex], cellCount, initialElapsedSeconds);
    }

    const double radiusMeters = std::max(state.planetRadiusMeters, 1.0);
    const double radiusSquared = radiusMeters * radiusMeters;
    std::array<SpeciesThicknessContribution, maximumIndexedSpeciesKey> entries{};
    for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        const double cellArea = radiusSquared * surfaceGrid.cellSolidAnglesSteradians[cellIndex];
        if (!(cellArea > 0.0)) {
            continue;
        }
        for (std::uint32_t layerIndex = lowerCrustLayerIndex; layerIndex < crustalStratigraphyLayerCount;
             ++layerIndex) {
            if (cellIndex >= state.layerThicknessMeters[layerIndex].size() ||
                !(state.layerThicknessMeters[layerIndex][cellIndex] > 0.0F)) {
                continue;
            }
            const std::uint32_t entryCount = readLayerSpeciesThicknesses(state, layerIndex, cellIndex, entries,
                                                                         invalidStratigraphyInventorySlot, false);
            double layerMassKilograms = 0.0;
            for (std::uint32_t entryIndex = 0U; entryIndex < entryCount; ++entryIndex) {
                const std::uint8_t speciesKey = entries[entryIndex].speciesKey;
                const double thickness = entries[entryIndex].thicknessMeters;
                if (speciesKey > 0U && thickness > 0.0) {
                    layerMassKilograms += thickness * cellArea * speciesReferenceDensity(lookup, speciesKey);
                }
            }
            const std::uint32_t reservoirIndex = provenanceReservoirIndexForStratigraphyLayer(layerIndex);
            provenance.reservoirs[reservoirIndex].extractionMassKilograms[cellIndex] = layerMassKilograms;
        }
        synchronizeProvenanceCellSummary(provenance, cellIndex);
    }

    const auto& pendingInventory = state.pendingMobileSurfaceFluid;
    auto& mobileReservoir = provenance.reservoirs[provenanceMobileSurfaceFluidReservoirIndex];
    for (std::size_t slot = 0U; slot < pendingInventory.cells.size(); ++slot) {
        const auto& pendingCell = pendingInventory.cells[slot];
        if (pendingCell.cellIndex >= cellCount || !(pendingCell.thicknessMeters > 0.0) ||
            slot + 1U >= pendingInventory.speciesEntryOffsets.size()) {
            continue;
        }
        const double cellArea = radiusSquared * surfaceGrid.cellSolidAnglesSteradians[pendingCell.cellIndex];
        if (!(cellArea > 0.0)) {
            continue;
        }
        const std::uint32_t beginOffset = pendingInventory.speciesEntryOffsets[slot];
        const std::uint32_t endOffset = pendingInventory.speciesEntryOffsets[slot + 1U];
        double pendingMassKilograms = 0.0;
        for (std::uint32_t entryIndex = beginOffset; entryIndex < endOffset; ++entryIndex) {
            const auto& entry = pendingInventory.speciesEntries[entryIndex];
            if (entry.speciesKey > 0U && entry.thicknessMeters > 0.0) {
                pendingMassKilograms +=
                    entry.thicknessMeters * cellArea * speciesReferenceDensity(lookup, entry.speciesKey);
            }
        }
        mobileReservoir.extractionMassKilograms[pendingCell.cellIndex] = pendingMassKilograms;
    }

    return provenance;
}

std::uint32_t registerProvenanceCohort(CrustalProvenanceState& provenanceInOut,
                                       std::span<const double> initialCellCohortMassesKilograms) {
    const std::uint32_t cellCount = provenanceInOut.cellCount;
    if (!isCrustalProvenanceActive(provenanceInOut, cellCount) ||
        initialCellCohortMassesKilograms.size() != cellCount) {
        return provenanceInOut.cohortCount;
    }
    const std::uint32_t cohortIndex = provenanceInOut.cohortCount;
    const std::size_t previousEntries = static_cast<std::size_t>(cohortIndex) * cellCount;
    for (std::uint32_t reservoirIndex = 0U; reservoirIndex < provenanceReservoirCount; ++reservoirIndex) {
        provenanceInOut.reservoirs[reservoirIndex].cohortMassesKilograms.resize(previousEntries + cellCount, 0.0);
    }
    for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        const double requestedMass = std::max(initialCellCohortMassesKilograms[cellIndex], 0.0);
        if (!(requestedMass > 0.0)) {
            continue;
        }
        const double lowerMass =
            provenanceInOut.reservoirs[provenanceLowerCrustReservoirIndex].extractionMassKilograms[cellIndex];
        const double upperMass =
            provenanceInOut.reservoirs[provenanceUpperCrustReservoirIndex].extractionMassKilograms[cellIndex];
        const double capMass =
            provenanceInOut.reservoirs[provenanceSurfaceCapReservoirIndex].extractionMassKilograms[cellIndex];
        const double solidTotalMass = lowerMass + upperMass + capMass;
        if (solidTotalMass > 0.0) {
            const double inverseTotal = 1.0 / solidTotalMass;
            provenanceInOut.reservoirs[provenanceLowerCrustReservoirIndex]
                .cohortMassesKilograms[previousEntries + cellIndex] = requestedMass * (lowerMass * inverseTotal);
            provenanceInOut.reservoirs[provenanceUpperCrustReservoirIndex]
                .cohortMassesKilograms[previousEntries + cellIndex] = requestedMass * (upperMass * inverseTotal);
            provenanceInOut.reservoirs[provenanceSurfaceCapReservoirIndex]
                .cohortMassesKilograms[previousEntries + cellIndex] = requestedMass * (capMass * inverseTotal);
        } else {
            provenanceInOut.reservoirs[provenanceLowerCrustReservoirIndex]
                .cohortMassesKilograms[previousEntries + cellIndex] = requestedMass;
        }
    }
    appendCohortSlotMetadata(provenanceInOut);
    return cohortIndex;
}

std::uint32_t registerProvenanceCohortForReservoir(CrustalProvenanceState& provenanceInOut,
                                                   std::uint32_t reservoirIndex,
                                                   std::span<const double> initialCellCohortMassesKilograms) {
    const std::uint32_t cellCount = provenanceInOut.cellCount;
    if (reservoirIndex >= provenanceReservoirCount || !isCrustalProvenanceActive(provenanceInOut, cellCount) ||
        initialCellCohortMassesKilograms.size() != cellCount) {
        return provenanceInOut.cohortCount;
    }
    const std::uint32_t cohortIndex = provenanceInOut.cohortCount;
    const std::size_t previousEntries = static_cast<std::size_t>(cohortIndex) * cellCount;
    for (std::uint32_t index = 0U; index < provenanceReservoirCount; ++index) {
        provenanceInOut.reservoirs[index].cohortMassesKilograms.resize(previousEntries + cellCount, 0.0);
    }
    auto& targetCohorts = provenanceInOut.reservoirs[reservoirIndex].cohortMassesKilograms;
    for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        targetCohorts[previousEntries + cellIndex] = std::max(initialCellCohortMassesKilograms[cellIndex], 0.0);
    }
    appendCohortSlotMetadata(provenanceInOut);
    return cohortIndex;
}

std::uint32_t registerProvenanceCohortByReservoirs(
    CrustalProvenanceState& provenanceInOut,
    const std::array<std::span<const double>, provenanceReservoirCount>& perReservoirCellCohortMassesKilograms) {
    const std::uint32_t cellCount = provenanceInOut.cellCount;
    if (!isCrustalProvenanceActive(provenanceInOut, cellCount)) {
        return provenanceInOut.cohortCount;
    }
    const std::uint32_t cohortIndex = provenanceInOut.cohortCount;
    const std::size_t previousEntries = static_cast<std::size_t>(cohortIndex) * cellCount;
    for (std::uint32_t reservoirIndex = 0U; reservoirIndex < provenanceReservoirCount; ++reservoirIndex) {
        auto& targetCohorts = provenanceInOut.reservoirs[reservoirIndex].cohortMassesKilograms;
        targetCohorts.resize(previousEntries + cellCount, 0.0);
        const auto inputSpan = perReservoirCellCohortMassesKilograms[reservoirIndex];
        if (inputSpan.size() == cellCount) {
            for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
                targetCohorts[previousEntries + cellIndex] = std::max(inputSpan[cellIndex], 0.0);
            }
        }
    }
    appendCohortSlotMetadata(provenanceInOut);
    return cohortIndex;
}

void shiftCrustalProvenanceReferenceEpoch(CrustalProvenanceState& provenanceInOut, double newReferenceEpochSeconds,
                                          core::WorkQueue* workQueue) noexcept {
    const std::uint32_t cellCount = provenanceInOut.cellCount;
    if (!isCrustalProvenanceActive(provenanceInOut, cellCount)) {
        return;
    }
    const double epochShiftSeconds = newReferenceEpochSeconds - provenanceInOut.referenceEpochSeconds;
    if (epochShiftSeconds == 0.0) {
        return;
    }
    dispatchProvenanceChunks(
        cellCount, workQueue, [&](std::size_t /*chunkIndex*/, std::size_t beginCell, std::size_t endCell) noexcept {
            for (std::uint32_t reservoirIndex = 0U; reservoirIndex < provenanceReservoirCount; ++reservoirIndex) {
                auto& reservoir = provenanceInOut.reservoirs[reservoirIndex];
                for (std::size_t cellIndex = beginCell; cellIndex < endCell; ++cellIndex) {
                    const double massKilograms = reservoir.extractionMassKilograms[cellIndex];
                    shiftSingleMomentPair(massKilograms, epochShiftSeconds,
                                          reservoir.extractionFirstTimeMomentKilogramSeconds[cellIndex],
                                          reservoir.extractionSecondTimeMomentKilogramSecondsSquared[cellIndex]);
                    shiftSingleMomentPair(massKilograms, epochShiftSeconds,
                                          reservoir.crystallizationFirstTimeMomentKilogramSeconds[cellIndex],
                                          reservoir.crystallizationSecondTimeMomentKilogramSecondsSquared[cellIndex]);
                }
            }
        });
    provenanceInOut.referenceEpochSeconds = newReferenceEpochSeconds;
}

void injectMantleExtractionProvenance(CrustalProvenanceState& provenanceInOut, std::uint32_t reservoirIndex,
                                      std::uint32_t cellIndex, double addedMassKilograms, double eventTimeSeconds,
                                      bool updateExposureTime) noexcept {
    if (reservoirIndex >= provenanceReservoirCount || !(addedMassKilograms > 0.0) ||
        cellIndex >= provenanceInOut.cellCount ||
        cellIndex >= provenanceInOut.reservoirs[reservoirIndex].extractionMassKilograms.size()) {
        return;
    }
    auto& reservoir = provenanceInOut.reservoirs[reservoirIndex];
    const double priorMass = reservoir.extractionMassKilograms[cellIndex];
    const double centeredTimeSeconds = eventTimeSeconds - provenanceInOut.referenceEpochSeconds;
    const double firstMomentDelta = addedMassKilograms * centeredTimeSeconds;
    const double secondMomentDelta = firstMomentDelta * centeredTimeSeconds;
    reservoir.extractionMassKilograms[cellIndex] = priorMass + addedMassKilograms;
    reservoir.extractionFirstTimeMomentKilogramSeconds[cellIndex] += firstMomentDelta;
    reservoir.extractionSecondTimeMomentKilogramSecondsSquared[cellIndex] += secondMomentDelta;
    reservoir.crystallizationFirstTimeMomentKilogramSeconds[cellIndex] += firstMomentDelta;
    reservoir.crystallizationSecondTimeMomentKilogramSecondsSquared[cellIndex] += secondMomentDelta;
    if (updateExposureTime) {
        applyExposureUpdateOnAddition(priorMass, addedMassKilograms, eventTimeSeconds,
                                      reservoir.lastExposureTimeSeconds[cellIndex]);
    }
    if (reservoirIndex < provenanceSolidLayerReservoirCount) {
        synchronizeProvenanceCellSummary(provenanceInOut, cellIndex);
    }
}

void scaleProvenanceReservoirCellAndCreditExit(CrustalProvenanceState& provenanceInOut, std::uint32_t reservoirIndex,
                                               std::uint32_t cellIndex, double retentionFraction,
                                               bool creditToAblatedExit) noexcept {
    const std::uint32_t cellCount = provenanceInOut.cellCount;
    if (reservoirIndex >= provenanceReservoirCount || cellIndex >= cellCount ||
        !isCrustalProvenanceActive(provenanceInOut, cellCount)) {
        return;
    }
    const double clampedRetention = std::clamp(retentionFraction, 0.0, 1.0);
    const double removedFraction = 1.0 - clampedRetention;
    if (!(removedFraction > 0.0)) {
        return;
    }
    auto& reservoir = provenanceInOut.reservoirs[reservoirIndex];
    reservoir.extractionMassKilograms[cellIndex] *= clampedRetention;
    reservoir.extractionFirstTimeMomentKilogramSeconds[cellIndex] *= clampedRetention;
    reservoir.extractionSecondTimeMomentKilogramSecondsSquared[cellIndex] *= clampedRetention;
    reservoir.crystallizationFirstTimeMomentKilogramSeconds[cellIndex] *= clampedRetention;
    reservoir.crystallizationSecondTimeMomentKilogramSecondsSquared[cellIndex] *= clampedRetention;
    auto& exitLedger =
        creditToAblatedExit ? provenanceInOut.ablatedMassKilograms : provenanceInOut.delaminatedToMantleMassKilograms;
    for (std::uint32_t cohortIndex = 0U; cohortIndex < provenanceInOut.cohortCount; ++cohortIndex) {
        const std::size_t rowOffset = static_cast<std::size_t>(cohortIndex) * cellCount;
        const double priorCohortMass = reservoir.cohortMassesKilograms[rowOffset + cellIndex];
        exitLedger[cohortIndex] += removedFraction * priorCohortMass;
        reservoir.cohortMassesKilograms[rowOffset + cellIndex] = clampedRetention * priorCohortMass;
    }
    if (reservoirIndex < provenanceSolidLayerReservoirCount) {
        synchronizeProvenanceCellSummary(provenanceInOut, cellIndex);
    }
}

void splitProvenanceSurfaceCapCompactionInCell(CrustalProvenanceState& provenanceInOut, std::uint32_t cellIndex,
                                               double toLowerFraction, double toUpperFraction) noexcept {
    const std::uint32_t cellCount = provenanceInOut.cellCount;
    if (cellIndex >= cellCount || !isCrustalProvenanceActive(provenanceInOut, cellCount)) {
        return;
    }
    const double clampedToLower = std::clamp(toLowerFraction, 0.0, 1.0);
    const double clampedToUpper = std::clamp(toUpperFraction, 0.0, 1.0 - clampedToLower);
    const double transferredTotal = clampedToLower + clampedToUpper;
    if (!(transferredTotal > 0.0)) {
        return;
    }
    const double retainedFraction = std::clamp(1.0 - transferredTotal, 0.0, 1.0);

    auto& capReservoir = provenanceInOut.reservoirs[provenanceSurfaceCapReservoirIndex];
    auto& lowerReservoir = provenanceInOut.reservoirs[provenanceLowerCrustReservoirIndex];
    auto& upperReservoir = provenanceInOut.reservoirs[provenanceUpperCrustReservoirIndex];

    const double capMass = capReservoir.extractionMassKilograms[cellIndex];
    if (!(capMass > 0.0)) {
        return;
    }
    const double capExtractionFirst = capReservoir.extractionFirstTimeMomentKilogramSeconds[cellIndex];
    const double capExtractionSecond = capReservoir.extractionSecondTimeMomentKilogramSecondsSquared[cellIndex];
    const double capCrystallizationFirst = capReservoir.crystallizationFirstTimeMomentKilogramSeconds[cellIndex];
    const double capCrystallizationSecond =
        capReservoir.crystallizationSecondTimeMomentKilogramSecondsSquared[cellIndex];
    const double capExposureTime = capReservoir.lastExposureTimeSeconds[cellIndex];

    const auto depositBuriedFraction = [&](CrustalProvenanceReservoirState& destination, double fraction) noexcept {
        if (!(fraction > 0.0)) {
            return;
        }
        const double priorDestinationMass = destination.extractionMassKilograms[cellIndex];
        const double addedMass = fraction * capMass;
        destination.extractionMassKilograms[cellIndex] = priorDestinationMass + addedMass;
        destination.extractionFirstTimeMomentKilogramSeconds[cellIndex] += fraction * capExtractionFirst;
        destination.extractionSecondTimeMomentKilogramSecondsSquared[cellIndex] += fraction * capExtractionSecond;
        destination.crystallizationFirstTimeMomentKilogramSeconds[cellIndex] += fraction * capCrystallizationFirst;
        destination.crystallizationSecondTimeMomentKilogramSecondsSquared[cellIndex] +=
            fraction * capCrystallizationSecond;
        applyExposureUpdateOnAddition(priorDestinationMass, addedMass, capExposureTime,
                                      destination.lastExposureTimeSeconds[cellIndex]);
    };

    depositBuriedFraction(lowerReservoir, clampedToLower);
    depositBuriedFraction(upperReservoir, clampedToUpper);

    capReservoir.extractionMassKilograms[cellIndex] = retainedFraction * capMass;
    capReservoir.extractionFirstTimeMomentKilogramSeconds[cellIndex] = retainedFraction * capExtractionFirst;
    capReservoir.extractionSecondTimeMomentKilogramSecondsSquared[cellIndex] = retainedFraction * capExtractionSecond;
    capReservoir.crystallizationFirstTimeMomentKilogramSeconds[cellIndex] = retainedFraction * capCrystallizationFirst;
    capReservoir.crystallizationSecondTimeMomentKilogramSecondsSquared[cellIndex] =
        retainedFraction * capCrystallizationSecond;

    for (std::uint32_t cohortIndex = 0U; cohortIndex < provenanceInOut.cohortCount; ++cohortIndex) {
        const std::size_t rowOffset = static_cast<std::size_t>(cohortIndex) * cellCount;
        const double capCohortMass = capReservoir.cohortMassesKilograms[rowOffset + cellIndex];
        if (clampedToLower > 0.0) {
            lowerReservoir.cohortMassesKilograms[rowOffset + cellIndex] += clampedToLower * capCohortMass;
        }
        if (clampedToUpper > 0.0) {
            upperReservoir.cohortMassesKilograms[rowOffset + cellIndex] += clampedToUpper * capCohortMass;
        }
        capReservoir.cohortMassesKilograms[rowOffset + cellIndex] = retainedFraction * capCohortMass;
    }

    synchronizeProvenanceCellSummary(provenanceInOut, cellIndex);
}

void withdrawProvenanceFractionIntoParcel(CrustalProvenanceState& provenanceInOut, std::uint32_t reservoirIndex,
                                          std::uint32_t cellIndex, double withdrawFraction,
                                          ProvenanceMassParcel& parcelInOut) {
    const std::uint32_t cellCount = provenanceInOut.cellCount;
    if (reservoirIndex >= provenanceReservoirCount || cellIndex >= cellCount ||
        !isCrustalProvenanceActive(provenanceInOut, cellCount)) {
        return;
    }
    const double clampedWithdraw = std::clamp(withdrawFraction, 0.0, 1.0);
    if (!(clampedWithdraw > 0.0)) {
        return;
    }
    auto& reservoir = provenanceInOut.reservoirs[reservoirIndex];
    const double priorMass = reservoir.extractionMassKilograms[cellIndex];
    if (!(priorMass > 0.0)) {
        return;
    }
    const double retainedFraction = 1.0 - clampedWithdraw;
    const double withdrawnMass = clampedWithdraw * priorMass;

    parcelInOut.massKilograms += withdrawnMass;
    parcelInOut.extractionFirstTimeMomentKilogramSeconds +=
        clampedWithdraw * reservoir.extractionFirstTimeMomentKilogramSeconds[cellIndex];
    parcelInOut.extractionSecondTimeMomentKilogramSecondsSquared +=
        clampedWithdraw * reservoir.extractionSecondTimeMomentKilogramSecondsSquared[cellIndex];
    parcelInOut.crystallizationFirstTimeMomentKilogramSeconds +=
        clampedWithdraw * reservoir.crystallizationFirstTimeMomentKilogramSeconds[cellIndex];
    parcelInOut.crystallizationSecondTimeMomentKilogramSecondsSquared +=
        clampedWithdraw * reservoir.crystallizationSecondTimeMomentKilogramSecondsSquared[cellIndex];
    parcelInOut.exposureWeightedTimeSumKilogramSeconds += withdrawnMass * reservoir.lastExposureTimeSeconds[cellIndex];

    reservoir.extractionMassKilograms[cellIndex] = retainedFraction * priorMass;
    reservoir.extractionFirstTimeMomentKilogramSeconds[cellIndex] *= retainedFraction;
    reservoir.extractionSecondTimeMomentKilogramSecondsSquared[cellIndex] *= retainedFraction;
    reservoir.crystallizationFirstTimeMomentKilogramSeconds[cellIndex] *= retainedFraction;
    reservoir.crystallizationSecondTimeMomentKilogramSecondsSquared[cellIndex] *= retainedFraction;

    const std::uint32_t cohortCount = provenanceInOut.cohortCount;
    if (cohortCount > 0U && parcelInOut.cohortMassesKilograms.size() < cohortCount) {
        parcelInOut.cohortMassesKilograms.resize(cohortCount, 0.0);
    }
    for (std::uint32_t cohortIndex = 0U; cohortIndex < cohortCount; ++cohortIndex) {
        const std::size_t rowOffset = static_cast<std::size_t>(cohortIndex) * cellCount;
        const double cohortMass = reservoir.cohortMassesKilograms[rowOffset + cellIndex];
        parcelInOut.cohortMassesKilograms[cohortIndex] += clampedWithdraw * cohortMass;
        reservoir.cohortMassesKilograms[rowOffset + cellIndex] = retainedFraction * cohortMass;
    }
    if (reservoirIndex < provenanceSolidLayerReservoirCount) {
        synchronizeProvenanceCellSummary(provenanceInOut, cellIndex);
    }
}

void depositProvenanceParcelIntoReservoir(CrustalProvenanceState& provenanceInOut, std::uint32_t reservoirIndex,
                                          std::uint32_t cellIndex, const ProvenanceMassParcel& parcel,
                                          double shareFraction, bool resetCrystallizationTime, double eventTimeSeconds,
                                          bool updateExposureTime) noexcept {
    const std::uint32_t cellCount = provenanceInOut.cellCount;
    if (reservoirIndex >= provenanceReservoirCount || cellIndex >= cellCount || !(shareFraction > 0.0) ||
        !(parcel.massKilograms > 0.0) || !isCrustalProvenanceActive(provenanceInOut, cellCount)) {
        return;
    }
    const double addedMass = shareFraction * parcel.massKilograms;
    const double centeredTimeSeconds = eventTimeSeconds - provenanceInOut.referenceEpochSeconds;
    const double crystallizationFirst = resetCrystallizationTime
                                            ? (addedMass * centeredTimeSeconds)
                                            : (shareFraction * parcel.crystallizationFirstTimeMomentKilogramSeconds);
    const double crystallizationSecond =
        resetCrystallizationTime ? (addedMass * centeredTimeSeconds * centeredTimeSeconds)
                                 : (shareFraction * parcel.crystallizationSecondTimeMomentKilogramSecondsSquared);
    const double incomingExposureTime = resetCrystallizationTime
                                            ? eventTimeSeconds
                                            : (parcel.exposureWeightedTimeSumKilogramSeconds / parcel.massKilograms);
    addScaledParcelToReservoirCell(provenanceInOut, reservoirIndex, cellIndex, addedMass,
                                   shareFraction * parcel.extractionFirstTimeMomentKilogramSeconds,
                                   shareFraction * parcel.extractionSecondTimeMomentKilogramSecondsSquared,
                                   crystallizationFirst, crystallizationSecond, parcel.cohortMassesKilograms,
                                   shareFraction, updateExposureTime, incomingExposureTime);
    if (reservoirIndex < provenanceSolidLayerReservoirCount) {
        synchronizeProvenanceCellSummary(provenanceInOut, cellIndex);
    }
}

void resetReservoirCrystallizationTimeFractionInCell(CrustalProvenanceState& provenanceInOut,
                                                     std::uint32_t reservoirIndex, std::uint32_t cellIndex,
                                                     double meltedFraction, double eventTimeSeconds,
                                                     bool updateExposureTime) noexcept {
    const std::uint32_t cellCount = provenanceInOut.cellCount;
    if (reservoirIndex >= provenanceReservoirCount || cellIndex >= cellCount ||
        !isCrustalProvenanceActive(provenanceInOut, cellCount)) {
        return;
    }
    const double clampedMelt = std::clamp(meltedFraction, 0.0, 1.0);
    auto& reservoir = provenanceInOut.reservoirs[reservoirIndex];
    const double cellMass = reservoir.extractionMassKilograms[cellIndex];
    if (!(clampedMelt > 0.0) || !(cellMass > 0.0)) {
        return;
    }
    const double preservedFraction = 1.0 - clampedMelt;
    const double effectiveMeltMass = clampedMelt * cellMass;
    const double centeredTimeSeconds = eventTimeSeconds - provenanceInOut.referenceEpochSeconds;
    reservoir.crystallizationFirstTimeMomentKilogramSeconds[cellIndex] =
        (preservedFraction * reservoir.crystallizationFirstTimeMomentKilogramSeconds[cellIndex]) +
        (effectiveMeltMass * centeredTimeSeconds);
    reservoir.crystallizationSecondTimeMomentKilogramSecondsSquared[cellIndex] =
        (preservedFraction * reservoir.crystallizationSecondTimeMomentKilogramSecondsSquared[cellIndex]) +
        (effectiveMeltMass * centeredTimeSeconds * centeredTimeSeconds);
    if (updateExposureTime && clampedMelt >= significantSurfaceExposureMassFraction) {
        reservoir.lastExposureTimeSeconds[cellIndex] =
            std::max(reservoir.lastExposureTimeSeconds[cellIndex], eventTimeSeconds);
    }
    if (reservoirIndex < provenanceSolidLayerReservoirCount) {
        synchronizeProvenanceCellSummary(provenanceInOut, cellIndex);
    }
}

void creditProvenanceParcelToAblatedExit(CrustalProvenanceState& provenanceInOut,
                                         const ProvenanceMassParcel& parcel) noexcept {
    const std::uint32_t cohortCount = provenanceInOut.cohortCount;
    for (std::uint32_t cohortIndex = 0U; cohortIndex < cohortCount && cohortIndex < parcel.cohortMassesKilograms.size();
         ++cohortIndex) {
        provenanceInOut.ablatedMassKilograms[cohortIndex] += parcel.cohortMassesKilograms[cohortIndex];
    }
}

void transportProvenanceReservoirAlongApprovedFluxes(CrustalProvenanceState& provenanceInOut,
                                                     std::uint32_t reservoirIndex,
                                                     std::span<const double> donorRequestedOutflowMassesKilograms,
                                                     std::span<const std::uint8_t> incomingFluxCounts,
                                                     std::span<const ProvenanceIncomingCellFlux> incomingFluxes,
                                                     std::size_t maximumIncomingPerCell, core::WorkQueue* workQueue,
                                                     history::ScratchArena* scratchArena) {
    const std::uint32_t cellCount = provenanceInOut.cellCount;
    if (reservoirIndex >= provenanceReservoirCount || !isCrustalProvenanceActive(provenanceInOut, cellCount) ||
        donorRequestedOutflowMassesKilograms.size() != cellCount || incomingFluxCounts.size() != cellCount ||
        incomingFluxes.size() < static_cast<std::size_t>(cellCount) * maximumIncomingPerCell) {
        return;
    }

    auto& reservoir = provenanceInOut.reservoirs[reservoirIndex];
    const std::uint32_t cohortCount = provenanceInOut.cohortCount;
    const std::size_t cohortElementCount = static_cast<std::size_t>(cohortCount) * cellCount;
    const std::size_t cellByteCount = static_cast<std::size_t>(cellCount) * sizeof(double);

    history::ScratchArena localFallbackArena{};
    history::ScratchArena& activeArena = (scratchArena != nullptr) ? *scratchArena : localFallbackArena;

    struct ArenaResetGuard {
        history::ScratchArena& arena;

        ~ArenaResetGuard() noexcept {
            arena.reset();
        }
    } resetGuard{activeArena};

    double* priorMass = activeArena.allocateAligned<double>(cellCount);
    double* priorExtractionFirst = activeArena.allocateAligned<double>(cellCount);
    double* priorExtractionSecond = activeArena.allocateAligned<double>(cellCount);
    double* priorCrystallizationFirst = activeArena.allocateAligned<double>(cellCount);
    double* priorCrystallizationSecond = activeArena.allocateAligned<double>(cellCount);
    double* priorExposure = activeArena.allocateAligned<double>(cellCount);
    double* priorCohorts = cohortElementCount > 0U ? activeArena.allocateAligned<double>(cohortElementCount) : nullptr;
    double* donorFluxScales = activeArena.allocateAligned<double>(cellCount);
    double* donorOutflowFractions = activeArena.allocateAligned<double>(cellCount);
    if (priorMass == nullptr || priorExtractionFirst == nullptr || priorExtractionSecond == nullptr ||
        priorCrystallizationFirst == nullptr || priorCrystallizationSecond == nullptr || priorExposure == nullptr ||
        (cohortElementCount > 0U && priorCohorts == nullptr) || donorFluxScales == nullptr ||
        donorOutflowFractions == nullptr) {
        return;
    }

    std::memcpy(priorMass, reservoir.extractionMassKilograms.data(), cellByteCount);
    std::memcpy(priorExtractionFirst, reservoir.extractionFirstTimeMomentKilogramSeconds.data(), cellByteCount);
    std::memcpy(priorExtractionSecond, reservoir.extractionSecondTimeMomentKilogramSecondsSquared.data(),
                cellByteCount);
    std::memcpy(priorCrystallizationFirst, reservoir.crystallizationFirstTimeMomentKilogramSeconds.data(),
                cellByteCount);
    std::memcpy(priorCrystallizationSecond, reservoir.crystallizationSecondTimeMomentKilogramSecondsSquared.data(),
                cellByteCount);
    std::memcpy(priorExposure, reservoir.lastExposureTimeSeconds.data(), cellByteCount);
    if (cohortElementCount > 0U) {
        std::memcpy(priorCohorts, reservoir.cohortMassesKilograms.data(), cohortElementCount * sizeof(double));
    }

    const std::size_t chunkCount = std::max<std::size_t>(
        1U, (static_cast<std::size_t>(cellCount) + provenanceChunkSize - 1U) / provenanceChunkSize);
    std::vector<double> chunkTruncatedMasses(chunkCount, 0.0);

    dispatchProvenanceChunks(cellCount, workQueue,
                             [&](std::size_t chunkIndex, std::size_t beginCell, std::size_t endCell) noexcept {
                                 world::CompensatedSum localTruncated{};
                                 for (std::size_t cellIndex = beginCell; cellIndex < endCell; ++cellIndex) {
                                     donorFluxScales[cellIndex] = 0.0;
                                     donorOutflowFractions[cellIndex] = 0.0;
                                     const double mass = priorMass[cellIndex];
                                     const double requested = donorRequestedOutflowMassesKilograms[cellIndex];
                                     if (!(requested > 0.0)) {
                                         continue;
                                     }
                                     if (!(mass > 0.0)) {
                                         world::accumulate(localTruncated, requested);
                                         continue;
                                     }
                                     if (requested > mass) {
                                         donorFluxScales[cellIndex] = mass / requested;
                                         donorOutflowFractions[cellIndex] = 1.0;
                                         if (requested > mass * (1.0 + 1.0e-5)) {
                                             world::accumulate(localTruncated, requested - mass);
                                         }
                                     } else {
                                         donorFluxScales[cellIndex] = 1.0;
                                         donorOutflowFractions[cellIndex] = requested / mass;
                                     }
                                 }
                                 chunkTruncatedMasses[chunkIndex] = world::combined(localTruncated);
                             });

    world::CompensatedSum totalTruncated{};
    for (double chunkTruncated : chunkTruncatedMasses) {
        world::accumulate(totalTruncated, chunkTruncated);
    }
    provenanceInOut.truncatedTransferMassKilograms += world::combined(totalTruncated);

    const bool syncSolidSummary = reservoirIndex < provenanceSolidLayerReservoirCount;
    dispatchProvenanceChunks(
        cellCount, workQueue, [&](std::size_t /*chunkIndex*/, std::size_t beginCell, std::size_t endCell) noexcept {
            for (std::size_t cellIndex = beginCell; cellIndex < endCell; ++cellIndex) {
                const double outflowFraction = donorOutflowFractions[cellIndex];
                const std::uint8_t incomingCount = incomingFluxCounts[cellIndex];
                if (!(outflowFraction > 0.0) && incomingCount == 0U) {
                    continue;
                }
                const double retainedFraction = std::clamp(1.0 - outflowFraction, 0.0, 1.0);
                const double retainedMass = retainedFraction * priorMass[cellIndex];
                double updatedMass = retainedMass;
                double updatedExtractionFirst = retainedFraction * priorExtractionFirst[cellIndex];
                double updatedExtractionSecond = retainedFraction * priorExtractionSecond[cellIndex];
                double updatedCrystallizationFirst = retainedFraction * priorCrystallizationFirst[cellIndex];
                double updatedCrystallizationSecond = retainedFraction * priorCrystallizationSecond[cellIndex];

                const ProvenanceIncomingCellFlux* incoming =
                    incomingFluxes.data() + (cellIndex * maximumIncomingPerCell);
                for (std::uint8_t slot = 0U; slot < incomingCount; ++slot) {
                    const std::uint32_t donorCell = incoming[slot].donorCellIndex;
                    const double donorMass = priorMass[donorCell];
                    const double effectiveFluxMass = donorFluxScales[donorCell] * incoming[slot].massKilograms;
                    if (!(effectiveFluxMass > 0.0) || !(donorMass > 0.0)) {
                        continue;
                    }
                    const double transferFraction = effectiveFluxMass / donorMass;
                    updatedMass += effectiveFluxMass;
                    updatedExtractionFirst += transferFraction * priorExtractionFirst[donorCell];
                    updatedExtractionSecond += transferFraction * priorExtractionSecond[donorCell];
                    updatedCrystallizationFirst += transferFraction * priorCrystallizationFirst[donorCell];
                    updatedCrystallizationSecond += transferFraction * priorCrystallizationSecond[donorCell];
                }

                // Update reservoir surface exposure time strictly from materially significant contributors
                // (>= significantSurfaceExposureMassFraction of post-step mass), preventing trace 1e-8 kg
                // admixture from overwriting surface exposure age while handling complete outflow cleanly.
                double updatedExposure = provenanceInOut.currentElapsedSeconds;
                if (updatedMass > 0.0) {
                    const double significanceThresholdMass = significantSurfaceExposureMassFraction * updatedMass;
                    bool hasSignificantContributor = false;
                    double significantExposureTime = 0.0;
                    double dominantMass = 0.0;
                    double dominantExposureTime = priorExposure[cellIndex];

                    if (retainedMass > 0.0) {
                        dominantMass = retainedMass;
                        dominantExposureTime = priorExposure[cellIndex];
                        if (retainedMass >= significanceThresholdMass) {
                            hasSignificantContributor = true;
                            significantExposureTime = priorExposure[cellIndex];
                        }
                    }
                    for (std::uint8_t slot = 0U; slot < incomingCount; ++slot) {
                        const std::uint32_t donorCell = incoming[slot].donorCellIndex;
                        const double donorMass = priorMass[donorCell];
                        const double effectiveFluxMass = donorFluxScales[donorCell] * incoming[slot].massKilograms;
                        if (!(effectiveFluxMass > 0.0) || !(donorMass > 0.0)) {
                            continue;
                        }
                        if (effectiveFluxMass > dominantMass) {
                            dominantMass = effectiveFluxMass;
                            dominantExposureTime = priorExposure[donorCell];
                        }
                        if (effectiveFluxMass >= significanceThresholdMass) {
                            significantExposureTime = hasSignificantContributor
                                                          ? std::max(significantExposureTime, priorExposure[donorCell])
                                                          : priorExposure[donorCell];
                            hasSignificantContributor = true;
                        }
                    }
                    updatedExposure = hasSignificantContributor ? significantExposureTime : dominantExposureTime;
                }

                reservoir.extractionMassKilograms[cellIndex] = updatedMass;
                reservoir.extractionFirstTimeMomentKilogramSeconds[cellIndex] = updatedExtractionFirst;
                reservoir.extractionSecondTimeMomentKilogramSecondsSquared[cellIndex] = updatedExtractionSecond;
                reservoir.crystallizationFirstTimeMomentKilogramSeconds[cellIndex] = updatedCrystallizationFirst;
                reservoir.crystallizationSecondTimeMomentKilogramSecondsSquared[cellIndex] =
                    updatedCrystallizationSecond;
                reservoir.lastExposureTimeSeconds[cellIndex] = updatedExposure;

                for (std::uint32_t cohortIndex = 0U; cohortIndex < cohortCount; ++cohortIndex) {
                    const std::size_t rowOffset = static_cast<std::size_t>(cohortIndex) * cellCount;
                    double updatedCohortMass = retainedFraction * priorCohorts[rowOffset + cellIndex];
                    for (std::uint8_t slot = 0U; slot < incomingCount; ++slot) {
                        const std::uint32_t donorCell = incoming[slot].donorCellIndex;
                        const double donorMass = priorMass[donorCell];
                        const double effectiveFluxMass = donorFluxScales[donorCell] * incoming[slot].massKilograms;
                        if (effectiveFluxMass > 0.0 && donorMass > 0.0) {
                            updatedCohortMass += (effectiveFluxMass / donorMass) * priorCohorts[rowOffset + donorCell];
                        }
                    }
                    reservoir.cohortMassesKilograms[rowOffset + cellIndex] = updatedCohortMass;
                }
                if (syncSolidSummary) {
                    synchronizeProvenanceCellSummary(provenanceInOut, static_cast<std::uint32_t>(cellIndex));
                }
            }
        });
}

void applyProvenanceSubductionAndArcTransfers(CrustalProvenanceState& provenanceInOut,
                                              std::span<const ProvenanceSubductionArcTransfer> transfers,
                                              double eventTimeSeconds) {
    const std::uint32_t cellCount = provenanceInOut.cellCount;
    if (transfers.empty() || !isCrustalProvenanceActive(provenanceInOut, cellCount)) {
        return;
    }

    const std::uint32_t cohortCount = provenanceInOut.cohortCount;
    const double centeredTimeSeconds = eventTimeSeconds - provenanceInOut.referenceEpochSeconds;

    struct WithdrawnSourceBundle {
        double massKilograms = 0.0;
        double extractionFirst = 0.0;
        double extractionSecond = 0.0;
    };

    std::vector<WithdrawnSourceBundle> withdrawnBundles(transfers.size());
    std::vector<double> withdrawnCohortTable(transfers.size() * cohortCount, 0.0);
    std::vector<world::CompensatedSum> recycledCohortSums(cohortCount);
    world::CompensatedSum truncatedMassSum{};

    // Pass 1: Withdraw subducted mass from source lowerCrust and surfaceCap reservoirs before any arc emplacement.
    for (std::size_t transferIndex = 0U; transferIndex < transfers.size(); ++transferIndex) {
        const auto& transfer = transfers[transferIndex];
        const std::uint32_t sourceCell = transfer.sourceCellIndex;
        if (sourceCell >= cellCount) {
            continue;
        }
        auto& bundle = withdrawnBundles[transferIndex];
        double* bundleCohorts =
            cohortCount > 0U ? (withdrawnCohortTable.data() + (transferIndex * cohortCount)) : nullptr;

        const auto withdrawFromSourceLayer = [&](std::uint32_t reservoirIndex, double requestedMass) {
            if (!(requestedMass > 0.0)) {
                return;
            }
            auto& reservoir = provenanceInOut.reservoirs[reservoirIndex];
            const double priorMass = reservoir.extractionMassKilograms[sourceCell];
            if (!(priorMass > 0.0)) {
                world::accumulate(truncatedMassSum, requestedMass);
                return;
            }
            const double effectiveRemoved = std::min(requestedMass, priorMass);
            if (requestedMass > priorMass * (1.0 + 1.0e-5)) {
                world::accumulate(truncatedMassSum, requestedMass - priorMass);
            }
            const double removedFraction = std::clamp(effectiveRemoved / priorMass, 0.0, 1.0);
            const double retainedFraction = 1.0 - removedFraction;
            bundle.massKilograms += effectiveRemoved;
            bundle.extractionFirst += removedFraction * reservoir.extractionFirstTimeMomentKilogramSeconds[sourceCell];
            bundle.extractionSecond +=
                removedFraction * reservoir.extractionSecondTimeMomentKilogramSecondsSquared[sourceCell];

            reservoir.extractionMassKilograms[sourceCell] = retainedFraction * priorMass;
            reservoir.extractionFirstTimeMomentKilogramSeconds[sourceCell] *= retainedFraction;
            reservoir.extractionSecondTimeMomentKilogramSecondsSquared[sourceCell] *= retainedFraction;
            reservoir.crystallizationFirstTimeMomentKilogramSeconds[sourceCell] *= retainedFraction;
            reservoir.crystallizationSecondTimeMomentKilogramSecondsSquared[sourceCell] *= retainedFraction;

            for (std::uint32_t cohortIndex = 0U; cohortIndex < cohortCount; ++cohortIndex) {
                const std::size_t rowOffset = static_cast<std::size_t>(cohortIndex) * cellCount;
                const double priorCohort = reservoir.cohortMassesKilograms[rowOffset + sourceCell];
                bundleCohorts[cohortIndex] += removedFraction * priorCohort;
                reservoir.cohortMassesKilograms[rowOffset + sourceCell] = retainedFraction * priorCohort;
            }
        };

        withdrawFromSourceLayer(provenanceLowerCrustReservoirIndex, std::max(transfer.sourceLowerMassKilograms, 0.0));
        withdrawFromSourceLayer(provenanceSurfaceCapReservoirIndex,
                                std::max(transfer.sourceSurfaceCapMassKilograms, 0.0));
        synchronizeProvenanceCellSummary(provenanceInOut, sourceCell);
    }

    // Pass 2: Credit mantle-recycled cohorts and emplace arc magma into overriding lowerCrust and upperCrust.
    for (std::size_t transferIndex = 0U; transferIndex < transfers.size(); ++transferIndex) {
        const auto& transfer = transfers[transferIndex];
        const auto& bundle = withdrawnBundles[transferIndex];
        if (!(bundle.massKilograms > 0.0)) {
            continue;
        }
        const std::span<const double> bundleCohorts(
            cohortCount > 0U ? (withdrawnCohortTable.data() + (transferIndex * cohortCount)) : nullptr, cohortCount);

        double totalArcMass = 0.0;
        const std::size_t arcCount = std::min<std::size_t>(transfer.arcTargetCount, maximumProvenanceArcTargets);
        for (std::size_t slot = 0U; slot < arcCount; ++slot) {
            if (transfer.arcTargetCells[slot] < cellCount) {
                totalArcMass += std::max(transfer.arcTargetLowerMassesKilograms[slot], 0.0) +
                                std::max(transfer.arcTargetUpperMassesKilograms[slot], 0.0);
            }
        }
        const double recycledMass = std::max(transfer.recycledToMantleMassKilograms, 0.0);
        const double destinationTotalMass = recycledMass + totalArcMass;
        if (!(destinationTotalMass > 0.0)) {
            for (std::uint32_t cohortIndex = 0U; cohortIndex < cohortCount; ++cohortIndex) {
                world::accumulate(recycledCohortSums[cohortIndex], bundleCohorts[cohortIndex]);
            }
            continue;
        }

        const double recycledShare = recycledMass / destinationTotalMass;
        for (std::uint32_t cohortIndex = 0U; cohortIndex < cohortCount; ++cohortIndex) {
            world::accumulate(recycledCohortSums[cohortIndex], recycledShare * bundleCohorts[cohortIndex]);
        }

        const auto emplaceArcIntoTargetLayer = [&](std::uint32_t targetCell, std::uint32_t targetReservoir,
                                                   double requestedArcMass, bool updateExposure) {
            if (!(requestedArcMass > 0.0)) {
                return;
            }
            const double share = requestedArcMass / destinationTotalMass;
            const double emplacedMass = share * bundle.massKilograms;
            addScaledParcelToReservoirCell(provenanceInOut, targetReservoir, targetCell, emplacedMass,
                                           share * bundle.extractionFirst, share * bundle.extractionSecond,
                                           emplacedMass * centeredTimeSeconds,
                                           emplacedMass * centeredTimeSeconds * centeredTimeSeconds, bundleCohorts,
                                           share, updateExposure, eventTimeSeconds);
        };

        for (std::size_t slot = 0U; slot < arcCount; ++slot) {
            const std::uint32_t targetCell = transfer.arcTargetCells[slot];
            if (targetCell >= cellCount) {
                continue;
            }
            emplaceArcIntoTargetLayer(targetCell, provenanceLowerCrustReservoirIndex,
                                      std::max(transfer.arcTargetLowerMassesKilograms[slot], 0.0), false);
            emplaceArcIntoTargetLayer(targetCell, provenanceUpperCrustReservoirIndex,
                                      std::max(transfer.arcTargetUpperMassesKilograms[slot], 0.0), true);
            synchronizeProvenanceCellSummary(provenanceInOut, targetCell);
        }
    }

    provenanceInOut.truncatedTransferMassKilograms += world::combined(truncatedMassSum);
    for (std::uint32_t cohortIndex = 0U; cohortIndex < cohortCount; ++cohortIndex) {
        provenanceInOut.subductedToMantleMassKilograms[cohortIndex] += world::combined(recycledCohortSums[cohortIndex]);
    }
}

void applyProvenancePetrologyEvents(CrustalProvenanceState& provenanceInOut,
                                    std::span<const ProvenanceCellPetrologyEvent> events, double eventTimeSeconds) {
    const std::uint32_t cellCount = provenanceInOut.cellCount;
    if (events.empty() || !isCrustalProvenanceActive(provenanceInOut, cellCount)) {
        return;
    }
    const std::uint32_t cohortCount = provenanceInOut.cohortCount;
    const double centeredTimeSeconds = eventTimeSeconds - provenanceInOut.referenceEpochSeconds;
    std::vector<world::CompensatedSum> delaminatedCohortSums(cohortCount);
    std::vector<world::CompensatedSum> ablatedCohortSums(cohortCount);
    std::vector<world::CompensatedSum> convertedNonBuoyantCohortSums(cohortCount);
    world::CompensatedSum truncatedMassSum{};

    const auto recordConvertedNonBuoyant = [&](std::uint32_t reservoirIndex, std::uint32_t cellIndex,
                                               double convertedMassKilograms) noexcept {
        if (!(convertedMassKilograms > 0.0)) {
            return;
        }
        const auto& reservoir = provenanceInOut.reservoirs[reservoirIndex];
        const double layerMass = reservoir.extractionMassKilograms[cellIndex];
        if (!(layerMass > 0.0)) {
            return;
        }
        const double convertedFraction = std::clamp(convertedMassKilograms / layerMass, 0.0, 1.0);
        for (std::uint32_t cohortIndex = 0U; cohortIndex < cohortCount; ++cohortIndex) {
            const std::size_t rowOffset = static_cast<std::size_t>(cohortIndex) * cellCount;
            world::accumulate(convertedNonBuoyantCohortSums[cohortIndex],
                              convertedFraction * reservoir.cohortMassesKilograms[rowOffset + cellIndex]);
        }
    };

    const auto applyLayerExits = [&](std::uint32_t reservoirIndex, std::uint32_t cellIndex, double delaminatedMass,
                                     double ablatedMass) noexcept {
        const double totalExitMass = delaminatedMass + ablatedMass;
        if (!(totalExitMass > 0.0)) {
            return;
        }
        auto& reservoir = provenanceInOut.reservoirs[reservoirIndex];
        const double layerMass = reservoir.extractionMassKilograms[cellIndex];
        if (!(layerMass > 0.0)) {
            world::accumulate(truncatedMassSum, totalExitMass);
            return;
        }
        const double scale = (totalExitMass > layerMass) ? (layerMass / totalExitMass) : 1.0;
        if (totalExitMass > layerMass * (1.0 + 1.0e-5)) {
            world::accumulate(truncatedMassSum, totalExitMass - layerMass);
        }
        const double delaminatedFraction = (scale * delaminatedMass) / layerMass;
        const double ablatedFraction = (scale * ablatedMass) / layerMass;
        const double retainedFraction = std::clamp(1.0 - (delaminatedFraction + ablatedFraction), 0.0, 1.0);
        for (std::uint32_t cohortIndex = 0U; cohortIndex < cohortCount; ++cohortIndex) {
            const std::size_t rowOffset = static_cast<std::size_t>(cohortIndex) * cellCount;
            const double cohortMass = reservoir.cohortMassesKilograms[rowOffset + cellIndex];
            world::accumulate(delaminatedCohortSums[cohortIndex], delaminatedFraction * cohortMass);
            world::accumulate(ablatedCohortSums[cohortIndex], ablatedFraction * cohortMass);
            reservoir.cohortMassesKilograms[rowOffset + cellIndex] = retainedFraction * cohortMass;
        }
        reservoir.extractionMassKilograms[cellIndex] = retainedFraction * layerMass;
        reservoir.extractionFirstTimeMomentKilogramSeconds[cellIndex] *= retainedFraction;
        reservoir.extractionSecondTimeMomentKilogramSecondsSquared[cellIndex] *= retainedFraction;
        reservoir.crystallizationFirstTimeMomentKilogramSeconds[cellIndex] *= retainedFraction;
        reservoir.crystallizationSecondTimeMomentKilogramSecondsSquared[cellIndex] *= retainedFraction;
    };

    for (const auto& event : events) {
        const std::uint32_t cellIndex = event.cellIndex;
        if (cellIndex >= cellCount) {
            continue;
        }

        // 1. Upper-crust metamorphism conversion and thermal root ablation (strictly on upperCrust reservoir).
        recordConvertedNonBuoyant(provenanceUpperCrustReservoirIndex, cellIndex,
                                  event.upperConvertedNonBuoyantMassKilograms);
        applyLayerExits(provenanceUpperCrustReservoirIndex, cellIndex, 0.0,
                        std::max(event.upperAblatedMassKilograms, 0.0));

        // 2. Lower-crust metamorphism/restite non-buoyant conversion (strictly on lowerCrust reservoir).
        recordConvertedNonBuoyant(provenanceLowerCrustReservoirIndex, cellIndex,
                                  event.lowerConvertedNonBuoyantMassKilograms);

        // 3. Lower-crustal anatectic partial melt transfers mass, extraction moments, and cohorts from lowerCrust
        //    into upperCrust while resetting crystallization time of the newly emplaced melt to eventTimeSeconds.
        if (event.anatecticLowerToUpperMassKilograms > 0.0) {
            auto& lowerReservoir = provenanceInOut.reservoirs[provenanceLowerCrustReservoirIndex];
            auto& upperReservoir = provenanceInOut.reservoirs[provenanceUpperCrustReservoirIndex];
            const double lowerMass = lowerReservoir.extractionMassKilograms[cellIndex];
            if (lowerMass > 0.0) {
                const double effectiveMeltMass = std::min(event.anatecticLowerToUpperMassKilograms, lowerMass);
                if (event.anatecticLowerToUpperMassKilograms > lowerMass * (1.0 + 1.0e-5)) {
                    world::accumulate(truncatedMassSum, event.anatecticLowerToUpperMassKilograms - lowerMass);
                }
                const double meltFraction = std::clamp(effectiveMeltMass / lowerMass, 0.0, 1.0);
                const double retainedFraction = 1.0 - meltFraction;

                const double movedExtractionFirst =
                    meltFraction * lowerReservoir.extractionFirstTimeMomentKilogramSeconds[cellIndex];
                const double movedExtractionSecond =
                    meltFraction * lowerReservoir.extractionSecondTimeMomentKilogramSecondsSquared[cellIndex];

                lowerReservoir.extractionMassKilograms[cellIndex] = retainedFraction * lowerMass;
                lowerReservoir.extractionFirstTimeMomentKilogramSeconds[cellIndex] *= retainedFraction;
                lowerReservoir.extractionSecondTimeMomentKilogramSecondsSquared[cellIndex] *= retainedFraction;
                lowerReservoir.crystallizationFirstTimeMomentKilogramSeconds[cellIndex] *= retainedFraction;
                lowerReservoir.crystallizationSecondTimeMomentKilogramSecondsSquared[cellIndex] *= retainedFraction;

                const double priorUpperMass = upperReservoir.extractionMassKilograms[cellIndex];
                upperReservoir.extractionMassKilograms[cellIndex] = priorUpperMass + effectiveMeltMass;
                upperReservoir.extractionFirstTimeMomentKilogramSeconds[cellIndex] += movedExtractionFirst;
                upperReservoir.extractionSecondTimeMomentKilogramSecondsSquared[cellIndex] += movedExtractionSecond;
                upperReservoir.crystallizationFirstTimeMomentKilogramSeconds[cellIndex] +=
                    effectiveMeltMass * centeredTimeSeconds;
                upperReservoir.crystallizationSecondTimeMomentKilogramSecondsSquared[cellIndex] +=
                    effectiveMeltMass * centeredTimeSeconds * centeredTimeSeconds;
                applyExposureUpdateOnAddition(priorUpperMass, effectiveMeltMass, eventTimeSeconds,
                                              upperReservoir.lastExposureTimeSeconds[cellIndex]);

                for (std::uint32_t cohortIndex = 0U; cohortIndex < cohortCount; ++cohortIndex) {
                    const std::size_t rowOffset = static_cast<std::size_t>(cohortIndex) * cellCount;
                    const double lowerCohort = lowerReservoir.cohortMassesKilograms[rowOffset + cellIndex];
                    const double movedCohort = meltFraction * lowerCohort;
                    lowerReservoir.cohortMassesKilograms[rowOffset + cellIndex] = retainedFraction * lowerCohort;
                    upperReservoir.cohortMassesKilograms[rowOffset + cellIndex] += movedCohort;
                }
            }
        }

        // 4. Post-anatexis lower-crustal delamination and thermal ablation.
        applyLayerExits(provenanceLowerCrustReservoirIndex, cellIndex,
                        std::max(event.lowerDelaminatedMassKilograms, 0.0),
                        std::max(event.lowerAblatedMassKilograms, 0.0));

        synchronizeProvenanceCellSummary(provenanceInOut, cellIndex);
    }

    provenanceInOut.truncatedTransferMassKilograms += world::combined(truncatedMassSum);
    for (std::uint32_t cohortIndex = 0U; cohortIndex < cohortCount; ++cohortIndex) {
        provenanceInOut.delaminatedToMantleMassKilograms[cohortIndex] +=
            world::combined(delaminatedCohortSums[cohortIndex]);
        provenanceInOut.ablatedMassKilograms[cohortIndex] += world::combined(ablatedCohortSums[cohortIndex]);
        provenanceInOut.petrologyConvertedNonBuoyantMassKilograms[cohortIndex] +=
            world::combined(convertedNonBuoyantCohortSums[cohortIndex]);
    }
}

double computeCellMeanExtractionAgeSeconds(const CrustalProvenanceState& provenance, std::uint32_t cellIndex) noexcept {
    if (cellIndex >= provenance.cellCount || !isCrustalProvenanceActive(provenance, provenance.cellCount)) {
        return 0.0;
    }
    double totalMass = 0.0;
    double totalFirstMoment = 0.0;
    for (std::uint32_t reservoirIndex = 0U; reservoirIndex < provenanceSolidLayerReservoirCount; ++reservoirIndex) {
        totalMass += provenance.reservoirs[reservoirIndex].extractionMassKilograms[cellIndex];
        totalFirstMoment += provenance.reservoirs[reservoirIndex].extractionFirstTimeMomentKilogramSeconds[cellIndex];
    }
    if (!(totalMass > 0.0)) {
        return 0.0;
    }
    const double meanFormationTime = provenance.referenceEpochSeconds + (totalFirstMoment / totalMass);
    return std::max(0.0, provenance.currentElapsedSeconds - meanFormationTime);
}

double computeCellExtractionAgeVarianceSecondsSquared(const CrustalProvenanceState& provenance,
                                                      std::uint32_t cellIndex) noexcept {
    if (cellIndex >= provenance.cellCount || !isCrustalProvenanceActive(provenance, provenance.cellCount)) {
        return 0.0;
    }
    double totalMass = 0.0;
    double totalFirstMoment = 0.0;
    double totalSecondMoment = 0.0;
    for (std::uint32_t reservoirIndex = 0U; reservoirIndex < provenanceSolidLayerReservoirCount; ++reservoirIndex) {
        totalMass += provenance.reservoirs[reservoirIndex].extractionMassKilograms[cellIndex];
        totalFirstMoment += provenance.reservoirs[reservoirIndex].extractionFirstTimeMomentKilogramSeconds[cellIndex];
        totalSecondMoment +=
            provenance.reservoirs[reservoirIndex].extractionSecondTimeMomentKilogramSecondsSquared[cellIndex];
    }
    if (!(totalMass > 0.0)) {
        return 0.0;
    }
    const double meanOffset = totalFirstMoment / totalMass;
    const double secondMomentMean = totalSecondMoment / totalMass;
    return std::max(0.0, secondMomentMean - (meanOffset * meanOffset));
}

double computeCellMeanCrystallizationAgeSeconds(const CrustalProvenanceState& provenance,
                                                std::uint32_t cellIndex) noexcept {
    if (cellIndex >= provenance.cellCount || !isCrustalProvenanceActive(provenance, provenance.cellCount)) {
        return 0.0;
    }
    double totalMass = 0.0;
    double totalFirstMoment = 0.0;
    for (std::uint32_t reservoirIndex = 0U; reservoirIndex < provenanceSolidLayerReservoirCount; ++reservoirIndex) {
        totalMass += provenance.reservoirs[reservoirIndex].extractionMassKilograms[cellIndex];
        totalFirstMoment +=
            provenance.reservoirs[reservoirIndex].crystallizationFirstTimeMomentKilogramSeconds[cellIndex];
    }
    if (!(totalMass > 0.0)) {
        return 0.0;
    }
    const double meanCrystallizationTime = provenance.referenceEpochSeconds + (totalFirstMoment / totalMass);
    return std::max(0.0, provenance.currentElapsedSeconds - meanCrystallizationTime);
}

double computeReservoirCellCohortMassKilograms(const CrustalProvenanceState& provenance, std::uint32_t reservoirIndex,
                                               std::uint32_t cohortIndex, std::uint32_t cellIndex) noexcept {
    if (reservoirIndex >= provenanceReservoirCount || cohortIndex >= provenance.cohortCount ||
        cellIndex >= provenance.cellCount || !isCrustalProvenanceActive(provenance, provenance.cellCount)) {
        return 0.0;
    }
    const std::size_t rowOffset = static_cast<std::size_t>(cohortIndex) * provenance.cellCount;
    return provenance.reservoirs[reservoirIndex].cohortMassesKilograms[rowOffset + cellIndex];
}

double computeCellTotalCohortMassKilograms(const CrustalProvenanceState& provenance, std::uint32_t cohortIndex,
                                           std::uint32_t cellIndex) noexcept {
    if (cohortIndex >= provenance.cohortCount || cellIndex >= provenance.cellCount ||
        !isCrustalProvenanceActive(provenance, provenance.cellCount)) {
        return 0.0;
    }
    const std::size_t rowOffset = static_cast<std::size_t>(cohortIndex) * provenance.cellCount;
    double total = 0.0;
    for (std::uint32_t reservoirIndex = 0U; reservoirIndex < provenanceReservoirCount; ++reservoirIndex) {
        total += provenance.reservoirs[reservoirIndex].cohortMassesKilograms[rowOffset + cellIndex];
    }
    return total;
}

double computeCohortTotalAccountedMassKilograms(const CrustalProvenanceState& provenance,
                                                std::uint32_t cohortIndex) noexcept {
    if (cohortIndex >= provenance.cohortCount || !isCrustalProvenanceActive(provenance, provenance.cellCount)) {
        return 0.0;
    }
    world::CompensatedSum totalMassSum{};
    const std::size_t rowOffset = static_cast<std::size_t>(cohortIndex) * provenance.cellCount;
    for (std::uint32_t reservoirIndex = 0U; reservoirIndex < provenanceReservoirCount; ++reservoirIndex) {
        const auto& cohorts = provenance.reservoirs[reservoirIndex].cohortMassesKilograms;
        for (std::uint32_t cellIndex = 0U; cellIndex < provenance.cellCount; ++cellIndex) {
            world::accumulate(totalMassSum, cohorts[rowOffset + cellIndex]);
        }
    }
    world::accumulate(totalMassSum, provenance.subductedToMantleMassKilograms[cohortIndex]);
    world::accumulate(totalMassSum, provenance.delaminatedToMantleMassKilograms[cohortIndex]);
    world::accumulate(totalMassSum, provenance.ablatedMassKilograms[cohortIndex]);
    return world::combined(totalMassSum);
}

} // namespace derivean::simulation::crustalSurface
