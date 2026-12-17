// Cohesive conservative continuous-matter provenance transport (~540 lines): owns passive age-moment
// initialization, exact epoch shifting, parallel flux transport (q_ij * Z_i / M_i), subduction/arc
// splitting, petrologic exit ledgers, and exact conservation queries with zero physics feedback.
#include "crustal-surface/fn/TransportCrustalProvenance.hpp"

#include "crustal-surface/fn/StratigraphyMultiSpeciesInventory.hpp"
#include "matter/fn/MaterialTotals.hpp"
#include "work-queue/service/WorkQueue.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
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
            callback(begin, end);
        });
    } else {
        for (std::size_t chunkIndex = 0U; chunkIndex < chunkCount; ++chunkIndex) {
            const std::size_t begin = chunkIndex * provenanceChunkSize;
            const std::size_t end = std::min(begin + provenanceChunkSize, count);
            callback(begin, end);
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

} // namespace

bool isCrustalProvenanceActive(const CrustalProvenanceState& provenance, std::uint32_t expectedCellCount) noexcept {
    if (expectedCellCount == 0U || provenance.cellCount != expectedCellCount) {
        return false;
    }
    const auto expectedSize = static_cast<std::size_t>(expectedCellCount);
    const std::size_t expectedCohortEntries = static_cast<std::size_t>(provenance.cohortCount) * expectedSize;
    return provenance.extractionMassKilograms.size() == expectedSize &&
           provenance.extractionFirstTimeMomentKilogramSeconds.size() == expectedSize &&
           provenance.extractionSecondTimeMomentKilogramSecondsSquared.size() == expectedSize &&
           provenance.crystallizationFirstTimeMomentKilogramSeconds.size() == expectedSize &&
           provenance.crystallizationSecondTimeMomentKilogramSecondsSquared.size() == expectedSize &&
           provenance.lastExposureTimeSeconds.size() == expectedSize &&
           provenance.cohortMassesKilograms.size() == expectedCohortEntries &&
           provenance.subductedToMantleMassKilograms.size() == provenance.cohortCount &&
           provenance.delaminatedToMantleMassKilograms.size() == provenance.cohortCount &&
           provenance.ablatedMassKilograms.size() == provenance.cohortCount &&
           provenance.petrologyConvertedNonBuoyantMassKilograms.size() == provenance.cohortCount;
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
    provenance.extractionMassKilograms.assign(cellCount, 0.0);
    provenance.extractionFirstTimeMomentKilogramSeconds.assign(cellCount, 0.0);
    provenance.extractionSecondTimeMomentKilogramSecondsSquared.assign(cellCount, 0.0);
    provenance.crystallizationFirstTimeMomentKilogramSeconds.assign(cellCount, 0.0);
    provenance.crystallizationSecondTimeMomentKilogramSecondsSquared.assign(cellCount, 0.0);
    provenance.lastExposureTimeSeconds.assign(cellCount, initialElapsedSeconds);

    const double radiusMeters = std::max(state.planetRadiusMeters, 1.0);
    const double radiusSquared = radiusMeters * radiusMeters;
    std::array<SpeciesThicknessContribution, maximumIndexedSpeciesKey> entries{};
    for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        const double cellArea = radiusSquared * surfaceGrid.cellSolidAnglesSteradians[cellIndex];
        if (!(cellArea > 0.0)) {
            continue;
        }
        double totalCellMassKilograms = 0.0;
        for (std::uint32_t layerIndex = lowerCrustLayerIndex; layerIndex < crustalStratigraphyLayerCount;
             ++layerIndex) {
            if (cellIndex >= state.layerThicknessMeters[layerIndex].size() ||
                !(state.layerThicknessMeters[layerIndex][cellIndex] > 0.0F)) {
                continue;
            }
            const std::uint32_t entryCount = readLayerSpeciesThicknesses(state, layerIndex, cellIndex, entries,
                                                                         invalidStratigraphyInventorySlot, false);
            for (std::uint32_t entryIndex = 0U; entryIndex < entryCount; ++entryIndex) {
                const std::uint8_t speciesKey = entries[entryIndex].speciesKey;
                const double thickness = entries[entryIndex].thicknessMeters;
                if (speciesKey > 0U && thickness > 0.0) {
                    totalCellMassKilograms += thickness * cellArea * speciesReferenceDensity(lookup, speciesKey);
                }
            }
        }
        provenance.extractionMassKilograms[cellIndex] = totalCellMassKilograms;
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
    const std::size_t previousEntries = provenanceInOut.cohortMassesKilograms.size();
    provenanceInOut.cohortMassesKilograms.resize(previousEntries + cellCount, 0.0);
    for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        provenanceInOut.cohortMassesKilograms[previousEntries + cellIndex] =
            std::max(initialCellCohortMassesKilograms[cellIndex], 0.0);
    }
    provenanceInOut.subductedToMantleMassKilograms.push_back(0.0);
    provenanceInOut.delaminatedToMantleMassKilograms.push_back(0.0);
    provenanceInOut.ablatedMassKilograms.push_back(0.0);
    provenanceInOut.petrologyConvertedNonBuoyantMassKilograms.push_back(0.0);
    ++provenanceInOut.cohortCount;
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
    dispatchProvenanceChunks(cellCount, workQueue, [&](std::size_t beginCell, std::size_t endCell) noexcept {
        for (std::size_t cellIndex = beginCell; cellIndex < endCell; ++cellIndex) {
            const double massKilograms = provenanceInOut.extractionMassKilograms[cellIndex];
            shiftSingleMomentPair(massKilograms, epochShiftSeconds,
                                  provenanceInOut.extractionFirstTimeMomentKilogramSeconds[cellIndex],
                                  provenanceInOut.extractionSecondTimeMomentKilogramSecondsSquared[cellIndex]);
            shiftSingleMomentPair(massKilograms, epochShiftSeconds,
                                  provenanceInOut.crystallizationFirstTimeMomentKilogramSeconds[cellIndex],
                                  provenanceInOut.crystallizationSecondTimeMomentKilogramSecondsSquared[cellIndex]);
        }
    });
    provenanceInOut.referenceEpochSeconds = newReferenceEpochSeconds;
}

void injectMantleExtractionProvenance(CrustalProvenanceState& provenanceInOut, std::uint32_t cellIndex,
                                      double addedMassKilograms, double eventTimeSeconds,
                                      bool updateExposureTime) noexcept {
    if (!(addedMassKilograms > 0.0) || cellIndex >= provenanceInOut.extractionMassKilograms.size()) {
        return;
    }
    const double centeredTimeSeconds = eventTimeSeconds - provenanceInOut.referenceEpochSeconds;
    const double firstMomentDelta = addedMassKilograms * centeredTimeSeconds;
    const double secondMomentDelta = firstMomentDelta * centeredTimeSeconds;
    provenanceInOut.extractionMassKilograms[cellIndex] += addedMassKilograms;
    provenanceInOut.extractionFirstTimeMomentKilogramSeconds[cellIndex] += firstMomentDelta;
    provenanceInOut.extractionSecondTimeMomentKilogramSecondsSquared[cellIndex] += secondMomentDelta;
    provenanceInOut.crystallizationFirstTimeMomentKilogramSeconds[cellIndex] += firstMomentDelta;
    provenanceInOut.crystallizationSecondTimeMomentKilogramSecondsSquared[cellIndex] += secondMomentDelta;
    if (updateExposureTime && cellIndex < provenanceInOut.lastExposureTimeSeconds.size()) {
        provenanceInOut.lastExposureTimeSeconds[cellIndex] =
            std::max(provenanceInOut.lastExposureTimeSeconds[cellIndex], eventTimeSeconds);
    }
}

void transportProvenanceAlongApprovedFluxes(CrustalProvenanceState& provenanceInOut,
                                            std::span<const double> donorRequestedOutflowMassesKilograms,
                                            std::span<const std::uint8_t> incomingFluxCounts,
                                            std::span<const ProvenanceIncomingCellFlux> incomingFluxes,
                                            std::size_t maximumIncomingPerCell, core::WorkQueue* workQueue) {
    const std::uint32_t cellCount = provenanceInOut.cellCount;
    if (!isCrustalProvenanceActive(provenanceInOut, cellCount) ||
        donorRequestedOutflowMassesKilograms.size() != cellCount || incomingFluxCounts.size() != cellCount ||
        incomingFluxes.size() < static_cast<std::size_t>(cellCount) * maximumIncomingPerCell) {
        return;
    }

    const std::vector<double> priorMass = provenanceInOut.extractionMassKilograms;
    const std::vector<double> priorExtractionFirst = provenanceInOut.extractionFirstTimeMomentKilogramSeconds;
    const std::vector<double> priorExtractionSecond = provenanceInOut.extractionSecondTimeMomentKilogramSecondsSquared;
    const std::vector<double> priorCrystallizationFirst = provenanceInOut.crystallizationFirstTimeMomentKilogramSeconds;
    const std::vector<double> priorCrystallizationSecond =
        provenanceInOut.crystallizationSecondTimeMomentKilogramSecondsSquared;
    const std::vector<double> priorExposure = provenanceInOut.lastExposureTimeSeconds;
    const std::uint32_t cohortCount = provenanceInOut.cohortCount;
    const std::vector<double> priorCohorts = provenanceInOut.cohortMassesKilograms;

    std::vector<double> donorFluxScales(cellCount, 0.0);
    std::vector<double> donorOutflowFractions(cellCount, 0.0);
    dispatchProvenanceChunks(cellCount, workQueue, [&](std::size_t beginCell, std::size_t endCell) noexcept {
        for (std::size_t cellIndex = beginCell; cellIndex < endCell; ++cellIndex) {
            const double mass = priorMass[cellIndex];
            const double requested = donorRequestedOutflowMassesKilograms[cellIndex];
            if (!(mass > 0.0) || !(requested > 0.0)) {
                continue;
            }
            if (requested >= mass) {
                donorFluxScales[cellIndex] = mass / requested;
                donorOutflowFractions[cellIndex] = 1.0;
            } else {
                donorFluxScales[cellIndex] = 1.0;
                donorOutflowFractions[cellIndex] = requested / mass;
            }
        }
    });

    dispatchProvenanceChunks(cellCount, workQueue, [&](std::size_t beginCell, std::size_t endCell) noexcept {
        for (std::size_t cellIndex = beginCell; cellIndex < endCell; ++cellIndex) {
            const double outflowFraction = donorOutflowFractions[cellIndex];
            const std::uint8_t incomingCount = incomingFluxCounts[cellIndex];
            if (!(outflowFraction > 0.0) && incomingCount == 0U) {
                continue;
            }
            const double retainedFraction = std::clamp(1.0 - outflowFraction, 0.0, 1.0);
            double updatedMass = retainedFraction * priorMass[cellIndex];
            double updatedExtractionFirst = retainedFraction * priorExtractionFirst[cellIndex];
            double updatedExtractionSecond = retainedFraction * priorExtractionSecond[cellIndex];
            double updatedCrystallizationFirst = retainedFraction * priorCrystallizationFirst[cellIndex];
            double updatedCrystallizationSecond = retainedFraction * priorCrystallizationSecond[cellIndex];
            double updatedExposure = priorExposure[cellIndex];

            const ProvenanceIncomingCellFlux* incoming = incomingFluxes.data() + (cellIndex * maximumIncomingPerCell);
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
                updatedExposure = std::max(updatedExposure, priorExposure[donorCell]);
            }

            provenanceInOut.extractionMassKilograms[cellIndex] = updatedMass;
            provenanceInOut.extractionFirstTimeMomentKilogramSeconds[cellIndex] = updatedExtractionFirst;
            provenanceInOut.extractionSecondTimeMomentKilogramSecondsSquared[cellIndex] = updatedExtractionSecond;
            provenanceInOut.crystallizationFirstTimeMomentKilogramSeconds[cellIndex] = updatedCrystallizationFirst;
            provenanceInOut.crystallizationSecondTimeMomentKilogramSecondsSquared[cellIndex] =
                updatedCrystallizationSecond;
            provenanceInOut.lastExposureTimeSeconds[cellIndex] = updatedExposure;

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
                provenanceInOut.cohortMassesKilograms[rowOffset + cellIndex] = updatedCohortMass;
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

    struct SourceSnapshot {
        double massKilograms = 0.0;
        double extractionFirst = 0.0;
        double extractionSecond = 0.0;
        double crystallizationFirst = 0.0;
        double crystallizationSecond = 0.0;
    };

    std::vector<SourceSnapshot> sourceSnapshots(transfers.size());
    std::vector<double> sourceCohortSnapshots(transfers.size() * cohortCount, 0.0);
    for (std::size_t transferIndex = 0U; transferIndex < transfers.size(); ++transferIndex) {
        const std::uint32_t sourceCell = transfers[transferIndex].sourceCellIndex;
        if (sourceCell >= cellCount) {
            continue;
        }
        sourceSnapshots[transferIndex] = SourceSnapshot{
            .massKilograms = provenanceInOut.extractionMassKilograms[sourceCell],
            .extractionFirst = provenanceInOut.extractionFirstTimeMomentKilogramSeconds[sourceCell],
            .extractionSecond = provenanceInOut.extractionSecondTimeMomentKilogramSecondsSquared[sourceCell],
            .crystallizationFirst = provenanceInOut.crystallizationFirstTimeMomentKilogramSeconds[sourceCell],
            .crystallizationSecond = provenanceInOut.crystallizationSecondTimeMomentKilogramSecondsSquared[sourceCell],
        };
        for (std::uint32_t cohortIndex = 0U; cohortIndex < cohortCount; ++cohortIndex) {
            const std::size_t rowOffset = static_cast<std::size_t>(cohortIndex) * cellCount;
            sourceCohortSnapshots[(transferIndex * cohortCount) + cohortIndex] =
                provenanceInOut.cohortMassesKilograms[rowOffset + sourceCell];
        }
    }

    std::vector<world::CompensatedSum> recycledCohortSums(cohortCount);
    for (std::size_t transferIndex = 0U; transferIndex < transfers.size(); ++transferIndex) {
        const auto& transfer = transfers[transferIndex];
        const std::uint32_t sourceCell = transfer.sourceCellIndex;
        const auto& source = sourceSnapshots[transferIndex];
        if (sourceCell >= cellCount || !(source.massKilograms > 0.0)) {
            continue;
        }
        double totalArcMass = 0.0;
        const std::size_t arcCount = std::min<std::size_t>(transfer.arcTargetCount, maximumProvenanceArcTargets);
        for (std::size_t slot = 0U; slot < arcCount; ++slot) {
            if (transfer.arcTargetCells[slot] < cellCount && transfer.arcTargetMassesKilograms[slot] > 0.0) {
                totalArcMass += transfer.arcTargetMassesKilograms[slot];
            }
        }
        const double recycledMass = std::max(transfer.recycledToMantleMassKilograms, 0.0);
        const double totalRemovedMass = recycledMass + totalArcMass;
        if (!(totalRemovedMass > 0.0)) {
            continue;
        }
        const double scale =
            (totalRemovedMass > source.massKilograms) ? (source.massKilograms / totalRemovedMass) : 1.0;
        const double removedFraction = std::clamp((scale * totalRemovedMass) / source.massKilograms, 0.0, 1.0);
        const double recycledFraction = (scale * recycledMass) / source.massKilograms;

        provenanceInOut.extractionMassKilograms[sourceCell] =
            std::max(0.0, provenanceInOut.extractionMassKilograms[sourceCell] - (scale * totalRemovedMass));
        provenanceInOut.extractionFirstTimeMomentKilogramSeconds[sourceCell] -=
            removedFraction * source.extractionFirst;
        provenanceInOut.extractionSecondTimeMomentKilogramSecondsSquared[sourceCell] =
            std::max(0.0, provenanceInOut.extractionSecondTimeMomentKilogramSecondsSquared[sourceCell] -
                              (removedFraction * source.extractionSecond));
        provenanceInOut.crystallizationFirstTimeMomentKilogramSeconds[sourceCell] -=
            removedFraction * source.crystallizationFirst;
        provenanceInOut.crystallizationSecondTimeMomentKilogramSecondsSquared[sourceCell] =
            std::max(0.0, provenanceInOut.crystallizationSecondTimeMomentKilogramSecondsSquared[sourceCell] -
                              (removedFraction * source.crystallizationSecond));

        for (std::uint32_t cohortIndex = 0U; cohortIndex < cohortCount; ++cohortIndex) {
            const std::size_t rowOffset = static_cast<std::size_t>(cohortIndex) * cellCount;
            const double sourceCohortMass = sourceCohortSnapshots[(transferIndex * cohortCount) + cohortIndex];
            provenanceInOut.cohortMassesKilograms[rowOffset + sourceCell] =
                std::max(0.0, provenanceInOut.cohortMassesKilograms[rowOffset + sourceCell] -
                                  (removedFraction * sourceCohortMass));
            world::accumulate(recycledCohortSums[cohortIndex], recycledFraction * sourceCohortMass);
        }

        for (std::size_t slot = 0U; slot < arcCount; ++slot) {
            const std::uint32_t targetCell = transfer.arcTargetCells[slot];
            const double arcMass = transfer.arcTargetMassesKilograms[slot];
            if (targetCell >= cellCount || !(arcMass > 0.0)) {
                continue;
            }
            const double effectiveArcMass = scale * arcMass;
            const double arcFraction = effectiveArcMass / source.massKilograms;
            provenanceInOut.extractionMassKilograms[targetCell] += effectiveArcMass;
            provenanceInOut.extractionFirstTimeMomentKilogramSeconds[targetCell] +=
                arcFraction * source.extractionFirst;
            provenanceInOut.extractionSecondTimeMomentKilogramSecondsSquared[targetCell] +=
                arcFraction * source.extractionSecond;
            provenanceInOut.crystallizationFirstTimeMomentKilogramSeconds[targetCell] +=
                effectiveArcMass * centeredTimeSeconds;
            provenanceInOut.crystallizationSecondTimeMomentKilogramSecondsSquared[targetCell] +=
                effectiveArcMass * centeredTimeSeconds * centeredTimeSeconds;
            provenanceInOut.lastExposureTimeSeconds[targetCell] =
                std::max(provenanceInOut.lastExposureTimeSeconds[targetCell], eventTimeSeconds);
            for (std::uint32_t cohortIndex = 0U; cohortIndex < cohortCount; ++cohortIndex) {
                const std::size_t rowOffset = static_cast<std::size_t>(cohortIndex) * cellCount;
                const double sourceCohortMass = sourceCohortSnapshots[(transferIndex * cohortCount) + cohortIndex];
                provenanceInOut.cohortMassesKilograms[rowOffset + targetCell] += arcFraction * sourceCohortMass;
            }
        }
    }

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

    for (const auto& event : events) {
        const std::uint32_t cellIndex = event.cellIndex;
        if (cellIndex >= cellCount) {
            continue;
        }
        const double cellMass = provenanceInOut.extractionMassKilograms[cellIndex];
        if (!(cellMass > 0.0)) {
            continue;
        }

        if (event.convertedNonBuoyantMassKilograms > 0.0) {
            const double convertedFraction = std::clamp(event.convertedNonBuoyantMassKilograms / cellMass, 0.0, 1.0);
            for (std::uint32_t cohortIndex = 0U; cohortIndex < cohortCount; ++cohortIndex) {
                const std::size_t rowOffset = static_cast<std::size_t>(cohortIndex) * cellCount;
                world::accumulate(convertedNonBuoyantCohortSums[cohortIndex],
                                  convertedFraction * provenanceInOut.cohortMassesKilograms[rowOffset + cellIndex]);
            }
        }

        if (event.anatecticMeltMassKilograms > 0.0) {
            const double meltFraction = std::clamp(event.anatecticMeltMassKilograms / cellMass, 0.0, 1.0);
            const double preservedFraction = 1.0 - meltFraction;
            const double effectiveMeltMass = meltFraction * cellMass;
            provenanceInOut.crystallizationFirstTimeMomentKilogramSeconds[cellIndex] =
                (preservedFraction * provenanceInOut.crystallizationFirstTimeMomentKilogramSeconds[cellIndex]) +
                (effectiveMeltMass * centeredTimeSeconds);
            provenanceInOut.crystallizationSecondTimeMomentKilogramSecondsSquared[cellIndex] =
                (preservedFraction * provenanceInOut.crystallizationSecondTimeMomentKilogramSecondsSquared[cellIndex]) +
                (effectiveMeltMass * centeredTimeSeconds * centeredTimeSeconds);
        }

        const double delaminatedMass = std::max(event.delaminatedMassKilograms, 0.0);
        const double ablatedMass = std::max(event.ablatedMassKilograms, 0.0);
        const double totalExitMass = delaminatedMass + ablatedMass;
        if (totalExitMass > 0.0) {
            const double scale = (totalExitMass > cellMass) ? (cellMass / totalExitMass) : 1.0;
            const double delaminatedFraction = (scale * delaminatedMass) / cellMass;
            const double ablatedFraction = (scale * ablatedMass) / cellMass;
            const double retainedFraction = std::clamp(1.0 - (delaminatedFraction + ablatedFraction), 0.0, 1.0);

            for (std::uint32_t cohortIndex = 0U; cohortIndex < cohortCount; ++cohortIndex) {
                const std::size_t rowOffset = static_cast<std::size_t>(cohortIndex) * cellCount;
                const double cohortMass = provenanceInOut.cohortMassesKilograms[rowOffset + cellIndex];
                world::accumulate(delaminatedCohortSums[cohortIndex], delaminatedFraction * cohortMass);
                world::accumulate(ablatedCohortSums[cohortIndex], ablatedFraction * cohortMass);
                provenanceInOut.cohortMassesKilograms[rowOffset + cellIndex] = retainedFraction * cohortMass;
            }
            provenanceInOut.extractionMassKilograms[cellIndex] = retainedFraction * cellMass;
            provenanceInOut.extractionFirstTimeMomentKilogramSeconds[cellIndex] *= retainedFraction;
            provenanceInOut.extractionSecondTimeMomentKilogramSecondsSquared[cellIndex] *= retainedFraction;
            provenanceInOut.crystallizationFirstTimeMomentKilogramSeconds[cellIndex] *= retainedFraction;
            provenanceInOut.crystallizationSecondTimeMomentKilogramSecondsSquared[cellIndex] *= retainedFraction;
        }
    }

    for (std::uint32_t cohortIndex = 0U; cohortIndex < cohortCount; ++cohortIndex) {
        provenanceInOut.delaminatedToMantleMassKilograms[cohortIndex] +=
            world::combined(delaminatedCohortSums[cohortIndex]);
        provenanceInOut.ablatedMassKilograms[cohortIndex] += world::combined(ablatedCohortSums[cohortIndex]);
        provenanceInOut.petrologyConvertedNonBuoyantMassKilograms[cohortIndex] +=
            world::combined(convertedNonBuoyantCohortSums[cohortIndex]);
    }
}

double computeCellMeanExtractionAgeSeconds(const CrustalProvenanceState& provenance, std::uint32_t cellIndex) noexcept {
    if (cellIndex >= provenance.extractionMassKilograms.size()) {
        return 0.0;
    }
    const double mass = provenance.extractionMassKilograms[cellIndex];
    if (!(mass > 0.0)) {
        return 0.0;
    }
    const double meanFormationTime =
        provenance.referenceEpochSeconds + (provenance.extractionFirstTimeMomentKilogramSeconds[cellIndex] / mass);
    return std::max(0.0, provenance.currentElapsedSeconds - meanFormationTime);
}

double computeCellExtractionAgeVarianceSecondsSquared(const CrustalProvenanceState& provenance,
                                                      std::uint32_t cellIndex) noexcept {
    if (cellIndex >= provenance.extractionMassKilograms.size()) {
        return 0.0;
    }
    const double mass = provenance.extractionMassKilograms[cellIndex];
    if (!(mass > 0.0)) {
        return 0.0;
    }
    const double meanOffset = provenance.extractionFirstTimeMomentKilogramSeconds[cellIndex] / mass;
    const double secondMomentMean = provenance.extractionSecondTimeMomentKilogramSecondsSquared[cellIndex] / mass;
    return std::max(0.0, secondMomentMean - (meanOffset * meanOffset));
}

double computeCellMeanCrystallizationAgeSeconds(const CrustalProvenanceState& provenance,
                                                std::uint32_t cellIndex) noexcept {
    if (cellIndex >= provenance.extractionMassKilograms.size()) {
        return 0.0;
    }
    const double mass = provenance.extractionMassKilograms[cellIndex];
    if (!(mass > 0.0)) {
        return 0.0;
    }
    const double meanCrystallizationTime =
        provenance.referenceEpochSeconds + (provenance.crystallizationFirstTimeMomentKilogramSeconds[cellIndex] / mass);
    return std::max(0.0, provenance.currentElapsedSeconds - meanCrystallizationTime);
}

double computeCohortTotalAccountedMassKilograms(const CrustalProvenanceState& provenance,
                                                std::uint32_t cohortIndex) noexcept {
    if (cohortIndex >= provenance.cohortCount || !isCrustalProvenanceActive(provenance, provenance.cellCount)) {
        return 0.0;
    }
    world::CompensatedSum totalMassSum{};
    const std::size_t rowOffset = static_cast<std::size_t>(cohortIndex) * provenance.cellCount;
    for (std::uint32_t cellIndex = 0U; cellIndex < provenance.cellCount; ++cellIndex) {
        world::accumulate(totalMassSum, provenance.cohortMassesKilograms[rowOffset + cellIndex]);
    }
    world::accumulate(totalMassSum, provenance.subductedToMantleMassKilograms[cohortIndex]);
    world::accumulate(totalMassSum, provenance.delaminatedToMantleMassKilograms[cohortIndex]);
    world::accumulate(totalMassSum, provenance.ablatedMassKilograms[cohortIndex]);
    return world::combined(totalMassSum);
}

} // namespace derivean::simulation::crustalSurface
