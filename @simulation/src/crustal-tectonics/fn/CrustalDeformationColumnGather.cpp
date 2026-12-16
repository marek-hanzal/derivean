#include "crustal-tectonics/fn/CrustalDeformationColumnGather.hpp"

#include "matter/fn/MaterialTotals.hpp"
#include "work-queue/service/WorkQueue.hpp"

#include <algorithm>
#include <array>

namespace derivean::simulation::crustalTectonics {
namespace {

constexpr std::size_t maximumStackSpeciesCount = 32U;

template <std::size_t FixedSpeciesCount>
void executeColumnGatherPass(const CrustalDeformationGatherInputs& inputs,
                             std::vector<world::CompensatedSum>& chunkTransferredMasses,
                             std::vector<world::CompensatedSum>& chunkClippedVolumes,
                             std::vector<std::uint8_t>& chunkAnyTransfers, core::WorkQueue* workQueue) {
    const std::uint32_t columnCount = inputs.columnCount;
    const std::size_t speciesCount = FixedSpeciesCount != 0U ? FixedSpeciesCount : inputs.speciesCount;
    const std::size_t columnChunkCount =
        (static_cast<std::size_t>(columnCount) + crustalDeformationColumnChunkSize - 1U) /
        crustalDeformationColumnChunkSize;

    const auto processChunk = [&](std::size_t chunkIndex) {
        const std::uint32_t beginColumn = static_cast<std::uint32_t>(chunkIndex * crustalDeformationColumnChunkSize);
        const std::uint32_t endColumn = static_cast<std::uint32_t>(std::min<std::size_t>(
            static_cast<std::size_t>(beginColumn) + crustalDeformationColumnChunkSize, columnCount));
        world::CompensatedSum localTransferred = chunkTransferredMasses[chunkIndex];
        world::CompensatedSum localClipped = chunkClippedVolumes[chunkIndex];
        std::uint8_t localAnyTransfer = chunkAnyTransfers[chunkIndex];

        std::array<double, (FixedSpeciesCount != 0U ? FixedSpeciesCount : maximumStackSpeciesCount)>
            stackIncomingSpecies{};
        std::vector<double> overflowIncomingSpecies;
        double* incomingSpecies = stackIncomingSpecies.data();
        if constexpr (FixedSpeciesCount == 0U) {
            if (speciesCount > stackIncomingSpecies.size()) {
                overflowIncomingSpecies.resize(speciesCount, 0.0);
                incomingSpecies = overflowIncomingSpecies.data();
            }
        }

        const double courantCap = inputs.courantCap;
        const double* plannedData = inputs.plannedEdgeVolumes;
        const double* currentSpeciesData = inputs.currentSpeciesMasses;
        double* nextSpeciesData = inputs.nextSpeciesMasses;
        const ColumnDonorTransferFactor* donorData = inputs.donorFactors;
        const double* currentRadiiData = inputs.currentRadii;
        const double* inverseSurfaceAreasData = inputs.inverseSurfaceAreas;
        const std::uint8_t* neighborCountsData = inputs.neighborCounts;
        const ColumnIncidentCrustalEdge* columnIncidentEdgesData = inputs.columnIncidentEdges;

        for (std::uint32_t column = beginColumn; column < endColumn; ++column) {
            const auto& selfDonor = donorData[column];
            const double selfCurrentVolume = selfDonor.currentVolumeCubicMeters;
            double totalOutflowFraction = 0.0;
            double incomingVolume = 0.0;
            double incomingEnergy = 0.0;
            double incomingMass = 0.0;
            bool hasIncoming = false;

            const std::uint8_t neighborCount = neighborCountsData[column];
            const ColumnIncidentCrustalEdge* incident =
                columnIncidentEdgesData + static_cast<std::size_t>(column) * maximumCrustalColumnNeighbors;
            for (std::uint8_t slot = 0U; slot < neighborCount; ++slot) {
                const double edgeVolume = plannedData[incident[slot].networkEdgeIndex];
                if (edgeVolume == 0.0) {
                    continue;
                }
                const double directedVolume = static_cast<double>(incident[slot].directionSign) * edgeVolume;
                if (directedVolume > 0.0) {
                    if (!(selfCurrentVolume > 0.0)) {
                        continue;
                    }
                    const double rawDonorFraction = directedVolume * selfDonor.scaleOverVolume;
                    const double donorFraction = std::clamp(rawDonorFraction, 0.0, courantCap);
                    if (selfDonor.scaleFactor < 1.0 || rawDonorFraction > courantCap) {
                        const double appliedVolume = donorFraction * selfCurrentVolume;
                        if (directedVolume > appliedVolume) {
                            world::accumulate(localClipped, directedVolume - appliedVolume);
                        }
                    }
                    if (donorFraction > 0.0 && selfDonor.totalMassKilograms > 0.0) {
                        totalOutflowFraction += donorFraction;
                    }
                } else {
                    const std::uint32_t neighbor = incident[slot].neighborColumnIndex;
                    const auto& neighborDonor = donorData[neighbor];
                    if (!(neighborDonor.currentVolumeCubicMeters > 0.0) || !(neighborDonor.totalMassKilograms > 0.0)) {
                        continue;
                    }
                    const double neighborFraction =
                        std::clamp((-directedVolume) * neighborDonor.scaleOverVolume, 0.0, courantCap);
                    if (!(neighborFraction > 0.0)) {
                        continue;
                    }
                    if (!hasIncoming) {
                        for (std::size_t speciesIndex = 0U; speciesIndex < speciesCount; ++speciesIndex) {
                            incomingSpecies[speciesIndex] = 0.0;
                        }
                        hasIncoming = true;
                    }
                    const double* neighborSpecies =
                        currentSpeciesData + static_cast<std::size_t>(neighbor) * speciesCount;
                    for (std::size_t speciesIndex = 0U; speciesIndex < speciesCount; ++speciesIndex) {
                        incomingSpecies[speciesIndex] += neighborFraction * neighborSpecies[speciesIndex];
                    }
                    incomingMass += neighborFraction * neighborDonor.totalMassKilograms;
                    incomingEnergy += neighborFraction * neighborDonor.currentEnergyJoules;
                    incomingVolume += neighborFraction * neighborDonor.currentVolumeCubicMeters;
                }
            }

            const std::size_t selfSpeciesOffset = static_cast<std::size_t>(column) * speciesCount;
            const double* selfCurrentSpecies = currentSpeciesData + selfSpeciesOffset;
            double* selfNextSpecies = nextSpeciesData + selfSpeciesOffset;
            const double retainFraction = 1.0 - totalOutflowFraction;
            if (hasIncoming) {
                for (std::size_t speciesIndex = 0U; speciesIndex < speciesCount; ++speciesIndex) {
                    selfNextSpecies[speciesIndex] =
                        retainFraction * selfCurrentSpecies[speciesIndex] + incomingSpecies[speciesIndex];
                }
            } else if (totalOutflowFraction > 0.0) {
                for (std::size_t speciesIndex = 0U; speciesIndex < speciesCount; ++speciesIndex) {
                    selfNextSpecies[speciesIndex] = retainFraction * selfCurrentSpecies[speciesIndex];
                }
            } else {
                for (std::size_t speciesIndex = 0U; speciesIndex < speciesCount; ++speciesIndex) {
                    selfNextSpecies[speciesIndex] = selfCurrentSpecies[speciesIndex];
                }
            }

            double outflowVolume = 0.0;
            if (totalOutflowFraction > 0.0) {
                localAnyTransfer = 1U;
                world::accumulate(localTransferred, totalOutflowFraction * selfDonor.totalMassKilograms);
                outflowVolume = totalOutflowFraction * selfCurrentVolume;
            }
            inputs.nextTotalMasses[column] = retainFraction * selfDonor.totalMassKilograms + incomingMass;
            inputs.nextSurfaceEnergies[column] = retainFraction * selfDonor.currentEnergyJoules + incomingEnergy;
            inputs.nextVolumes[column] = (selfCurrentVolume - outflowVolume) + incomingVolume;
            inputs.nextRadii[column] =
                currentRadiiData[column] + (incomingVolume - outflowVolume) * inverseSurfaceAreasData[column];
        }

        chunkTransferredMasses[chunkIndex] = localTransferred;
        chunkClippedVolumes[chunkIndex] = localClipped;
        chunkAnyTransfers[chunkIndex] = localAnyTransfer;
    };

    if (workQueue != nullptr && columnChunkCount >= 2U) {
        workQueue->runBatch(columnChunkCount, processChunk);
    } else {
        for (std::size_t chunkIndex = 0U; chunkIndex < columnChunkCount; ++chunkIndex) {
            processChunk(chunkIndex);
        }
    }
}

} // namespace

void runCrustalDeformationColumnGatherPass(const CrustalDeformationGatherInputs& inputs,
                                           std::vector<world::CompensatedSum>& chunkTransferredMasses,
                                           std::vector<world::CompensatedSum>& chunkClippedVolumes,
                                           std::vector<std::uint8_t>& chunkAnyTransfers, core::WorkQueue* workQueue) {
    switch (inputs.speciesCount) {
    case 1U:
        executeColumnGatherPass<1U>(inputs, chunkTransferredMasses, chunkClippedVolumes, chunkAnyTransfers, workQueue);
        break;
    case 2U:
        executeColumnGatherPass<2U>(inputs, chunkTransferredMasses, chunkClippedVolumes, chunkAnyTransfers, workQueue);
        break;
    case 3U:
        executeColumnGatherPass<3U>(inputs, chunkTransferredMasses, chunkClippedVolumes, chunkAnyTransfers, workQueue);
        break;
    case 4U:
        executeColumnGatherPass<4U>(inputs, chunkTransferredMasses, chunkClippedVolumes, chunkAnyTransfers, workQueue);
        break;
    case 5U:
        executeColumnGatherPass<5U>(inputs, chunkTransferredMasses, chunkClippedVolumes, chunkAnyTransfers, workQueue);
        break;
    case 6U:
        executeColumnGatherPass<6U>(inputs, chunkTransferredMasses, chunkClippedVolumes, chunkAnyTransfers, workQueue);
        break;
    default:
        executeColumnGatherPass<0U>(inputs, chunkTransferredMasses, chunkClippedVolumes, chunkAnyTransfers, workQueue);
        break;
    }
}

} // namespace derivean::simulation::crustalTectonics
