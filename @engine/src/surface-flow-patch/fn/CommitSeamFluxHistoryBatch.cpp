#include "surface-flow-patch/fn/CommitSeamFluxHistoryBatch.hpp"

#include "frame-arena/fn/ArenaScratchContainers.hpp"
#include "frame-arena/service/ScopedFrameArenaCheckpoint.hpp"
#include "frame-arena/service/ThreadLocalFrameArena.hpp"
#include "surface-flow-patch/fn/InterDomainSeamFluxExchange.hpp"

#include <algorithm>
#include <cstddef>
#include <cstdint>
#include <utility>

namespace derivean::engine::surfaceFlowPatch {
namespace {

[[nodiscard]] std::uint8_t resolvePendingReceiverMaskForCommittedSeam(const PersistentSurfaceFlowStore& store,
                                                                      const WorldSurfaceFlowSeamKey& seamKey,
                                                                      std::uint64_t recordedSubstep,
                                                                      bool inspectHotAndArchivedTileSubsteps) noexcept {
    const auto tileAlreadyAhead = [&](const WorldSurfaceFlowTileKey& tileKey) noexcept {
        if (inspectHotAndArchivedTileSubsteps) {
            return resolveKnownCompletedSubstepsForTile(store, tileKey) >= recordedSubstep;
        }
        const auto knownIterator = store.tileLastKnownCompletedSubsteps.find(tileKey);
        return knownIterator != store.tileLastKnownCompletedSubsteps.end() && knownIterator->second >= recordedSubstep;
    };
    std::uint8_t receiverMask = 0U;
    if (!tileAlreadyAhead(seamKey.firstTileKey)) {
        receiverMask |= 0x1U;
    }
    if (!tileAlreadyAhead(seamKey.secondTileKey)) {
        receiverMask |= 0x2U;
    }
    return receiverMask != 0U ? receiverMask : static_cast<std::uint8_t>(0x3U);
}

} // namespace

SurfaceFlowSeamFluxHistoryChannel& acquireStagedSeamFluxHistory(const PersistentSurfaceFlowStore& store,
                                                                StagedSeamFluxHistoryBatch& stagedHistories,
                                                                const WorldSurfaceFlowSeamKey& seamKey) {
    auto stagedIterator = stagedHistories.find(seamKey);
    if (stagedIterator == stagedHistories.end()) {
        const auto existingIterator = store.seamFluxHistories.find(seamKey);
        SurfaceFlowSeamFluxHistoryChannel staged = existingIterator != store.seamFluxHistories.end()
                                                       ? existingIterator->second
                                                       : SurfaceFlowSeamFluxHistoryChannel{};
        if (staged.sourceRunIdentity() == 0U && store.sourceRunIdentity != 0U) {
            staged.setSessionIdentity(store.sourceRunIdentity, store.sourceMatterRevision);
        }
        stagedIterator = stagedHistories.emplace(seamKey, std::move(staged)).first;
    }
    return stagedIterator->second;
}

std::expected<void, std::string> stageCoupledSeamFluxRecords(
    const PersistentSurfaceFlowStore& store, const CoupledSurfaceFlowDomainLayout& layout,
    std::span<const std::vector<SurfaceFlowSeamFluxRecord>> substepSeamRecords,
    StagedSeamFluxHistoryBatch& stagedHistories) {
    for (std::size_t bindingIndex = 0U; bindingIndex < layout.seamBindings.size(); ++bindingIndex) {
        const auto& binding = layout.seamBindings[bindingIndex];
        auto& stagedHistory = acquireStagedSeamFluxHistory(store, stagedHistories, binding.descriptor.seamKey);
        for (const auto& stepRecords : substepSeamRecords) {
            if (bindingIndex < stepRecords.size()) {
                if (auto appended = appendSeamFluxRecordChecked(stagedHistory, stepRecords[bindingIndex]); !appended) {
                    return appended;
                }
            }
        }
    }
    return {};
}

std::expected<void, std::string> stageDeferredOuterSeamFluxRecords(
    const PersistentSurfaceFlowStore& store,
    std::span<const std::pair<WorldSurfaceFlowSeamKey, SurfaceFlowSeamFluxRecord>> pendingRecords,
    StagedSeamFluxHistoryBatch& stagedHistories) {
    for (const auto& [seamKey, record] : pendingRecords) {
        auto& stagedHistory = acquireStagedSeamFluxHistory(store, stagedHistories, seamKey);
        if (auto appended = appendSeamFluxRecordChecked(stagedHistory, record); !appended) {
            return appended;
        }
    }
    return {};
}

void commitCoupledSeamEdgeDischarges(PersistentSurfaceFlowStore& store, const CoupledSurfaceFlowDomainLayout& layout) {
    for (const auto& binding : layout.seamBindings) {
        auto& seamDischarges = store.seamEdgeDischargesSquareMetersPerSecond[binding.descriptor.seamKey];
        seamDischarges.resize(binding.edgeCount);
        std::copy_n(store.coupledStateBuffer.edgeUnitDischargesSquareMetersPerSecond.begin() +
                        static_cast<std::ptrdiff_t>(binding.edgeOffset),
                    binding.edgeCount, seamDischarges.begin());
    }
}

void commitStagedSeamFluxHistoryBatch(PersistentSurfaceFlowStore& store, StagedSeamFluxHistoryBatch& stagedHistories) {
    for (auto& [seamKey, stagedHistory] : stagedHistories) {
        store.seamFluxHistories.insert_or_assign(seamKey, std::move(stagedHistory));
    }
}

void commitDeferredOuterSeamObligations(
    PersistentSurfaceFlowStore& store,
    std::span<const std::pair<WorldSurfaceFlowSeamKey, SurfaceFlowSeamFluxRecord>> pendingRecords,
    bool inspectHotAndArchivedTileSubsteps) {
    for (const auto& [seamKey, record] : pendingRecords) {
        store.deferredOuterSeamKeys.insert(seamKey);
        auto [mandatoryIterator, inserted] =
            store.seamFirstMandatorySubsteps.try_emplace(seamKey, record.canonicalSubstepIndex);
        if (!inserted && record.canonicalSubstepIndex > 0U &&
            record.canonicalSubstepIndex < mandatoryIterator->second) {
            mandatoryIterator->second = record.canonicalSubstepIndex;
        }
        store.seamPendingReceiverMasks[seamKey] |= resolvePendingReceiverMaskForCommittedSeam(
            store, seamKey, record.canonicalSubstepIndex, inspectHotAndArchivedTileSubsteps);
    }
}

std::expected<void, std::string> validateArenaStagedSeamFluxBatches(
    const PersistentSurfaceFlowStore& store, const ArenaStagedSeamFluxBatch& coupledSeamBatch,
    const ArenaStagedSeamFluxBatch& deferredOuterSeamBatch) {
    if (coupledSeamBatch.entries.empty() && deferredOuterSeamBatch.entries.empty()) {
        return {};
    }
    frameArena::LinearBumpArena& scratchArena = frameArena::acquireCurrentThreadScratchArena();
    const frameArena::ScopedFrameArenaCheckpoint scratchCheckpoint{scratchArena};
    auto uniqueSeamKeys = frameArena::makeArenaVector<WorldSurfaceFlowSeamKey>(
        scratchArena, coupledSeamBatch.entries.size() + deferredOuterSeamBatch.entries.size());
    const auto collectDistinctKeys = [&](const ArenaStagedSeamFluxBatch& batch) {
        for (const auto& entry : batch.entries) {
            if (std::ranges::find(uniqueSeamKeys, entry.seamKey) == uniqueSeamKeys.end()) {
                uniqueSeamKeys.push_back(entry.seamKey);
            }
        }
    };
    collectDistinctKeys(coupledSeamBatch);
    collectDistinctKeys(deferredOuterSeamBatch);

    auto seamViews = frameArena::makeArenaVector<SurfaceFlowSeamFluxView>(scratchArena, 16U);
    static const SurfaceFlowSeamFluxHistoryChannel emptyChannel{};
    for (const WorldSurfaceFlowSeamKey& seamKey : uniqueSeamKeys) {
        seamViews.clear();
        for (const auto& entry : coupledSeamBatch.entries) {
            if (entry.seamKey == seamKey) {
                seamViews.push_back(coupledSeamBatch.buildFluxView(entry));
            }
        }
        for (const auto& entry : deferredOuterSeamBatch.entries) {
            if (entry.seamKey == seamKey) {
                seamViews.push_back(deferredOuterSeamBatch.buildFluxView(entry));
            }
        }
        const auto existingIterator = store.seamFluxHistories.find(seamKey);
        const SurfaceFlowSeamFluxHistoryChannel& targetChannel =
            existingIterator != store.seamFluxHistories.end() ? existingIterator->second : emptyChannel;
        if (auto validated = targetChannel.validateAppendViewBatch(seamViews); !validated) {
            return validated;
        }
    }
    return {};
}

void commitArenaStagedSeamFluxBatches(PersistentSurfaceFlowStore& store,
                                      const ArenaStagedSeamFluxBatch& coupledSeamBatch,
                                      const ArenaStagedSeamFluxBatch& deferredOuterSeamBatch) {
    const auto appendBatch = [&](const ArenaStagedSeamFluxBatch& batch) {
        for (const auto& entry : batch.entries) {
            auto& channel = store.seamFluxHistories[entry.seamKey];
            if (channel.sourceRunIdentity() == 0U && store.sourceRunIdentity != 0U) {
                channel.setSessionIdentity(store.sourceRunIdentity, store.sourceMatterRevision);
            }
            if (const auto appended = channel.appendViewChecked(batch.buildFluxView(entry)); !appended) {
                return;
            }
        }
    };
    appendBatch(coupledSeamBatch);
    appendBatch(deferredOuterSeamBatch);
}

void commitDeferredOuterSeamObligationsFromBatch(PersistentSurfaceFlowStore& store,
                                                 const ArenaStagedSeamFluxBatch& deferredOuterSeamBatch,
                                                 bool inspectHotAndArchivedTileSubsteps) {
    for (const auto& entry : deferredOuterSeamBatch.entries) {
        store.deferredOuterSeamKeys.insert(entry.seamKey);
        auto [mandatoryIterator, inserted] =
            store.seamFirstMandatorySubsteps.try_emplace(entry.seamKey, entry.canonicalSubstepIndex);
        if (!inserted && entry.canonicalSubstepIndex > 0U && entry.canonicalSubstepIndex < mandatoryIterator->second) {
            mandatoryIterator->second = entry.canonicalSubstepIndex;
        }
        store.seamPendingReceiverMasks[entry.seamKey] |= resolvePendingReceiverMaskForCommittedSeam(
            store, entry.seamKey, entry.canonicalSubstepIndex, inspectHotAndArchivedTileSubsteps);
    }
}

} // namespace derivean::engine::surfaceFlowPatch
