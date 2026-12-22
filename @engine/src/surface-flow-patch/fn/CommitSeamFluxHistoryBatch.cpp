#include "surface-flow-patch/fn/CommitSeamFluxHistoryBatch.hpp"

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

} // namespace derivean::engine::surfaceFlowPatch
