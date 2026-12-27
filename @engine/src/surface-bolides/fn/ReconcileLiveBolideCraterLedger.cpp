#include "surface-bolides/fn/EvaluateLiveBolideCraterLedger.hpp"

#include <memory>
#include <utility>

namespace derivean::engine::surfaceBolides {

std::shared_ptr<const LiveBolideCraterLedger> reconcileLiveBolideCraterLedgerWithCommittedBombardment(
    const std::shared_ptr<const LiveBolideCraterLedger>& ledger,
    const ExactBolideTimestamp& committedBombardmentTimestamp, bool retireNonMacroLocalEntries) {
    const bool hasCommittedBombardmentTimestamp =
        committedBombardmentTimestamp.wholeSeconds > 0 || committedBombardmentTimestamp.fractionalSeconds > 0.0;
    if (!ledger || (ledger->craters.empty() && ledger->depositedVoxelPatches.empty()) ||
        (!retireNonMacroLocalEntries && !hasCommittedBombardmentTimestamp)) {
        return ledger;
    }
    const auto shouldRetireEntry = [&](bool isMacroStreamEvent, const ExactBolideTimestamp& entryTimestamp) noexcept {
        if (retireNonMacroLocalEntries && !isMacroStreamEvent) {
            return true;
        }
        return isMacroStreamEvent && hasCommittedBombardmentTimestamp && entryTimestamp < committedBombardmentTimestamp;
    };
    bool anyRetiredItem = false;
    for (const auto& craterEdit : ledger->craters) {
        if (shouldRetireEntry(craterEdit.isMacroStreamEvent, craterEdit.impactTimestamp)) {
            anyRetiredItem = true;
            break;
        }
    }
    if (!anyRetiredItem) {
        for (const auto& patch : ledger->depositedVoxelPatches) {
            if (shouldRetireEntry(patch.isMacroStreamEvent, patch.sourceImpactTimestamp)) {
                anyRetiredItem = true;
                break;
            }
        }
    }
    if (!anyRetiredItem) {
        return ledger;
    }
    auto reconciled = std::make_shared<LiveBolideCraterLedger>();
    reconciled->ledgerRevision = ledger->ledgerRevision + 1U;
    reconciled->thermalBucketRevision = ledger->thermalBucketRevision;
    reconciled->currentTimestamp = ledger->currentTimestamp;
    reconciled->craters.setMaximumRecordCount(ledger->craters.maximumRecordCount());
    reconciled->depositedVoxelPatches.setMaximumRecordCount(ledger->depositedVoxelPatches.maximumRecordCount());
    for (const auto& craterEdit : ledger->craters) {
        if (shouldRetireEntry(craterEdit.isMacroStreamEvent, craterEdit.impactTimestamp)) {
            continue;
        }
        if (auto appended = reconciled->craters.append(craterEdit); !appended) {
            return ledger;
        }
    }
    for (const auto& patch : ledger->depositedVoxelPatches) {
        if (shouldRetireEntry(patch.isMacroStreamEvent, patch.sourceImpactTimestamp)) {
            continue;
        }
        if (auto appended = reconciled->depositedVoxelPatches.append(patch); !appended) {
            return ledger;
        }
    }
    return hasActiveLiveBolideCraters(reconciled.get()) ? std::move(reconciled) : nullptr;
}

} // namespace derivean::engine::surfaceBolides
