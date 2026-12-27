#pragma once

#include "seismic-mechanics/fn/EvaluateLiveSeismicLedger.hpp"
#include "surface-bolides/fn/EvaluateLiveBolideCraterLedger.hpp"
#include "surface-relief/schema/LocalSurfaceFlowSnapshot.hpp"

#include <bit>
#include <cstdint>

namespace derivean::engine::surfaceExplorer::detail {

inline void mixWaterCollisionSignatureValue(std::uint64_t& signatureInOut, std::uint64_t value) noexcept {
    signatureInOut ^= value + 0x9E3779B97F4A7C15ULL + (signatureInOut << 6U) + (signatureInOut >> 2U);
}

inline void mixWaterCollisionSignatureDouble(std::uint64_t& signatureInOut, double value) noexcept {
    mixWaterCollisionSignatureValue(signatureInOut, std::bit_cast<std::uint64_t>(value == 0.0 ? 0.0 : value));
}

[[nodiscard]] inline std::uint64_t computeLocalFlowWaterCollisionSignature(
    const LocalSurfaceFlowSnapshot& localFlow) noexcept {
    std::uint64_t signature = 0x3C6EF372FE94F82BULL;
    mixWaterCollisionSignatureValue(signature, static_cast<std::uint64_t>(localFlow.fluidKind));
    mixWaterCollisionSignatureDouble(signature, localFlow.centerDirectionUnit.x);
    mixWaterCollisionSignatureDouble(signature, localFlow.centerDirectionUnit.y);
    mixWaterCollisionSignatureDouble(signature, localFlow.centerDirectionUnit.z);
    mixWaterCollisionSignatureDouble(signature, localFlow.halfExtentMeters);
    mixWaterCollisionSignatureValue(signature, localFlow.gridSideCells);
    mixWaterCollisionSignatureDouble(signature, localFlow.peakSolidifiedThicknessMeters);
    mixWaterCollisionSignatureDouble(signature, localFlow.maximumElevationMeters);
    return signature;
}

inline void mixDepositedVoxelPatchSignature(std::uint64_t& signatureInOut,
                                            const depositedVoxelGrid::DepositedVoxelChartPatch& patch) noexcept {
    mixWaterCollisionSignatureValue(signatureInOut, patch.columns.size());
    mixWaterCollisionSignatureValue(signatureInOut, static_cast<std::uint32_t>(patch.minimumCellX));
    mixWaterCollisionSignatureValue(signatureInOut, static_cast<std::uint32_t>(patch.minimumCellY));
    mixWaterCollisionSignatureValue(signatureInOut, static_cast<std::uint32_t>(patch.maximumCellX));
    mixWaterCollisionSignatureValue(signatureInOut, static_cast<std::uint32_t>(patch.maximumCellY));
    mixWaterCollisionSignatureDouble(signatureInOut, patch.maximumAddedHeightMeters);
}

[[nodiscard]] inline std::uint64_t computeLiveBolideLedgerGeometrySignature(
    const surfaceBolides::LiveBolideCraterLedger& ledger) noexcept {
    std::uint64_t signature = 0x517CC1B727220A95ULL;
    mixWaterCollisionSignatureValue(signature, ledger.craters.size());
    for (const auto& craterEdit : ledger.craters) {
        mixWaterCollisionSignatureDouble(signature, craterEdit.crater.centerDirectionX);
        mixWaterCollisionSignatureDouble(signature, craterEdit.crater.centerDirectionY);
        mixWaterCollisionSignatureDouble(signature, craterEdit.crater.centerDirectionZ);
        mixWaterCollisionSignatureDouble(signature, craterEdit.crater.rimRadiusMeters);
        mixWaterCollisionSignatureDouble(signature, craterEdit.crater.excavationDepthMeters);
        mixWaterCollisionSignatureDouble(signature, craterEdit.crater.rimHeightMeters);
        mixWaterCollisionSignatureValue(
            signature, static_cast<std::uint64_t>(
                           surfaceBolides::evaluateBolideCraterExcavationStep(craterEdit, ledger.currentTimestamp)));
    }
    mixWaterCollisionSignatureValue(signature, ledger.depositedVoxelPatches.size());
    for (const auto& patch : ledger.depositedVoxelPatches) {
        mixDepositedVoxelPatchSignature(signature, patch);
    }
    return signature;
}

[[nodiscard]] inline std::uint64_t computeLiveSeismicLedgerGeometrySignature(
    const seismicMechanics::LiveSeismicLedger& ledger) noexcept {
    std::uint64_t signature = 0x2545F4914F6CDD1DULL;
    mixWaterCollisionSignatureValue(signature, ledger.fissures.size());
    for (const auto& fissure : ledger.fissures) {
        mixWaterCollisionSignatureValue(signature, fissure.eventIdentifier);
        mixWaterCollisionSignatureDouble(signature, fissure.centerDirectionUnit.x);
        mixWaterCollisionSignatureDouble(signature, fissure.centerDirectionUnit.y);
        mixWaterCollisionSignatureDouble(signature, fissure.centerDirectionUnit.z);
        mixWaterCollisionSignatureDouble(signature, fissure.halfLengthMeters);
        mixWaterCollisionSignatureDouble(signature, fissure.maximumHalfWidthMeters);
        mixWaterCollisionSignatureDouble(signature, fissure.maximumDepthMeters);
    }
    mixWaterCollisionSignatureValue(signature, ledger.rockfallCarves.size());
    for (const auto& carve : ledger.rockfallCarves) {
        mixWaterCollisionSignatureValue(signature, carve.eventIdentifier);
        mixWaterCollisionSignatureValue(signature, carve.columns.size());
        mixWaterCollisionSignatureDouble(signature, carve.maximumRemovedHeightMeters);
    }
    mixWaterCollisionSignatureValue(signature, ledger.depositedTalusPatches.size());
    for (const auto& patch : ledger.depositedTalusPatches) {
        mixDepositedVoxelPatchSignature(signature, patch);
    }
    return signature;
}

} // namespace derivean::engine::surfaceExplorer::detail
