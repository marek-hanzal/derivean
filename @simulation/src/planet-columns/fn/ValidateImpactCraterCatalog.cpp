#include "planet-columns/fn/PlanetColumnBalanceInternal.hpp"

#include "planet-columns/fn/DeterministicColumnChunks.hpp"

#include <cmath>
#include <cstddef>
#include <cstdint>
#include <format>
#include <numbers>

namespace derivean::simulation::planetColumns::detail {

bool isValidImpactHistoryTrack(const crustalImpacts::CellImpactHistoryTrack& track) noexcept {
    if (track.knotCount > crustalImpacts::maximumCellImpactHistoryKnotCount) {
        return false;
    }
    for (std::uint8_t knotIndex = 0U; knotIndex < track.knotCount; ++knotIndex) {
        const auto& entry = track.knots[knotIndex];
        if (!std::isfinite(entry.fluencePerSquareKilometer) || entry.fluencePerSquareKilometer < 0.0F ||
            !std::isfinite(entry.cumulativeBurialDepthMeters) || entry.cumulativeBurialDepthMeters < 0.0F ||
            !std::isfinite(entry.cumulativeDegradationOpticalDepth) || entry.cumulativeDegradationOpticalDepth < 0.0F) {
            return false;
        }
        if (knotIndex > 0U) {
            const auto& priorEntry = track.knots[knotIndex - 1U];
            if (entry.fluencePerSquareKilometer < priorEntry.fluencePerSquareKilometer ||
                entry.cumulativeBurialDepthMeters < priorEntry.cumulativeBurialDepthMeters ||
                entry.cumulativeDegradationOpticalDepth < priorEntry.cumulativeDegradationOpticalDepth) {
                return false;
            }
        }
    }
    return true;
}

std::expected<void, std::string> validateImpactCraterCatalogState(const crustalImpacts::ImpactCraterCatalog& catalog,
                                                                  std::size_t cellCount, core::WorkQueue* workQueue) {
    if (!std::isfinite(catalog.elapsedBombardmentSeconds) || catalog.elapsedBombardmentSeconds < 0.0 ||
        catalog.elapsedBombardmentWholeSeconds < 0 || !std::isfinite(catalog.elapsedBombardmentFractionalSeconds) ||
        catalog.elapsedBombardmentFractionalSeconds < 0.0 || catalog.elapsedBombardmentFractionalSeconds >= 1.0 ||
        !std::isfinite(catalog.referenceGravityMetersPerSecondSquared) ||
        !(catalog.referenceGravityMetersPerSecondSquared > 0.0) ||
        !std::isfinite(catalog.cumulativeImpactorAccretedMassKilograms) ||
        catalog.cumulativeImpactorAccretedMassKilograms < 0.0 ||
        !std::isfinite(catalog.cumulativeImpactorDeliveredKineticEnergyJoules) ||
        catalog.cumulativeImpactorDeliveredKineticEnergyJoules < 0.0 ||
        !std::isfinite(catalog.cumulativeImpactMeltVolumeCubicMeters) ||
        catalog.cumulativeImpactMeltVolumeCubicMeters < 0.0) {
        return std::unexpected("PlanetColumns ImpactCraterCatalog scalar header fields are invalid");
    }
    if (catalog.cellImpactFluencePerSquareKilometer.size() != cellCount ||
        catalog.cellImpactBurialDepthMeters.size() != cellCount ||
        catalog.cellImpactBurialFluenceFloor.size() != cellCount ||
        catalog.cellImpactBurialFluenceCeiling.size() != cellCount ||
        catalog.cellImpactDegradation.size() != cellCount || catalog.cellImpactHistoryTracks.size() != cellCount ||
        catalog.cellBakedImpactReliefMeters.size() != cellCount ||
        catalog.cellSurfaceGenerationId.size() != cellCount || catalog.cellMaterialOriginX.size() != cellCount ||
        catalog.cellMaterialOriginY.size() != cellCount || catalog.cellMaterialOriginZ.size() != cellCount) {
        return std::unexpected("PlanetColumns ImpactCraterCatalog per-cell array sizes do not match carrier grid");
    }
    const bool allMesoscaleBandArraysEmpty = catalog.cellMesoscaleBandFluencePerSquareKilometer.empty() &&
                                             catalog.cellMesoscaleBandReferenceFluencePerSquareKilometer.empty() &&
                                             catalog.cellMesoscaleBandHistoryTracks.empty();
    const bool allMesoscaleBandArraysMatched =
        catalog.cellMesoscaleBandFluencePerSquareKilometer.size() == cellCount &&
        catalog.cellMesoscaleBandReferenceFluencePerSquareKilometer.size() == cellCount &&
        catalog.cellMesoscaleBandHistoryTracks.size() == cellCount;
    if (!allMesoscaleBandArraysEmpty && !allMesoscaleBandArraysMatched) {
        return std::unexpected(
            "PlanetColumns ImpactCraterCatalog per-band mesoscale arrays must be all empty or match carrier grid");
    }

    const std::size_t craterCount = catalog.macroCraters.size();
    const auto isValidCrater = [&](std::size_t craterIndex) noexcept -> bool {
        const auto& crater = catalog.macroCraters[craterIndex];
        const double directionLengthSquared =
            static_cast<double>(crater.centerDirectionX) * static_cast<double>(crater.centerDirectionX) +
            static_cast<double>(crater.centerDirectionY) * static_cast<double>(crater.centerDirectionY) +
            static_cast<double>(crater.centerDirectionZ) * static_cast<double>(crater.centerDirectionZ);
        return crater.hostCellIndex < cellCount && std::isfinite(crater.centerDirectionX) &&
               std::isfinite(crater.centerDirectionY) && std::isfinite(crater.centerDirectionZ) &&
               (directionLengthSquared >= 0.98 && directionLengthSquared <= 1.02) &&
               std::isfinite(crater.rimRadiusMeters) && (crater.rimRadiusMeters > 0.0F) &&
               std::isfinite(crater.excavationDepthMeters) && crater.excavationDepthMeters >= 0.0F &&
               std::isfinite(crater.rimHeightMeters) && crater.rimHeightMeters >= 0.0F &&
               std::isfinite(crater.centralUpliftHeightMeters) && crater.centralUpliftHeightMeters >= 0.0F &&
               std::isfinite(crater.burialFillMeters) && crater.burialFillMeters >= 0.0F &&
               std::isfinite(crater.degradationFraction) && crater.degradationFraction >= 0.0F &&
               crater.degradationFraction <= 1.0F && std::isfinite(crater.complexityBlend) &&
               crater.complexityBlend >= 0.0F && crater.complexityBlend <= 1.0F &&
               std::isfinite(crater.impactAngleRadians) && (crater.impactAngleRadians > 0.0F) &&
               crater.impactAngleRadians <= static_cast<float>(0.5 * std::numbers::pi) + 1.0e-5F &&
               std::isfinite(crater.impactAzimuthRadians);
    };

    if (workQueue != nullptr && craterCount >= 1024U) {
        constexpr std::size_t craterChunkSize = 512U;
        const std::size_t chunkCount = computeDeterministicChunkCount(craterCount, craterChunkSize);
        DeterministicChunkBuffer<std::size_t> chunkFailedBuffer(chunkCount, craterCount);
        std::size_t* chunkFailed = chunkFailedBuffer.data();
        dispatchDeterministicChunks(craterCount, craterChunkSize, workQueue,
                                    [&](std::size_t chunkIndex, std::size_t beginIndex, std::size_t endIndex) noexcept {
                                        for (std::size_t craterIndex = beginIndex; craterIndex < endIndex;
                                             ++craterIndex) {
                                            if (!isValidCrater(craterIndex)) {
                                                chunkFailed[chunkIndex] = craterIndex;
                                                return;
                                            }
                                        }
                                    });
        for (std::size_t chunkIndex = 0U; chunkIndex < chunkCount; ++chunkIndex) {
            if (chunkFailed[chunkIndex] < craterCount) {
                return std::unexpected(
                    std::format("PlanetColumns ImpactCraterCatalog invalid macro crater {}", chunkFailed[chunkIndex]));
            }
        }
    } else {
        for (std::size_t craterIndex = 0U; craterIndex < craterCount; ++craterIndex) {
            if (!isValidCrater(craterIndex)) {
                return std::unexpected(
                    std::format("PlanetColumns ImpactCraterCatalog invalid macro crater {}", craterIndex));
            }
        }
    }
    return {};
}

} // namespace derivean::simulation::planetColumns::detail
