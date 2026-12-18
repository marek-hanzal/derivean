// Cohesive 0.25 m deposited bolide ejecta voxel grid & authoritative volume accounting header (~270 lines): owns
// sparse cell-patch accumulation, single-source physical ejecta volume queries (E1), and Jolt/chunk lookup sampling.
#pragma once

#include "history/schema/CausalEventBatch.hpp"
#include "history/schema/HistoryEventRecord.hpp"
#include "surface-bolides/constant/SurfaceBolideConstants.hpp"
#include "surface-bolides/schema/ActiveSurfaceBolideState.hpp"
#include "surface-bolides/schema/LiveBolideCraterLedger.hpp"
#include "surface-chart/fn/TerrainChart.hpp"
#include "surface-destination/fn/SurfaceDestination.hpp"
#include "surface-explorer/schema/SurfaceExplorer.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <expected>
#include <glm/geometric.hpp>
#include <glm/gtc/quaternion.hpp>
#include <glm/mat3x3.hpp>
#include <glm/vec2.hpp>
#include <glm/vec3.hpp>
#include <numbers>
#include <string>

namespace derivean::engine::surfaceBolides {

inline constexpr double depositedVoxelCellsPerMeter = 4.0;
inline constexpr double depositedVoxelCellSizeMeters = 0.25;

// Single authoritative physical deposited volume [m^3] summed across a fragment's 0.25 m target footprint cells.
[[nodiscard]] inline double computeBallisticEjectaCellDepositedVolumeCubicMeters(
    const ActiveBallisticEjectaVoxel& ejecta) noexcept {
    const std::uint8_t spanCells = std::clamp<std::uint8_t>(ejecta.targetSpanCells, 1U, 4U);
    const double cellAreaSquareMeters = depositedVoxelCellSizeMeters * depositedVoxelCellSizeMeters;
    double volumeCubicMeters = 0.0;
    const std::size_t footprintCells = static_cast<std::size_t>(spanCells) * static_cast<std::size_t>(spanCells);
    for (std::size_t cellSlot = 0U; cellSlot < footprintCells; ++cellSlot) {
        volumeCubicMeters +=
            static_cast<double>(std::max(ejecta.targetCellAddedHeightMeters[cellSlot], 0.0f)) * cellAreaSquareMeters;
    }
    return volumeCubicMeters;
}

// Reads the single authoritative physical fragment volume [m^3] shared identically across crater volume conservation,
// dry solid voxel deposition, liquid absorption packets, and unabsorbed liquid fallback commits (E1).
[[nodiscard]] inline double readBallisticEjectaPhysicalVolumeCubicMeters(
    const ActiveBallisticEjectaVoxel& ejecta) noexcept {
    return ejecta.physicalVolumeCubicMeters > 0.0 ? ejecta.physicalVolumeCubicMeters
                                                  : computeBallisticEjectaCellDepositedVolumeCubicMeters(ejecta);
}

[[nodiscard]] inline surfaceExplorer::SurfaceExplorer resolvePlanetFixedVoxelGridAnchor(
    const glm::dvec3& unitDirection, double planetRadiusMeters) noexcept {
    surfaceExplorer::SurfaceExplorer anchor = surfaceExplorer::placeSurfaceExplorer(unitDirection);
    surfaceExplorer::alignTerrainChart(anchor, std::max(planetRadiusMeters, 10'000.0));
    return anchor;
}

[[nodiscard]] inline glm::quat computeVoxelGridWorldOrientation(const glm::dvec3& eastUnit, const glm::dvec3& upUnit,
                                                                const glm::dvec3& southUnit) noexcept {
    const glm::mat3 basisMatrix{glm::vec3(eastUnit), glm::vec3(upUnit), glm::vec3(southUnit)};
    return glm::normalize(glm::quat_cast(basisMatrix));
}

[[nodiscard]] inline glm::dvec2 computeDepositedVoxelFootprintCenterMeters(std::int32_t baseCellX,
                                                                           std::int32_t baseCellY,
                                                                           std::uint8_t spanCells) noexcept {
    const double halfSpan = 0.5 * static_cast<double>(std::max<std::uint8_t>(spanCells, 1U));
    return {
        (static_cast<double>(baseCellX) + halfSpan) * depositedVoxelCellSizeMeters,
        (static_cast<double>(baseCellY) + halfSpan) * depositedVoxelCellSizeMeters,
    };
}

[[nodiscard]] inline glm::dvec3 computeChartPointUnitDirection(const glm::dvec3& chartEastUnit,
                                                               const glm::dvec3& chartUpUnit,
                                                               const glm::dvec3& chartSouthUnit, glm::dvec2 chartMeters,
                                                               double planetRadiusMeters) noexcept {
    const double safeRadius = std::max(planetRadiusMeters, 10'000.0);
    const glm::dvec2 scaled = chartMeters / safeRadius;
    return glm::normalize(chartUpUnit + chartEastUnit * scaled.x + chartSouthUnit * scaled.y);
}

[[nodiscard]] inline bool projectDirectionToPatchChartMeters(
    const glm::dvec3& chartEastUnit, const glm::dvec3& chartUpUnit, const glm::dvec3& chartSouthUnit,
    const glm::dvec3& surfaceDirection, double planetRadiusMeters, glm::dvec2& chartMetersOut) noexcept {
    const double upDot = glm::dot(surfaceDirection, chartUpUnit);
    if (upDot <= 0.2) {
        return false;
    }
    const double scale = std::max(planetRadiusMeters, 10'000.0) / upDot;
    chartMetersOut = {
        glm::dot(surfaceDirection, chartEastUnit) * scale,
        glm::dot(surfaceDirection, chartSouthUnit) * scale,
    };
    return true;
}

[[nodiscard]] inline std::uint64_t packDepositedVoxelCoordinateKey(std::int32_t coordinateX,
                                                                   std::int32_t coordinateY) noexcept {
    return (static_cast<std::uint64_t>(static_cast<std::uint32_t>(coordinateX)) << 32U) |
           static_cast<std::uint64_t>(static_cast<std::uint32_t>(coordinateY));
}

[[nodiscard]] inline std::int32_t unpackDepositedVoxelCoordinateX(std::uint64_t packedKey) noexcept {
    return static_cast<std::int32_t>(static_cast<std::uint32_t>(packedKey >> 32U));
}

[[nodiscard]] inline std::int32_t unpackDepositedVoxelCoordinateY(std::uint64_t packedKey) noexcept {
    return static_cast<std::int32_t>(static_cast<std::uint32_t>(packedKey & 0xFFFFFFFFULL));
}

[[nodiscard]] inline std::int32_t computeDepositedVoxelBlockIndex(std::int32_t cellCoordinate) noexcept {
    if (cellCoordinate >= 0) {
        return cellCoordinate / depositedVoxelBlockCellsPerSide;
    }
    return (cellCoordinate - depositedVoxelBlockCellsPerSide + 1) / depositedVoxelBlockCellsPerSide;
}

[[nodiscard]] inline std::uint64_t hashDepositedVoxelCoordinateKey(std::uint64_t packedKey) noexcept {
    std::uint64_t mixed = packedKey + 0x9E3779B97F4A7C15ULL;
    mixed = (mixed ^ (mixed >> 30U)) * 0xBF58476D1CE4E5B9ULL;
    mixed = (mixed ^ (mixed >> 27U)) * 0x94D049BB133111EBULL;
    return mixed ^ (mixed >> 31U);
}

// Solves the exact Stefan-Boltzmann radiative cooling ODE dT/dt = -k * (T^4 - T_amb^4) via its implicit analytical
// antiderivative in log-excess coordinates u = ln((T - T_amb) / T_amb), eliminating cancellation near T -> T_amb:
//   G(u) = u - ln(2 + exp(u)) - 2 * atan(1 + exp(u)) = G(u_0) - 4 * k * T_amb^3 * t.
[[nodiscard]] inline double evaluateRadiativelyCooledTemperatureKelvin(double initialTemperatureKelvin,
                                                                       double ambientTemperatureKelvin,
                                                                       double radiativeCoolingRateCoefficient,
                                                                       double elapsedSeconds) noexcept {
    const double safeAmbient = std::max(ambientTemperatureKelvin, 0.0);
    const double safeInitial = std::max(initialTemperatureKelvin, safeAmbient);
    const double initialExcess = safeInitial - safeAmbient;
    if (!(initialExcess > 1.0e-6)) {
        return safeAmbient;
    }
    if (!(elapsedSeconds > 0.0) || !(radiativeCoolingRateCoefficient > 0.0)) {
        return safeInitial;
    }
    // Exact T_amb == 0 closed form: T(t) = (T_0^-3 + 3 * k * t)^(-1/3).
    if (safeAmbient <= 1.0e-9 * safeInitial) {
        const double initialInverseCube = 1.0 / (safeInitial * safeInitial * safeInitial);
        return std::clamp(
            std::cbrt(1.0 / (initialInverseCube + 3.0 * radiativeCoolingRateCoefficient * elapsedSeconds)), safeAmbient,
            safeInitial);
    }

    const double dimensionlessDuration =
        4.0 * radiativeCoolingRateCoefficient * (safeAmbient * safeAmbient * safeAmbient) * elapsedSeconds;
    const auto evaluateAntiderivative = [](double logExcess) noexcept -> double {
        const double excessRatio = std::exp(logExcess);
        return logExcess - std::log(2.0 + excessRatio) - 2.0 * std::atan(1.0 + excessRatio);
    };
    const double initialLogExcess = std::log(initialExcess / safeAmbient);
    const double targetValue = evaluateAntiderivative(initialLogExcess) - dimensionlessDuration;
    // Strict lower bound: G(u) < u - ln(2) - pi/2 for all finite u, so u* > targetValue + ln(2) + pi/2.
    const double lowerBound = targetValue + std::numbers::ln2 + (0.5 * std::numbers::pi);
    if (lowerBound < -36.0) {
        return safeAmbient + safeAmbient * std::exp(lowerBound);
    }

    double bracketLow = lowerBound;
    double bracketHigh = initialLogExcess;
    // Start near the tighter of the zero-ambient asymptote or lower exponential asymptote.
    const double zeroAmbientEstimate = std::cbrt(1.0 / (1.0 / (safeInitial * safeInitial * safeInitial) +
                                                        3.0 * radiativeCoolingRateCoefficient * elapsedSeconds));
    double currentLogExcess =
        zeroAmbientEstimate > safeAmbient * (1.0 + 1.0e-6)
            ? std::clamp(std::log((zeroAmbientEstimate - safeAmbient) / safeAmbient), bracketLow, bracketHigh)
            : 0.5 * (bracketLow + bracketHigh);

    for (int iteration = 0; iteration < 10; ++iteration) {
        const double excessRatio = std::exp(currentLogExcess);
        const double residual =
            (currentLogExcess - std::log(2.0 + excessRatio) - 2.0 * std::atan(1.0 + excessRatio)) - targetValue;
        if (std::abs(residual) <= 1.0e-13) {
            break;
        }
        if (residual < 0.0) {
            bracketLow = currentLogExcess;
        } else {
            bracketHigh = currentLogExcess;
        }
        const double derivative = 4.0 / ((2.0 + excessRatio) * (2.0 + 2.0 * excessRatio + excessRatio * excessRatio));
        const double newtonCandidate = currentLogExcess - residual / derivative;
        if (newtonCandidate > bracketLow && newtonCandidate < bracketHigh) {
            currentLogExcess = newtonCandidate;
        } else {
            currentLogExcess = 0.5 * (bracketLow + bracketHigh);
        }
    }
    return std::clamp(safeAmbient * (1.0 + std::exp(currentLogExcess)), safeAmbient, safeInitial);
}

[[nodiscard]] inline double evaluateDepositedVoxelTemperatureKelvin(
    const DepositedBolideVoxelColumn& column, const ExactBolideTimestamp& currentTimestamp) noexcept {
    const double elapsedSeconds =
        std::max(0.0, bolideTimestampDifferenceSeconds(currentTimestamp, column.depositionTimestamp));
    return evaluateRadiativelyCooledTemperatureKelvin(static_cast<double>(column.depositionTemperatureKelvin),
                                                      static_cast<double>(column.ambientTemperatureKelvin),
                                                      column.radiativeCoolingRateCoefficient, elapsedSeconds);
}

[[nodiscard]] inline const DepositedBolideVoxelColumn* findDepositedVoxelColumn(
    const DepositedBolideVoxelChartPatch& patch, std::int32_t cellX, std::int32_t cellY) noexcept {
    const std::size_t slotCount = patch.cellHashSlots.size();
    if (slotCount == 0U || (slotCount & (slotCount - 1U)) != 0U) {
        return nullptr;
    }
    const std::size_t slotMask = slotCount - 1U;
    std::size_t slotIndex =
        static_cast<std::size_t>(hashDepositedVoxelCoordinateKey(packDepositedVoxelCoordinateKey(cellX, cellY))) &
        slotMask;
    for (std::size_t probe = 0U; probe < slotCount; ++probe) {
        const std::uint32_t columnIndex = patch.cellHashSlots[slotIndex];
        if (columnIndex == invalidDepositedVoxelColumnIndex) {
            return nullptr;
        }
        const auto& column = patch.columns[columnIndex];
        if (column.cellX == cellX && column.cellY == cellY) {
            return &column;
        }
        slotIndex = (slotIndex + 1U) & slotMask;
    }
    return nullptr;
}

[[nodiscard]] inline std::size_t countTotalDepositedBolideVoxelColumns(const LiveBolideCraterLedger& ledger) noexcept {
    std::size_t total = 0U;
    for (const auto& patch : ledger.depositedVoxelPatches) {
        total += patch.columns.size();
    }
    return total;
}

struct DepositedVoxelCommitResult {
    std::size_t patchIndex = 0U;
    std::size_t historyBatchIndex = simulation::history::noLocalCauseEventIndex;
    bool emittedHistoryEvent = false;
};

// Commits a landed voxel column into patches, emitting a sub-second-accurate SurfaceTile causal event entry into
// eventBatchOut (when provided) and propagating mandatory patch-channel append failures cleanly.
[[nodiscard]] std::expected<DepositedVoxelCommitResult, std::string>
commitLandedVoxelIntoDepositedPatchChannelWithBatch(
    DepositedBolideVoxelPatchHistoryChannel& patches, const ActiveBallisticEjectaVoxel& ejecta,
    double planetRadiusMeters, simulation::history::CausalEventBatch* eventBatchOut, std::uint64_t runIdentifier = 0U,
    simulation::history::HistoryDomainKind domainKind = simulation::history::HistoryDomainKind::SurfaceBolides,
    simulation::history::HistoryEventKind eventKind = simulation::history::HistoryEventKind::EjectaDeposition,
    std::uint32_t sequenceIndex = 0U);

void commitLandedVoxelIntoDepositedPatchChannel(
    DepositedBolideVoxelPatchHistoryChannel& patches, const ActiveBallisticEjectaVoxel& ejecta,
    double planetRadiusMeters, simulation::history::CausalHistoryLedger* historyLedger = nullptr,
    std::uint64_t runIdentifier = 0U,
    simulation::history::HistoryDomainKind domainKind = simulation::history::HistoryDomainKind::SurfaceBolides,
    simulation::history::HistoryEventKind eventKind = simulation::history::HistoryEventKind::EjectaDeposition);

void commitLandedBallisticEjectaIntoLedger(LiveBolideCraterLedger& ledger, const ActiveBallisticEjectaVoxel& ejecta,
                                           double planetRadiusMeters,
                                           simulation::history::CausalHistoryLedger* historyLedger = nullptr,
                                           std::uint64_t runIdentifier = 0U);

} // namespace derivean::engine::surfaceBolides
