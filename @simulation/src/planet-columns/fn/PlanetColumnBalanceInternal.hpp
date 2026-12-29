#pragma once

#include "crustal-impacts/schema/ImpactCraterCatalog.hpp"
#include "planet-columns/schema/BolideStepConservationDeltas.hpp"
#include "planet-columns/schema/ChunkBalanceTotals.hpp"
#include "planet-columns/schema/CompensatedBalanceAccumulator.hpp"
#include "planet-columns/schema/PlanetColumnBalance.hpp"
#include "planet-columns/schema/PlanetColumns.hpp"

#include <cstddef>
#include <expected>
#include <string>

namespace derivean::core {
class WorkQueue;
} // namespace derivean::core

namespace derivean::simulation::planetColumns::detail {

[[nodiscard]] bool isValidImpactHistoryTrack(const crustalImpacts::CellImpactHistoryTrack& track) noexcept;

[[nodiscard]] std::expected<void, std::string> validateImpactCraterCatalogState(
    const crustalImpacts::ImpactCraterCatalog& catalog, std::size_t cellCount, core::WorkQueue* workQueue);

[[nodiscard]] bool isValidColumnStratigraphyAtIndex(const PlanetColumns& columns, std::size_t columnIndex) noexcept;

[[nodiscard]] bool isValidColumnAtIndex(const PlanetColumns& columns, std::size_t columnIndex) noexcept;

[[nodiscard]] std::expected<void, std::string> validatePlanetAtmosphereState(const PlanetColumns& columns);

[[nodiscard]] std::expected<void, std::string> validatePlanetColumnsScalarsAndLedgers(const PlanetColumns& columns,
                                                                                      core::WorkQueue* workQueue);

void accumulateChunkBalanceTotals(CompensatedBalanceAccumulator& accumulator, const ChunkBalanceTotals& chunk) noexcept;

[[nodiscard]] ChunkBalanceTotals combineChunkBalanceTotals(const CompensatedBalanceAccumulator& accumulator,
                                                           std::size_t firstFailedColumnValue) noexcept;

void populatePlanetColumnBalanceGlobalLedgers(const PlanetColumns& columns, PlanetColumnBalance& balance) noexcept;

[[nodiscard]] PlanetColumnBalance finalizePlanetColumnBalanceFromChunks(const PlanetColumns& columns,
                                                                        const ChunkBalanceTotals* chunkTotals,
                                                                        std::size_t chunkCount) noexcept;

[[nodiscard]] std::expected<BolideStepConservationDeltas, std::string> verifyBolideMassAndMomentumStep(
    const PlanetColumnBalance& beforeBalance, const PlanetColumnBalance& afterBalance, double planetRadiusMeters);

[[nodiscard]] std::expected<double, std::string> verifyConstituentMassStep(
    const PlanetColumnBalance& beforeBalance, const PlanetColumnBalance& afterBalance,
    const BolideStepConservationDeltas& bolideDeltas);

} // namespace derivean::simulation::planetColumns::detail
