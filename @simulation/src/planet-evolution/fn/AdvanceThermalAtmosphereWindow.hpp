#pragma once

#include "column-atmosphere/schema/ColumnAtmosphereStepSummary.hpp"
#include "column-climate/schema/StepClimateTransferCache.hpp"
#include "column-impacts/schema/ColumnImpactStepSummary.hpp"
#include "crustal-impacts/schema/PhysicalBolideImpactEvent.hpp"
#include "planet-columns/schema/PlanetColumnBalance.hpp"
#include "planet-columns/schema/PlanetColumns.hpp"
#include "planet-evolution/schema/PlanetStepInputs.hpp"
#include "sample-time/schema/ExactSeconds.hpp"
#include "sample-time/schema/PhysicalInterval.hpp"

#include <cstddef>
#include <expected>
#include <span>
#include <string>
#include <vector>

namespace derivean::simulation::planetEvolution::detail {

[[nodiscard]] bool eventBeforeExactTime(const crustalImpacts::PhysicalBolideImpactEvent& event,
                                        const time::ExactSeconds& boundary) noexcept;

[[nodiscard]] std::span<const crustalImpacts::PhysicalBolideImpactEvent> sliceBolideEventsUpTo(
    std::span<const crustalImpacts::PhysicalBolideImpactEvent> allEvents, std::size_t& cursorInOut,
    const time::ExactSeconds& windowEnd) noexcept;

[[nodiscard]] std::expected<void, std::string> applyBolideEventSpan(
    planetColumns::PlanetColumns& columns, std::span<const crustalImpacts::PhysicalBolideImpactEvent> events,
    const PlanetStepInputs& inputs, columnImpacts::ColumnImpactStepSummary& impactSummaryInOut,
    std::vector<double>& newlyCreatedArrivalTimesInOut);

[[nodiscard]] std::expected<void, std::string> synchronizeAtmosphericPhasesAfterThermal(
    planetColumns::PlanetColumns& columns, const time::PhysicalInterval& thermalInterval,
    const PlanetStepInputs& inputs, columnAtmosphere::ColumnAtmosphereStepSummary& atmosphereSummaryInOut,
    const char* stageLabel);

[[nodiscard]] std::expected<void, std::string> executeStrangThermalAndBolideWindow(
    planetColumns::PlanetColumns& columns, const time::PhysicalInterval& windowInterval,
    std::span<const crustalImpacts::PhysicalBolideImpactEvent> windowEvents, const PlanetStepInputs& inputs,
    columnImpacts::ColumnImpactStepSummary& impactSummaryInOut,
    columnAtmosphere::ColumnAtmosphereStepSummary& atmosphereSummaryInOut,
    std::vector<double>& newlyCreatedArrivalTimesInOut, planetColumns::PlanetColumnBalance& windowBalanceInOut,
    bool verifyWindowBalance, columnClimate::StepClimateTransferCache* stepClimateCache = nullptr);

[[nodiscard]] std::expected<void, std::string> executeFastPhaseCrossingBolideScan(
    planetColumns::PlanetColumns& columns, std::span<const crustalImpacts::PhysicalBolideImpactEvent> substepBolides,
    std::size_t& bolideCursorInOut, time::ExactSeconds& windowCursorInOut, const time::ExactSeconds& remaining,
    const PlanetStepInputs& inputs, columnImpacts::ColumnImpactStepSummary& impactSummaryInOut,
    columnAtmosphere::ColumnAtmosphereStepSummary& atmosphereSummaryInOut,
    std::vector<double>& newlyCreatedArrivalTimesInOut, planetColumns::PlanetColumnBalance& windowBalanceInOut,
    columnClimate::StepClimateTransferCache* stepClimateCache = nullptr, bool verifyWindowBalance = false);

} // namespace derivean::simulation::planetEvolution::detail
