#include "planet-evolution/fn/AdvanceThermalAtmosphereWindow.hpp"

#include "column-atmosphere/fn/EvolveColumnAtmosphere.hpp"
#include "column-impacts/fn/EvolveColumnImpacts.hpp"
#include "column-thermal/fn/EvolveColumnThermal.hpp"
#include "planet-columns/fn/ColumnIsostasy.hpp"
#include "planet-columns/fn/PlanetColumnBalance.hpp"
#include "planet-evolution/fn/EvaluatePlanetCoolingRegime.hpp"
#include "planet-evolution/fn/RecordPlanetStepSummaries.hpp"

#include <cstdint>
#include <utility>

namespace derivean::simulation::planetEvolution::detail {

bool eventBeforeExactTime(const crustalImpacts::PhysicalBolideImpactEvent& event,
                          const time::ExactSeconds& boundary) noexcept {
    if (event.impactWholeSeconds != boundary.wholeSeconds) {
        return event.impactWholeSeconds < boundary.wholeSeconds;
    }
    const double boundaryFraction =
        boundary.fractionalNumerator == 0U
            ? 0.0
            : (static_cast<double>(boundary.fractionalNumerator) / static_cast<double>(boundary.fractionalDenominator));
    return event.impactFractionalSeconds < boundaryFraction;
}

std::span<const crustalImpacts::PhysicalBolideImpactEvent> sliceBolideEventsUpTo(
    std::span<const crustalImpacts::PhysicalBolideImpactEvent> allEvents, std::size_t& cursorInOut,
    const time::ExactSeconds& windowEnd) noexcept {
    const std::size_t beginIndex = cursorInOut;
    while (cursorInOut < allEvents.size() && eventBeforeExactTime(allEvents[cursorInOut], windowEnd)) {
        ++cursorInOut;
    }
    return allEvents.subspan(beginIndex, cursorInOut - beginIndex);
}

std::expected<void, std::string> applyBolideEventSpan(planetColumns::PlanetColumns& columns,
                                                      std::span<const crustalImpacts::PhysicalBolideImpactEvent> events,
                                                      const PlanetStepInputs& inputs,
                                                      columnImpacts::ColumnImpactStepSummary& impactSummaryInOut,
                                                      std::vector<double>& newlyCreatedArrivalTimesInOut) {
    if (events.empty()) {
        return {};
    }
    columnImpacts::NewlyCreatedMacroCraters batchNewlyCreated{};
    auto impacts = columnImpacts::applyBolideImpactEventsToCandidate(columns, events, &batchNewlyCreated,
                                                                     inputs.cancellation, inputs.workQueue);
    if (!impacts) {
        return std::unexpected("Column impacts: " + impacts.error());
    }
    planetColumns::refreshColumnCrustalThicknesses(columns, inputs.workQueue);
    accumulateImpactSummary(impactSummaryInOut, *impacts);
    newlyCreatedArrivalTimesInOut.insert(newlyCreatedArrivalTimesInOut.end(),
                                         batchNewlyCreated.arrivalTimesSeconds.begin(),
                                         batchNewlyCreated.arrivalTimesSeconds.end());
    return {};
}

std::expected<void, std::string> synchronizeAtmosphericPhasesAfterThermal(
    planetColumns::PlanetColumns& columns, const time::PhysicalInterval& thermalInterval,
    const PlanetStepInputs& inputs, columnAtmosphere::ColumnAtmosphereStepSummary& atmosphereSummaryInOut,
    const char* stageLabel) {
    if (!hasActiveAtmospherePath(columns)) {
        return {};
    }
    const columnAtmosphere::VolcanicAtmosphereForcing emptyVolcanicForcing{};
    auto synchronized = columnAtmosphere::evolveColumnAtmosphere(columns, thermalInterval, emptyVolcanicForcing,
                                                                 inputs.cancellation, inputs.workQueue, false);
    if (!synchronized) {
        return std::unexpected(std::string(stageLabel) + ": " + synchronized.error());
    }
    accumulateAtmosphereSummary(atmosphereSummaryInOut, *synchronized);
    return {};
}

std::expected<void, std::string> executeStrangThermalAndBolideWindow(
    planetColumns::PlanetColumns& columns, const time::PhysicalInterval& windowInterval,
    std::span<const crustalImpacts::PhysicalBolideImpactEvent> windowEvents, const PlanetStepInputs& inputs,
    columnImpacts::ColumnImpactStepSummary& impactSummaryInOut,
    columnAtmosphere::ColumnAtmosphereStepSummary& atmosphereSummaryInOut,
    std::vector<double>& newlyCreatedArrivalTimesInOut, planetColumns::PlanetColumnBalance& windowBalanceInOut,
    bool verifyWindowBalance, columnClimate::StepClimateTransferCache* stepClimateCache) {
    const time::ExactSeconds halfDuration = time::scaleExactSecondsByFraction(windowInterval.durationSeconds, 1U, 2U);
    const time::ExactSeconds midpointTime = windowInterval.beginSeconds + halfDuration;
    const time::ExactSeconds windowEnd = windowInterval.beginSeconds + windowInterval.durationSeconds;

    if (halfDuration > time::ExactSeconds{0}) {
        const time::PhysicalInterval firstThermalHalf{
            .beginSeconds = windowInterval.beginSeconds,
            .durationSeconds = halfDuration,
        };
        if (auto thermalFirst = columnThermal::evolveColumnThermal(columns, firstThermalHalf, inputs.cancellation,
                                                                   inputs.workQueue, stepClimateCache);
            !thermalFirst) {
            return std::unexpected("Column thermal (first half): " + thermalFirst.error());
        }
        // Synchronize magma-ocean exsolution and H2O/silicate phase condensation before bolides arrive so impact
        // erosion acts on the true post-cooling gas column rather than stale steam/silicate vapor.
        if (auto synchronized = synchronizeAtmosphericPhasesAfterThermal(
                columns, firstThermalHalf, inputs, atmosphereSummaryInOut, "Column atmosphere (thermal midpoint)");
            !synchronized) {
            return std::unexpected(std::move(synchronized.error()));
        }
    }

    if (auto applied =
            applyBolideEventSpan(columns, windowEvents, inputs, impactSummaryInOut, newlyCreatedArrivalTimesInOut);
        !applied) {
        return applied;
    }

    const time::ExactSeconds secondHalfDuration = windowEnd - midpointTime;
    if (secondHalfDuration > time::ExactSeconds{0}) {
        const time::PhysicalInterval secondThermalHalf{
            .beginSeconds = midpointTime,
            .durationSeconds = secondHalfDuration,
        };
        if (auto thermalSecond = columnThermal::evolveColumnThermal(columns, secondThermalHalf, inputs.cancellation,
                                                                    inputs.workQueue, stepClimateCache);
            !thermalSecond) {
            return std::unexpected("Column thermal (second half): " + thermalSecond.error());
        }
        if (auto synchronized = synchronizeAtmosphericPhasesAfterThermal(
                columns, secondThermalHalf, inputs, atmosphereSummaryInOut, "Column atmosphere (window end)");
            !synchronized) {
            return std::unexpected(std::move(synchronized.error()));
        }
    }

    if (verifyWindowBalance) {
        planetColumns::PlanetColumnBalance windowEndBalance{};
        if (auto verified = planetColumns::verifyPlanetColumnStepFromBalance(windowBalanceInOut, columns,
                                                                             inputs.workQueue, &windowEndBalance,
                                                                             windowInterval.durationSeconds.toDouble());
            !verified) {
            return std::unexpected(std::move(verified.error()));
        }
        windowBalanceInOut = windowEndBalance;
    }
    return {};
}

std::expected<void, std::string> executeFastPhaseCrossingBolideScan(
    planetColumns::PlanetColumns& columns, std::span<const crustalImpacts::PhysicalBolideImpactEvent> substepBolides,
    std::size_t& bolideCursorInOut, time::ExactSeconds& windowCursorInOut, const time::ExactSeconds& remaining,
    const PlanetStepInputs& inputs, columnImpacts::ColumnImpactStepSummary& impactSummaryInOut,
    columnAtmosphere::ColumnAtmosphereStepSummary& atmosphereSummaryInOut,
    std::vector<double>& newlyCreatedArrivalTimesInOut, planetColumns::PlanetColumnBalance& windowBalanceInOut,
    columnClimate::StepClimateTransferCache* stepClimateCache, bool verifyWindowBalance) {
    const time::ExactSeconds scanLimit{activeFluidLidScanWindowWholeSeconds};
    const time::ExactSeconds scanDuration = remaining < scanLimit ? remaining : scanLimit;
    const time::ExactSeconds scanEnd = windowCursorInOut + scanDuration;
    // Phase-crossing solidification band: advance thermal+atmosphere directly to each bolide's exact arrival second
    // (1 fused advance per inter-bolide gap instead of 3 thermal + 3 atm + 1 balance), apply all bolides arriving
    // within [arrival, arrival + 1 s), and verify balance at scanEnd.
    while (bolideCursorInOut < substepBolides.size() &&
           eventBeforeExactTime(substepBolides[bolideCursorInOut], scanEnd)) {
        const std::int64_t arrivalWhole = substepBolides[bolideCursorInOut].impactWholeSeconds;
        const time::ExactSeconds arrivalTime{arrivalWhole};
        if (arrivalTime > windowCursorInOut) {
            const time::PhysicalInterval preImpactThermal{
                .beginSeconds = windowCursorInOut,
                .durationSeconds = arrivalTime - windowCursorInOut,
            };
            if (auto thermal = columnThermal::evolveColumnThermal(columns, preImpactThermal, inputs.cancellation,
                                                                  inputs.workQueue, stepClimateCache);
                !thermal) {
                return std::unexpected("Column thermal: " + thermal.error());
            }
            if (auto synchronized =
                    synchronizeAtmosphericPhasesAfterThermal(columns, preImpactThermal, inputs, atmosphereSummaryInOut,
                                                             "Column atmosphere (pre-impact phase sync)");
                !synchronized) {
                return std::unexpected(std::move(synchronized.error()));
            }
            windowCursorInOut = arrivalTime;
        }
        const time::ExactSeconds oneSecondEnd = arrivalTime + time::ExactSeconds{1};
        const time::ExactSeconds impactBatchEnd = oneSecondEnd < scanEnd ? oneSecondEnd : scanEnd;
        const auto arrivalBatch = sliceBolideEventsUpTo(substepBolides, bolideCursorInOut, impactBatchEnd);
        if (auto applied =
                applyBolideEventSpan(columns, arrivalBatch, inputs, impactSummaryInOut, newlyCreatedArrivalTimesInOut);
            !applied) {
            return applied;
        }
    }
    if (windowCursorInOut < scanEnd) {
        const time::PhysicalInterval tailThermal{
            .beginSeconds = windowCursorInOut,
            .durationSeconds = scanEnd - windowCursorInOut,
        };
        if (auto thermal = columnThermal::evolveColumnThermal(columns, tailThermal, inputs.cancellation,
                                                              inputs.workQueue, stepClimateCache);
            !thermal) {
            return std::unexpected("Column thermal: " + thermal.error());
        }
        if (auto synchronized = synchronizeAtmosphericPhasesAfterThermal(
                columns, tailThermal, inputs, atmosphereSummaryInOut, "Column atmosphere (tail phase sync)");
            !synchronized) {
            return std::unexpected(std::move(synchronized.error()));
        }
        windowCursorInOut = scanEnd;
    }
    if (verifyWindowBalance) {
        planetColumns::PlanetColumnBalance windowEndBalance{};
        if (auto verified = planetColumns::verifyPlanetColumnStepFromBalance(
                windowBalanceInOut, columns, inputs.workQueue, &windowEndBalance, scanDuration.toDouble());
            !verified) {
            return std::unexpected(std::move(verified.error()));
        }
        windowBalanceInOut = windowEndBalance;
    }
    return {};
}

} // namespace derivean::simulation::planetEvolution::detail
