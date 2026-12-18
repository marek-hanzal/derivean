#pragma once
#include "planet-run/fn/AgeYears.hpp"
#include "planet-run/schema/PlanetRunHistory.hpp"
#include "planet-run/schema/RunStatus.hpp"
#include "work-queue/service/WorkQueue.hpp"
#include <cstdint>
#include <limits>
#include <optional>
#include <stop_token>

namespace derivean::engine::planetRun {
template <class State> using BoundaryResult = std::expected<std::shared_ptr<const State>, std::string>;

[[nodiscard]] inline std::expected<simulation::time::SampleTime, simulation::time::SampleTimeError>
transitionSampleTime(const simulation::time::SampleTime& time, simulation::time::TimeMode targetMode) noexcept {
    return targetMode == simulation::time::TimeMode::DayTime ? simulation::time::enterDayTime(time)
                                                             : simulation::time::returnToDeepTime(time);
}

template <class State>
BoundaryResult<State> verifyPublication(BoundaryResult<State> result, std::uint64_t runIdentity, std::uint64_t revision,
                                        const simulation::time::SampleTime& time) {
    if (!result) {
        return result;
    }
    const auto& state = *result;
    if (!state || state->runIdentity != runIdentity || !state->sample || !state->sample->matter ||
        !state->sample->matter->fields || state->sample->matter->fields->revision != revision ||
        state->sample->time != time) {
        return std::unexpected("Missing publication of the expected run, matter revision and exact clock");
    }
    return result;
}

// Only the worker runs this function. The caller must still check run identity before publication.
template <class State>
BoundaryResult<State> computeBoundary(auto& model, core::WorkQueue& queue, const RunStatus<State>& base,
                                      std::stop_token cancellation,
                                      const std::optional<simulation::time::ExactSeconds>& dayDuration,
                                      std::optional<simulation::time::TimeMode> requestedMode,
                                      PlanetRunHistory* runHistory = nullptr,
                                      std::uint64_t nextPublishSequence = 0U) try {
    namespace time = simulation::time;
    const auto& previous = base.snapshot;
    if (!previous) {
        return verifyPublication<State>(model.initialize(base.configuration, base.runIdentity, cancellation, queue),
                                        base.runIdentity, 1,
                                        time::deepTimeBoundary(0, base.configuration.stepCount).value());
    }

    const auto& sample = *previous->sample;
    if (requestedMode) {
        const auto transitioned = transitionSampleTime(sample.time, *requestedMode);
        if (!transitioned) {
            return std::unexpected(*requestedMode == time::TimeMode::DayTime
                                       ? "Cannot enter Day Time from this planet clock"
                                       : "Cannot return to Deep Time from this planet clock");
        }
        auto next = sample;
        next.time = *transitioned;
        auto committed = std::make_shared<const decltype(next)>(std::move(next));
        auto state = [&] {
            if constexpr (requires { State{*previous, committed}; }) {
                return std::make_shared<State>(*previous, std::move(committed));
            } else {
                auto copy = std::make_shared<State>(*previous);
                copy->sample = std::move(committed);
                return copy;
            }
        }();
        auto verified = verifyPublication<State>(std::move(state), base.runIdentity, sample.matter->fields->revision,
                                                 *transitioned);
        if (verified && runHistory != nullptr) {
            const simulation::history::HistoryEventRecord transitionEvent{
                .domainKind = simulation::history::HistoryDomainKind::PlanetaryRun,
                .eventKind = simulation::history::HistoryEventKind::ClockModeTransition,
                .position =
                    simulation::history::HistoryPosition{
                        .runIdentifier = base.runIdentity,
                        .publishSequence = nextPublishSequence,
                        .exactTimeSeconds = transitioned->elapsedSeconds,
                        .clockModeIdentifier = static_cast<std::uint32_t>(transitioned->mode),
                        .rootIntervalIndex = transitioned->step,
                    },
                .carrier =
                    simulation::history::CarrierReference{
                        .carrierKind = simulation::history::CarrierKind::GlobalPlanet,
                    },
                .primaryQuantity = static_cast<double>(static_cast<std::uint32_t>(sample.time.mode)),
                .secondaryQuantity = static_cast<double>(static_cast<std::uint32_t>(transitioned->mode)),
            };
            if (auto recorded = runHistory->ledger.recordEvent(transitionEvent); !recorded) {
                return std::unexpected(std::move(recorded.error()));
            }
        }
        return verified;
    }

    const auto prepared =
        dayDuration ? time::prepareDayTimeSample(sample.time, *dayDuration) : time::prepareDeepTimeSample(sample.time);
    if (!prepared) {
        return std::unexpected("Invalid physical interval for this sample");
    }
    const auto revision = sample.matter->fields->revision;
    if (revision == std::numeric_limits<std::uint64_t>::max()) {
        return std::unexpected("Matter revision exhausted");
    }
    auto advanced = [&]() {
        if constexpr (requires {
                          model.advance(*previous, *prepared, queue, cancellation, runHistory, nextPublishSequence);
                      }) {
            return model.advance(*previous, *prepared, queue, cancellation, runHistory, nextPublishSequence);
        } else {
            return model.advance(*previous, *prepared, queue, cancellation);
        }
    }();
    auto verified = verifyPublication<State>(std::move(advanced), base.runIdentity, revision + 1, prepared->after);
    if (verified && runHistory != nullptr) {
        std::uint64_t intervalPayloadIndex = simulation::history::invalidHistoryPayloadIndex;
        double potentialEnergyChangeJoules = 0.0;
        if constexpr (requires { (*verified)->lastInterval; }) {
            if ((*verified)->lastInterval.has_value()) {
                auto appendedInterval = runHistory->intervals.append(*(*verified)->lastInterval);
                if (!appendedInterval) {
                    return std::unexpected(std::move(appendedInterval.error()));
                }
                intervalPayloadIndex = static_cast<std::uint64_t>(*appendedInterval);
                potentialEnergyChangeJoules = (*verified)->lastInterval->gravitationalPotentialEnergyChangeJoules;
            }
        }
        const simulation::history::HistoryEventRecord intervalEvent{
            .domainKind = simulation::history::HistoryDomainKind::PlanetaryRun,
            .eventKind = simulation::history::HistoryEventKind::IntervalCommit,
            .position =
                simulation::history::HistoryPosition{
                    .runIdentifier = base.runIdentity,
                    .publishSequence = nextPublishSequence,
                    .exactTimeSeconds = (*verified)->sample->time.elapsedSeconds,
                    .clockModeIdentifier = static_cast<std::uint32_t>((*verified)->sample->time.mode),
                    .rootIntervalIndex = (*verified)->sample->time.step,
                },
            .carrier =
                simulation::history::CarrierReference{
                    .carrierKind = simulation::history::CarrierKind::GlobalPlanet,
                },
            .primaryQuantity = prepared->physical.durationSeconds.toDouble(),
            .secondaryQuantity = potentialEnergyChangeJoules,
            .payloadChannelIndex = intervalPayloadIndex,
        };
        if (auto recordedInterval = runHistory->ledger.recordEvent(intervalEvent); !recordedInterval) {
            return std::unexpected(std::move(recordedInterval.error()));
        }
    }
    return verified;
} catch (const std::exception& failure) {
    return std::unexpected(failure.what());
} catch (...) {
    return std::unexpected("Unknown planet calculation failure");
}
} // namespace derivean::engine::planetRun
