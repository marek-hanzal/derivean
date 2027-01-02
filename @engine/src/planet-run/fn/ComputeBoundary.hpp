#pragma once
#include "planet-run/fn/AgeYears.hpp"
#include "planet-run/schema/PlanetRunHistory.hpp"
#include "planet-run/schema/RunStatus.hpp"
#include <cstdint>
#include <limits>
#include <optional>
#include <stop_token>

namespace derivean::core {
class WorkQueue;
} // namespace derivean::core

namespace derivean::engine::planetRun {
template <class State> using BoundaryResult = std::expected<std::shared_ptr<const State>, std::string>;

[[nodiscard]] inline std::expected<simulation::time::SampleTime, simulation::time::SampleTimeError>
transitionSampleTime(const simulation::time::SampleTime& time, simulation::time::TimeMode targetMode) noexcept {
    return targetMode == simulation::time::TimeMode::DayTime ? simulation::time::enterDayTime(time)
                                                             : simulation::time::returnToDeepTime(time);
}

template <class Sample> [[nodiscard]] inline std::optional<std::uint64_t> readSampleRevision(const Sample& sample) {
    if constexpr (requires { sample.columns->revision; }) {
        if (!sample.columns) {
            return std::nullopt;
        }
        return sample.columns->revision;
    } else {
        if (!sample.matter || !sample.matter->fields) {
            return std::nullopt;
        }
        return sample.matter->fields->revision;
    }
}

template <class State>
BoundaryResult<State> verifyPublication(BoundaryResult<State> result, std::uint64_t runIdentity, std::uint64_t revision,
                                        const simulation::time::SampleTime& time) {
    if (!result) {
        return result;
    }
    const auto& state = *result;
    if (!state || state->runIdentity != runIdentity || !state->sample) {
        return std::unexpected("Missing publication of the expected run, revision and exact clock");
    }
    const auto publishedRevision = readSampleRevision(*state->sample);
    if (!publishedRevision || *publishedRevision != revision || state->sample->time != time) {
        return std::unexpected("Missing publication of the expected run, revision and exact clock");
    }
    return result;
}

[[nodiscard]] inline simulation::time::SampleTime resolveInitialSampleTimeForConfiguration(
    const Configuration& configuration) noexcept {
    namespace time = simulation::time;
    const bool isSandbox = configuration.initializationMode == PlanetInitializationMode::SandboxShowcase;
    const std::uint64_t initialStep = isSandbox ? configuration.stepCount : 0U;
    const auto boundary = time::deepTimeBoundary(initialStep, configuration.stepCount);
    time::SampleTime initialTime = boundary.has_value() ? *boundary : time::SampleTime{};
    if (isSandbox) {
        // Offset +91 solar days + 16 h 30 m from 21 Dec 00:00 UTC -> vernal equinox late afternoon (16:30 UTC,
        // ~21-24 deg raking sun elevation on the main prime-meridian showcase islands) so relief highlights, long
        // cast shadows, desert varnish, and valley haze pop immediately on entry.
        constexpr std::int64_t vernalEquinoxGoldenHourOffsetSeconds = 91LL * 86'400LL + 16LL * 3'600LL + 30LL * 60LL;
        initialTime.elapsedSeconds =
            initialTime.elapsedSeconds + time::ExactSeconds{vernalEquinoxGoldenHourOffsetSeconds};
    }
    return initialTime;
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
                                        resolveInitialSampleTimeForConfiguration(base.configuration));
    }

    const auto& sample = *previous->sample;
    const auto currentRevision = readSampleRevision(sample);
    if (!currentRevision) {
        return std::unexpected("Missing committed planet state");
    }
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
        auto verified = verifyPublication<State>(std::move(state), base.runIdentity, *currentRevision, *transitioned);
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
    const auto revision = *currentRevision;
    if (revision == std::numeric_limits<std::uint64_t>::max()) {
        return std::unexpected("Planet revision exhausted");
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
        double internalEnergyChangeJoules = 0.0;
        if constexpr (requires { (*verified)->lastInterval; }) {
            if ((*verified)->lastInterval.has_value()) {
                auto appendedInterval = runHistory->intervals.append(*(*verified)->lastInterval);
                if (!appendedInterval) {
                    return std::unexpected(std::move(appendedInterval.error()));
                }
                intervalPayloadIndex = static_cast<std::uint64_t>(*appendedInterval);
                if ((*verified)->lastInterval->endpointBalance.has_value()) {
                    internalEnergyChangeJoules = (*verified)->lastInterval->endpointBalance->internalEnergyJoules;
                }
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
            .secondaryQuantity = internalEnergyChangeJoules,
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
