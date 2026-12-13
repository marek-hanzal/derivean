#pragma once
#include "CalculationPorts.hpp"
#include <limits>

namespace derivean::engine::test::samples {
// #467 control only. The physical clock is measured from the event's exact origin.
using Pulse = Energy<"pulse", Origin::committed>;
using Received = Energy<"received", Origin::committed>;
using Pending = Energy<"pending", Origin::committed>;
using NoFeedback = Energy<"initialReturn", Origin::committed>;
using Previous = Energy<"previousReturn", Origin::previous>;
using Feedback = Energy<"returnEstimate">;
using Sample = Field<"eventSample", Quantity::context, Scope::interval, Origin::committed>;
using Horizon = Field<"forecastHorizon", Quantity::intervalPosition, Scope::interval>;
using ObservationTime = Field<"observationTime", Quantity::intervalPosition, Scope::interval>;
using Alert = Changes<"provisionalAlert">;
using AlertEnergy = Energy<"alertEnergy">;
using Forecast = Energy<"energyAfterReturn">;
using Observed = Energy<"downstreamEnergy">;
using Forward = Request<"forward", Stocks>;
using Return = Request<"return", Stocks>;
using Onset = Changes<"onset">;
using Reaction = Changes<"reaction">;
using NextReceived = Energy<"nextReceived">;
using NextPending = Energy<"nextPending">;

inline constexpr double forwardWatts = 10;
inline constexpr double returnWatts = 2;
inline constexpr double returnSeconds = 3;
inline constexpr double thresholdJoules = 10;
inline constexpr std::uint64_t lowerArea = 1;
inline constexpr std::uint64_t upperArea = 2;

// All control cuts are small exact fractions in the local interval, even at the planetary epoch.
inline interval::IntervalPosition cutAt(const auto& context, const clock::ExactSeconds& offsetSeconds) {
    const clock::ExactSeconds fraction = offsetSeconds / context.value.physicalInterval.durationSeconds;
    if (fraction < 0 || fraction > 1 || denominator(fraction) > std::numeric_limits<std::uint64_t>::max()) {
        throw std::runtime_error("event cut outside the small rational control");
    }
    return interval::bindPosition(context.value.interval, {numerator(fraction).convert_to<std::uint64_t>(),
                                                           denominator(fraction).convert_to<std::uint64_t>()})
        .value();
}

inline auto release(const Context& context, const Pulse& pulse, const Received& received) {
    const auto& range = context.value.physicalInterval;
    Decision<"releaseResolution"> decision;
    Onset changes;
    Forward requests;
    if (range.beginSeconds < 3) {
        const auto untilStart = 3 - range.beginSeconds;
        decision.value.action = CalculationAction::sleep;
        if (range.durationSeconds > untilStart) {
            decision.value.position = cutAt(context, untilStart);
        }
    } else if (pulse.value > received.value) {
        const clock::ExactSeconds remaining = clock::ExactSeconds{pulse.value - received.value} / forwardWatts;
        if (remaining < range.durationSeconds) {
            decision.value = {CalculationAction::split, cutAt(context, remaining)};
        } else {
            const double joules = forwardWatts * range.durationSeconds.convert_to<double>();
            requests.value.push_back({1,
                                      interval::bindPosition(context.value.interval, {1, 1}).value(),
                                      lowerArea,
                                      upperArea,
                                      {{}, joules}});
        }
    }
    // Wake the receiver on the first contributing interval. Later cuts inherit that activation.
    if (!requests.value.empty() && received.value == 0) {
        changes.value.push_back({upperArea, interval::bindPosition(context.value.interval, {0, 1}).value()});
    }
    return std::tuple{requests, changes, decision};
}

inline auto returnEnergy(const Context& context, const Previous& previous) {
    Decision<"returnResolution"> decision;
    Return requests;
    if (previous.value > 0) {
        const auto duration = context.value.physicalInterval.durationSeconds;
        const clock::ExactSeconds remaining = clock::ExactSeconds{previous.value} / returnWatts;
        if (remaining < duration) {
            decision.value = {CalculationAction::split, cutAt(context, remaining)};
        } else {
            requests.value.push_back({2,
                                      interval::bindPosition(context.value.interval, {1, 1}).value(),
                                      upperArea,
                                      lowerArea,
                                      {{}, returnWatts * duration.convert_to<double>()}});
        }
    }
    return std::tuple{requests, decision};
}

inline Settlement settleEvent(const Stocks& stocks, const Forward& forward, const Return& response) {
    auto requests = forward.value;
    requests.append_range(response.value);
    return resolve(stocks, requests);
}

inline double approvedJoules(const Settlement& settlement, std::uint64_t source) {
    double joules = 0;
    for (const auto& approved : settlement.value.approved) {
        if (approved.source == source) {
            joules += approved.amount.internalEnergyJoules;
        }
    }
    return joules;
}

// Only the awakened receiver can start a return. A crossing inside a trial requires finer resolution.
inline auto receive(const Context& context, const Received& received, const Pending& pending,
                    const Settlement& settlement) {
    const auto incoming = approvedJoules(settlement, lowerArea);
    const auto outgoing = approvedJoules(settlement, upperArea);
    Decision<"receiverResolution"> decision;
    Reaction changes;
    NextReceived total{received.value + incoming};
    NextPending remaining{pending.value - outgoing};
    if (received.value < thresholdJoules && total.value >= thresholdJoules) {
        const auto offset = context.value.physicalInterval.durationSeconds *
                            clock::ExactSeconds{thresholdJoules - received.value} / incoming;
        const auto start = cutAt(context, offset);
        if (total.value > thresholdJoules) {
            decision.value = {CalculationAction::split, start};
        } else {
            changes.value.push_back({lowerArea, start});
            remaining.value += returnWatts * returnSeconds;
        }
    }
    return std::tuple{total, remaining, changes, decision};
}

// Project the trial settlement to the end of B's pending return, capped by the current sample.
// Both trials project to the same physical time. Only the previous iteration's flow estimate changes.
inline auto forecast(const Context& context, const Sample& sample, const Settlement& settlement,
                     const Previous& previous, const Pending& pending, const Pulse& pulse, const Received& received) {
    const auto& range = context.value.physicalInterval;
    const auto& root = sample.value.physicalInterval;
    const auto end = range.beginSeconds + range.durationSeconds;
    const auto responseEnd = range.beginSeconds + clock::ExactSeconds{pending.value} / returnWatts;
    const auto horizon = std::min(root.beginSeconds + root.durationSeconds, std::max(end, responseEnd));
    const auto seconds = (horizon - end).convert_to<double>();
    const auto lower = amountAt(settlement.value.stocks, lowerArea).internalEnergyJoules;
    const auto stillToSend = pulse.value - received.value - approvedJoules(settlement, lowerArea);
    const auto stillToReturn = previous.value - approvedJoules(settlement, upperArea);
    const auto projected =
        lower - std::min(stillToSend, seconds * forwardWatts) + std::min(stillToReturn, seconds * returnWatts);
    return std::tuple{Forecast{projected}, Horizon{cutAt(sample, horizon - root.beginSeconds)}};
}

inline auto checkFeedback(const Context& context, const Forecast& prediction, const Horizon& horizon,
                          const Pending& pending, const Previous& previous) {
    Decision<"convergence"> decision;
    Alert alert;
    if (previous.value != pending.value) {
        decision.value = {CalculationAction::repeat};
        alert.value.push_back({4, interval::bindPosition(context.value.interval, {1, 1}).value()});
    }
    return std::tuple{Observed{prediction.value}, ObservationTime{horizon.value}, Feedback{pending.value}, decision,
                      alert};
}

inline AlertEnergy relay(const Observed& observed) {
    return {observed.value};
}

inline Energy<"independentResult"> independent(const Context& context) {
    return {context.value.physicalInterval.durationSeconds.convert_to<double>() * 1.0}; // 1 W control integral
}

using ShortEventGraph =
    Graph<Source<Context>, Source<Sample>, Source<Stocks>, Source<Received>, Source<Pending>, Source<Pulse>,
          Source<NoFeedback>, Node<"pulse", "lower", release>, Node<"return", "lower", returnEnergy>,
          Balance<"balance", "lower", settleEvent, Stocks>, Publish<Settlement>, Node<"receive", "upper", receive>,
          Publish<Onset>, Wake<Onset, "upper">, Publish<Reaction>, Wake<Reaction, "lower">,
          Node<"forecast", "lower", forecast>, Node<"downstream", "lower", checkFeedback>, Publish<Alert>,
          Wake<Alert, "provisional">, Publish<Observed>, Node<"relay", "provisional", relay>,
          Iteration<Previous, NoFeedback, Feedback>, Node<"independent", "isolated", independent>>;
} // namespace derivean::engine::test::samples
