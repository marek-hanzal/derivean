#include "EventHistory.hpp"
#include "EventPersistence.hpp"
#include "FieldEvidence.hpp"
#include "calculation-acceptance/CompletionOrder.hpp"
#include "calculation-acceptance/StepGraph.hpp"

namespace derivean::engine::test::planetRestart {
namespace {
namespace clock = simulation::time;
using samples::EventStore;
using samples::EventTrace;
using samples::startEvent;

void observe(const std::filesystem::path& directory, std::string_view boundary, const EventStore::Sample& sample,
             bool record, double lowerJoules, double upperJoules, double pendingJoules) {
    FieldEvidence evidence{directory / boundary, record};
    observeTime(evidence, sample.time);
    observeMatter(evidence, *sample.matter);
    evidence.region = 0;
    const auto& [origin, pulse, received, pending, independentIntegral, alert] = sample.continuation;
    evidence.seconds("event.origin", origin);
    evidence.field("event.pulse", "J", pulse);
    evidence.field("event.received", "J", received);
    evidence.field("event.pending", "J", pending);
    evidence.field("event.independentIntegral", "J", independentIntegral);
    evidence.field("event.alert", "J", alert);
    const auto energies = eventEnergies(sample.matter);
    compare(energies.front(), lowerJoules, std::format("{} | area A J", boundary));
    compare(energies.back(), upperJoules, std::format("{} | area B J", boundary));
    compare(energies.front() + energies.back(), 1100, std::format("{} | combined J", boundary));
    compare(pending, pendingJoules, std::format("{} | future return J", boundary));
    evidence.finish();
}

void runFixedTransfer(const std::filesystem::path& directory, std::string_view action, OrderedBatches& queue) {
    const bool reference = action == "reference";
    const bool load = action == "resume";
    EventStore store{load ? restoreEvent(directory / "fixed-5.planet", EventGraph::fixedStep)
                          : startEvent(clock::deepTimeBoundary(0, 16).value())};
    const auto observeStep = [&](unsigned completed) {
        const auto sample = store.read();
        require(sample->time == clock::deepTimeBoundary(completed, 16).value() &&
                    sample->matter->fields->revision == completed + 1,
                "10 J step lost its exact clock or revision");
        observe(directory, std::format("fixed-{}", completed), *sample, reference, 1000.0 - 10 * completed,
                100.0 + 10 * completed, 0);
    };
    const unsigned start = load ? 5 : 0;
    const unsigned end = action == "save" ? 5 : 11;
    observeStep(start);
    for (unsigned completed = start + 1; completed <= end; ++completed) {
        EventTrace trace;
        auto attempt = steps::step(store, store.read(), trace);
        samples::requireCommitted(execution::executeSample(attempt, queue));
        observeStep(completed);
    }
    if (action == "save") {
        const auto path = directory / "fixed-5.planet";
        saveEvent(path, EventGraph::fixedStep, *store.read());
        checkVaryingSaveRejection(path, EventGraph::fixedStep, *store.read());
    }
}

clock::SampleTime initialReturnTime() {
    // #467's four-second final Deep Time interval on the exact planetary clock.
    constexpr std::uint64_t count = 4'568'000'000ULL * 31'557'600 / 4;
    return clock::deepTimeBoundary(count - 1, count).value();
}

void enterDay(EventStore& store) {
    const auto before = store.read();
    store.replace({before->matter, clock::enterDayTime(before->time).value(), before->continuation});
    require(before->time.elapsedSeconds == store.read()->time.elapsedSeconds, "event changed time on mode transition");
}

void runReturn(const std::filesystem::path& directory, std::string_view action, std::string_view checkpoint,
               OrderedBatches& queue) {
    const bool reference = action == "reference";
    const bool load = action == "resume";
    const bool idle = checkpoint == "return-idle-5";
    EventStore store{load ? restoreEvent(directory / (std::string(checkpoint) + ".planet"), EventGraph::returnEnergy)
                          : startEvent(initialReturnTime())};
    const auto observeReturn = [&](std::string_view boundary, unsigned second, double lower, double upper,
                                   double pending) {
        const auto sample = store.read();
        const auto origin = initialReturnTime().elapsedSeconds;
        require(sample->time.elapsedSeconds - origin == second, std::format("{} missed its local clock", boundary));
        const auto expectedMode = boundary == "return-deep-4" ? clock::TimeMode::DeepTime : clock::TimeMode::DayTime;
        require(sample->time.mode == expectedMode, std::format("{} lost its clock mode", boundary));
        observe(directory, boundary, *sample, reference, lower, upper, pending);
        if (action == "save") {
            saveEvent(directory / (std::string(boundary) + ".planet"), EventGraph::returnEnergy, *sample);
        }
    };
    const auto advanceDayTo = [&](unsigned localSecond) {
        const auto before = store.read();
        const auto elapsed = before->time.elapsedSeconds - before->continuation.originSeconds;
        const auto prepared = clock::prepareDayTimeSample(before->time, clock::ExactSeconds{localSecond} - elapsed);
        EventTrace trace;
        samples::advanceEvent(store, before, prepared.value(), trace, queue);
    };
    if (!load || checkpoint == "return-deep-4") {
        if (!load) {
            EventTrace trace;
            const auto before = store.read();
            samples::advanceEvent(store, before, clock::prepareDeepTimeSample(before->time).value(), trace, queue);
        }
        observeReturn("return-deep-4", 4, 990, 110, 6);
        enterDay(store);
    }
    if (!load || checkpoint == "return-deep-4" || checkpoint == "return-day-4") {
        observeReturn("return-day-4", 4, 990, 110, 6);
        advanceDayTo(5);
    }
    if (!idle) {
        observeReturn("return-day-5", 5, 982, 118, 4);
        const auto fifth = store.read();
        if (action != "save") {
            advanceDayTo(7);
            observeReturn("return-day-7", 7, 986, 114, 0);
            advanceDayTo(10);
            observeReturn("return-day-10", 10, 986, 114, 0);
        }
        if (load) {
            return;
        }
        auto withoutReturn = *fifth;
        withoutReturn.continuation.pendingJoules = 0;
        store.replace(std::move(withoutReturn));
    }
    observeReturn("return-idle-5", 5, 982, 118, 0);
    if (action != "save") {
        advanceDayTo(7);
        observeReturn("return-idle-7", 7, 982, 118, 0);
        advanceDayTo(10);
        observeReturn("return-idle-10", 10, 982, 118, 0);
    }
}
} // namespace

void runEvent(std::string_view action, const std::filesystem::path& directory, std::string_view scenario,
              std::string_view checkpoint) {
    const bool load = action == "resume";
    require(action == "reference" || action == "save" || load, "unknown event restart action");
    WorkQueue workers{action == "reference" ? 1u : (load ? 4u : 2u)};
    OrderedBatches queue{workers, load ? CompletionOrder::reverse : CompletionOrder::forward};
    if (scenario == "fixed") {
        require(!load || checkpoint == "fixed-5", "unknown fixed transfer checkpoint");
        runFixedTransfer(directory, action, queue);
    } else {
        require(scenario == "return", "unknown event scenario");
        require(!load || checkpoint == "return-deep-4" || checkpoint == "return-day-4" ||
                    checkpoint == "return-day-5" || checkpoint == "return-idle-5",
                "unknown return checkpoint");
        runReturn(directory, action, checkpoint, queue);
        if (checkpoint != "return-idle-5") {
            require(queue.largestBatch > 1, "return control did not exercise parallel visit order");
        }
    }
}
} // namespace derivean::engine::test::planetRestart
