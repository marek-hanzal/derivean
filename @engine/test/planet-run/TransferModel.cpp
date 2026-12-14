#include "TransferModel.hpp"
#include "calculation-acceptance/StepGraph.hpp"
#include <utility>

namespace derivean::engine::test::planetChecks {
TransferModel::Result TransferModel::initialize(Configuration configuration, std::uint64_t runIdentity,
                                                std::stop_token cancellation, WorkQueue&) {
    if (holdInitialization) {
        std::exchange(holdInitialization, nullptr)->block();
        require(cancellation.stop_requested(), "superseded initialization never received cancellation");
        // Even a model returning a late success must not supersede its replacement.
    }
    const auto fault = initializationFault ? initializationFault->load() : InitializationFault::none;
    if (fault == InitializationFault::failure) {
        return std::unexpected("controlled initialization failure");
    }
    const auto time =
        simulation::time::deepTimeBoundary(fault == InitializationFault::wrongTime ? 1 : 0, configuration.stepCount)
            .value();
    auto sample = samples::startEvent(time);
    if (fault == InitializationFault::wrongRevision) {
        sample.matter =
            checked(world::makeMatterView(simulation::test::separatedLayers(), 2, simulation::test::controlLayout));
    } else if (fault == InitializationFault::staleRun) {
        --runIdentity;
    }
    TransferStore store{std::move(sample)};
    history.push_back(store.read());
    return std::make_shared<const Snapshot>(runIdentity, history.back());
}

TransferModel::Result TransferModel::advance(const Snapshot& base, const simulation::time::PreparedSample& prepared,
                                             WorkQueue& queue, std::stop_token) {
    const auto third = prepared.after.step == 3;
    if (third && holdThird) {
        std::exchange(holdThird, nullptr)->block();
    }
    const auto fault = third && corruptThird && corruptThird->load() ? steps::Fault::imbalance : steps::Fault::none;
    TransferStore store{*base.sample};
    const auto previous = store.read();
    samples::EventTrace trace;
    auto attempt = steps::prepareStep(store, previous, prepared, trace, fault, 2, 10);
    const auto outcome = execution::executeSample(attempt, queue);
    if (!outcome) {
        require(!attempt.published && previous == store.read(), "failed control published partial state");
        return std::unexpected(outcome.error().reason);
    }
    samples::requireCommitted(outcome);
    require(attempt.published == store.read() && attempt.published->time == prepared.after &&
                trace.boundaries.size() == 1 && trace.forecasts.size() == 2 &&
                trace.forecasts.front().first.iteration == 1 && trace.forecasts.back().first.iteration == 2 &&
                trace.forecasts.front().first.interval == trace.forecasts.back().first.interval,
            "expected one settled transfer after exactly two graph passes");
    compare(trace.sentJoules, 10, "S09 transfer J");
    compare(trace.returnedJoules, 0, "S09 reverse transfer J");
    history.push_back(attempt.published);
    return std::make_shared<const Snapshot>(base.runIdentity, history.back());
}
} // namespace derivean::engine::test::planetChecks
