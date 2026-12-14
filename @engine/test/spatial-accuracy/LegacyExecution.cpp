#include "LegacyExecution.hpp"
#include "calculation-execution/fn/ExecuteSample.hpp"
#include "interval/fn/Intervals.hpp"
#include "planet-run/RunExpectations.hpp"
#include "sample-time/fn/SampleTimeOperations.hpp"
#include "seeded-planet/schema/Initialization.hpp"
#include <optional>

namespace derivean::engine::test::spatialAccuracy {
namespace {
namespace graph = simulation::graph;

// The generic graph lacks the explicit spatial-field contract of the S10 production graph.
using Decision = graph::Field<"decision", graph::Quantity::decision, graph::Scope::interval>;

Decision calculate() {
    return {};
}

using Graph = graph::Graph<graph::Node<"check", "legacy", calculate>>;

struct Bindings {
    using State = execution::WorkingState<std::monostate>;
    std::optional<world::MaterialFieldGradient> gradient;

    std::expected<void, std::string> apply(const Decision&, State& state, const execution::Occurrence&) const {
        if (gradient) {
            state.points.front().fieldGradients.push_back(*gradient);
        }
        return {};
    }

    std::expected<void, std::string> validate(const State&, const State&) const {
        return {};
    }
};

} // namespace

void checkLegacyExecution(const world::MatterView& uniform, const world::MatterView& motion,
                          const simulation::time::SampleTime& time) {
    namespace clock = simulation::time;
    namespace interval = simulation::interval;
    const auto revision = uniform->fields->revision;
    const auto gradient = motion->fields->fieldGradients.at(0);
    const auto prepared = clock::prepareDeepTimeSample(time).value();
    WorkQueue queue{1};
    const auto check = [&](const world::MatterView& matter, bool addGradient, std::string_view reason) {
        seededPlanet::Store store{{matter, time, {}}};
        const auto base = store.read();
        const auto precedingLease = store.begin(base);
        auto attempt = execution::beginSample<Graph>(store, base, prepared,
                                                     Bindings{addGradient ? std::optional{gradient} : std::nullopt},
                                                     {{1, "legacy", 0, interval::rootInterval(revision)}});
        const auto outcome = execution::executeSample(attempt, queue);
        if (!reason.empty()) {
            require(!outcome && outcome.error().reason.find(reason) != std::string::npos && store.read() == base &&
                        !attempt.published,
                    std::format("S03 must reject {} without publishing or advancing time, got '{}'", reason,
                                outcome ? "success" : outcome.error().reason));
            require(addGradient || store.isActive(precedingLease), "invalid base displaced an active lease");
        } else {
            require(outcome && *outcome == execution::ExecutionStatus::committed && attempt.published == store.read() &&
                        attempt.published->time == prepared.after &&
                        attempt.published->matter->fields->revision == revision + 1,
                    "S03 no longer commits a homogeneous sample");
        }
    };
    check(motion, false, "cannot evolve matter with spatial gradients");
    check(uniform, true, "projection contains unsupported spatial gradients");
    check(uniform, false, {});
}
} // namespace derivean::engine::test::spatialAccuracy
