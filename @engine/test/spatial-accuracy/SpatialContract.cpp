#include "SpatialContract.hpp"

#include "SpatialReadingFixtures.hpp"
#include "adaptive/AdaptiveMatter.hpp"
#include "calculation-execution/fn/InitializeSample.hpp"
#include "calculation-graph/fn/CompileGraph.hpp"
#include "interval/fn/Intervals.hpp"
#include "matter-field/fn/MaterialField.hpp"

#include <cstddef>
#include <cstdint>
#include <cstdio>
#include <exception>
#include <expected>
#include <format>
#include <memory>
#include <span>
#include <string>
#include <string_view>
#include <type_traits>
#include <utility>
#include <vector>

namespace derivean::engine::test::spatialAccuracy {
namespace {
namespace graph = simulation::graph;
namespace clock = simulation::time;
using fixtures::checked;
using fixtures::require;

using Continuation = std::uint64_t;
using Store = execution::SampleStore<clock::SampleTime, Continuation>;
using State = execution::WorkingState<Continuation>;
using MatterInput =
    graph::Field<"affineInventory", graph::Quantity::matterView, graph::Scope::region, graph::Origin::committed>;
using MatterOutput = graph::Field<"retainedInventory", graph::Quantity::matterView, graph::Scope::region>;

constexpr std::uint64_t revision = 9;
constexpr world::SpatialLayout layout{{{-1, -1, -1}, {2, 2, 2}}, 1, 8};
constexpr auto publicationError = "affine probe publication rejected";
constexpr auto baseGradientError = "S03 execution cannot evolve matter with spatial gradients";
constexpr auto projectionGradientError = "S03 projection contains unsupported spatial gradients at point 0";

world::MaterialPointInput affinePoint() {
    using Quantity = world::MaterialFieldQuantity;
    return {{{{{}, {1, 0, 0}, {0, 1, 0}, {0, 0, 1}}}},
            {{17, 1}},
            8,
            {0, 0, 1},
            {{Quantity::componentMass, 17, {1, 0, 0}},
             {Quantity::internalEnergy, 0, {0, 2, 0}},
             {Quantity::momentumZ, 0, {0, 0, 3}}}};
}

MatterOutput retainAffineMatter(const MatterInput& input) {
    return {input.value};
}

using Graph =
    graph::Graph<graph::Source<MatterInput>, graph::Node<"retainAffineMatter", "affineProbe", retainAffineMatter>>;
using OtherGraph =
    graph::Graph<graph::Source<MatterInput>, graph::Node<"otherAffineMatter", "affineProbe", retainAffineMatter>>;

struct Bindings {
    using SpatialFieldProjection = execution::SpatialFieldProjectionFor<Graph, Bindings>;
    bool rejectPublication = false;

    std::expected<MatterInput, std::string> read(std::type_identity<MatterInput>, const State& state,
                                                 const execution::Occurrence&) const {
        return MatterInput{state.matter};
    }

    std::expected<void, std::string> apply(const MatterOutput& output, const world::MatterView& base, State& state,
                                           execution::ExecutionCounts&) {
        if (output.value != base || state.matter != base ||
            world::pointFieldGradients(*output.value->fields, 0).size() != 3) {
            return std::unexpected("affine probe did not receive the complete base view");
        }
        ++state.continuation;
        return {};
    }

    std::expected<void, std::string> apply(const MatterOutput&, State& state, const execution::Occurrence&) const {
        state.points.push_back(affinePoint());
        return {};
    }

    std::expected<void, std::string> validateBase(const world::MatterView&) const {
        return {};
    }

    std::expected<void, std::string> validateFrame(const clock::PhysicalInterval&,
                                                   const std::vector<execution::Activation>&) const {
        return {};
    }

    std::expected<void, std::string> validate(const State& before, const State& after) const {
        if (after.matter != before.matter || !after.points.empty() || after.continuation != before.continuation + 1) {
            return std::unexpected("affine probe lost matter or continuation during projection");
        }
        return {};
    }

    std::expected<world::MatterView, std::string> preparePublication(const world::MatterView& base,
                                                                     const world::MatterView& candidate,
                                                                     execution::ExecutionCounts&) const {
        if (rejectPublication) {
            return std::unexpected(publicationError);
        }
        auto snapshot = std::make_shared<world::MatterSnapshot>(*candidate);
        auto fields = std::make_shared<world::MaterialFields>(*snapshot->fields);
        fields->revision = base->fields->revision + 1;
        snapshot->fields = std::move(fields);
        return world::MatterView{std::move(snapshot)};
    }

    template <class Plan>
    std::expected<bool, execution::ExecutionFailure> repair(const execution::detail::ExecutionGroup<Plan>&,
                                                            const world::MatterView&, world::MatterView&,
                                                            execution::ExecutionCounts&) {
        return false;
    }

    void setPendingIntervals(std::size_t) {
    }

    std::uint64_t evaluationsRemaining(const execution::ExecutionCounts& counts) const {
        return counts.evaluations == 0 ? 1 : 0;
    }

    world::SpatialLayout initialLayout() const {
        return layout;
    }

    std::expected<void, std::string> validateInitialMatter(const world::MatterView&) const {
        return {};
    }
};

struct IncompleteBindings : Bindings {
    using SpatialFieldProjection = execution::SpatialFieldProjectionFor<Graph, IncompleteBindings>;

    void preparePublication(const world::MatterView&, const world::MatterView&,
                            execution::ExecutionCounts&) const = delete;
};

struct InheritedBindings : Bindings {};

static_assert(execution::SpatialFieldBindings<Graph, Bindings, Continuation>);
static_assert(!execution::SpatialFieldBindings<OtherGraph, Bindings, Continuation>);
static_assert(!execution::SpatialFieldBindings<Graph, IncompleteBindings, Continuation>);
static_assert(!execution::SpatialFieldBindings<Graph, InheritedBindings, Continuation>);
using Initialization = execution::ExecutionAttempt<Graph, clock::SampleTime, Continuation, Bindings, true>;
static_assert(!Initialization::preservesSpatialFields);

template <class Plan = Graph>
auto begin(Store& store, const Store::View& base, const clock::PreparedSample& prepared, auto bindings) {
    return execution::beginSample<Plan>(store, base, prepared, bindings,
                                        {{1, "affineProbe", 0, simulation::interval::rootInterval(revision)}});
}

void requireRejection(const auto& outcome, std::string_view reason, std::string_view scenario) {
    require(
        !outcome && outcome.error().reason == reason,
        std::format("{} expected '{}', observed '{}'", scenario, reason, outcome ? "success" : outcome.error().reason));
}

template <class Plan = Graph>
void checkGradientGuard(Store& store, const Store::View& base, const clock::PreparedSample& prepared, WorkQueue& queue,
                        auto bindings, std::string_view scenario) {
    const auto priorLease = store.begin(base);
    auto attempt = begin<Plan>(store, base, prepared, bindings);
    requireRejection(execution::executeSample(attempt, queue), baseGradientError, scenario);
    require(store.read() == base && !attempt.published && store.isActive(priorLease) && !attempt.counts.evaluations,
            std::format("{} changed the committed state, displaced the prior lease, or evaluated a node", scenario));
}

void checkPublication(const world::MaterialPointInput& point, Store& store, const Store::View& base,
                      const clock::PreparedSample& prepared, WorkQueue& queue) {
    auto rejected = begin(store, base, prepared, Bindings{.rejectPublication = true});
    requireRejection(execution::executeSample(rejected, queue), publicationError, "publication rollback");
    require(store.read() == base && !rejected.published && rejected.counts.acceptedIntervals == 1,
            "publication failure leaked the sample or skipped accepted private work");

    auto resumed = begin(store, base, prepared, Bindings{});
    const auto paused = execution::executeSample(resumed, queue, 0);
    require(paused == execution::ExecutionStatus::paused && store.read() == base && !resumed.published,
            "affine probe published while paused");
    const auto committed = execution::executeSample(resumed, queue);
    require(committed == execution::ExecutionStatus::committed,
            std::format("affine probe failed to commit: {}",
                        committed ? "unexpected execution status" : committed.error().reason));
    const auto published = store.read();
    require(published == resumed.published && published->time == prepared.after &&
                published->continuation == base->continuation + 1 && resumed.counts.evaluations == 1,
            "the affine probe did not publish the prepared time, matter and continuation together");
    const auto expected =
        checked(world::makeMatterView(std::span{&point, 1}, revision + 1, layout), "expected fixture");
    adaptive::compareMatterBits(published->matter, expected);
}

void checkExecutionContract() {
    const auto point = affinePoint();
    const auto matter = checked(world::makeMatterView(std::span{&point, 1}, revision, layout), "affine fixture");
    const auto time = clock::deepTimeBoundary(0, 2).value();
    const auto prepared = clock::prepareDeepTimeSample(time).value();
    Store store{{matter, time, 37}};
    const auto base = store.read();
    WorkQueue queue{1};
    checkGradientGuard<OtherGraph>(store, base, prepared, queue, Bindings{}, "wrong graph");
    checkGradientGuard(store, base, prepared, queue, IncompleteBindings{}, "incomplete spatial binding");
    checkGradientGuard(store, base, prepared, queue, InheritedBindings{}, "inherited spatial declaration");

    auto initialization = execution::beginInitialization<Graph>(store, base, 2, Bindings{}, 1);
    requireRejection(execution::executeSample(initialization, queue), projectionGradientError, "initialization");
    require(store.read() == base && !initialization.published, "initialization replaced the base despite rejection");

    checkPublication(point, store, base, prepared, queue);
}
} // namespace

bool checkSpatialContract() try {
    checkExecutionContract();
    std::puts("S03 spatial contract | independent graph, affine publication, fail-closed bindings and rollback PASS");
    return true;
} catch (const std::exception& failure) {
    std::fprintf(stderr, "S03 spatial contract failed | %s\n", failure.what());
    return false;
}
} // namespace derivean::engine::test::spatialAccuracy
