#include "Evolution.hpp"
#include "calculation-acceptance/Expect.hpp"
#include "gravity/fn/Gravity.hpp"
#include "hydrostatic-graph/HeatGraph.hpp"
#include "hydrostatic-material/fn/Material.hpp"
#include "material-geometry/fn/VolumeGeometry.hpp"
#include "matter-query/fn/ReadMatter.hpp"
#include <cstdio>

namespace derivean::engine::test::seededReplay {
namespace {
using namespace simulation::graph;
using namespace simulation::thermal;
using hydrostaticControl::Context;
using hydrostaticControl::Destination;
using hydrostaticControl::Pulse;
namespace clock = simulation::time;

// Unlike the isothermal S06 control, this imposed pulse permits unequal starting temperatures.
PointTransfers transfer(const Context& context, const Destination& destination, const Pulse& pulse,
                        const BeforeTransfer& initial) {
    const auto source = context.value.area;
    const auto target = destination.value.area;
    require(initial.value && initial.value->at(source).components.size() == 2 &&
                initial.value->at(target).components.size() == 2,
            "S08 control needs both constituents at both points");
    PointTransfers requests;
    requests.value.push_back({1, destination.value.position, source, target, {{}, pulse.value}});
    return requests;
}

using TransferGraph = Graph<Source<Context>, Source<Destination>, Source<Pulse>, Source<PointLaws>, Source<PointStocks>,
                            Source<OccupiedVolumes>, InitialNode, Node<"exchangeEnergy", "thermodynamics", transfer>,
                            BalanceNode, SettledNode>;

void advance(EvolutionStore& store, WorkQueue& workers, const clock::PreparedSample& prepared, double joules) {
    const auto base = store.read();
    const auto& original = *base->matter->fields;
    constexpr std::size_t source = 0;
    constexpr std::size_t recipient = 1;
    const PointLaws laws{{simulation::thermodynamics::ironLaw(), simulation::thermodynamics::forsteriteLaw()}};
    auto attempt = execution::beginSample<TransferGraph>(
        store, base, prepared, hydrostaticControl::HeatBindings{prepared.physical, recipient, joules, laws},
        {{1, "", source, simulation::interval::rootInterval(original.revision)}});

    // The balance has run. The accepted inventory and its new equilibrium must still be private.
    const auto paused = execution::executeSample(attempt, workers, TransferGraph::plan.nodes.size() - 1);
    if (!paused) {
        throw std::runtime_error(paused.error().reason);
    }
    require(*paused == execution::ExecutionStatus::paused && !attempt.published && store.read() == base,
            "S08 energy transfer became visible before validation");
    const auto status = execution::executeSample(attempt, workers);
    if (!status) {
        throw std::runtime_error(status.error().reason);
    }
    const auto current = store.read();
    require(*status == execution::ExecutionStatus::committed && current == attempt.published &&
                current->time == prepared.after && attempt.counts.acceptedIntervals == 1,
            "S08 transfer did not publish exactly one new sample");
    const auto& result = *current->matter->fields;
    const auto change = [&](std::size_t point) {
        return result.internalEnergyJoules.at(point) - original.internalEnergyJoules.at(point);
    };
    compare(change(source), -joules, "S08 point 0 energy change J");
    compare(change(recipient), joules, "S08 point 1 energy change J");
    auto expected = original;
    ++expected.revision;
    expected.internalEnergyJoules[source] -= joules;
    expected.internalEnergyJoules[recipient] += joules;
    compareMatter(result, expected);
}

void enterPlay(EvolutionStore& store) {
    const auto boundary = store.read();
    const auto& [matter, time, continuation] = *boundary;
    const auto day = clock::enterDayTime(time).value();
    store.replace({matter, day, continuation});
    const auto current = store.read();
    auto expected = time;
    expected.mode = clock::TimeMode::DayTime;
    require(current->matter == matter && current->time == expected && current->continuation == continuation,
            "S08 mode switch changed the inventory, continuation or exact instant");
    const auto rebuilt = world::rebuildIndex(current->matter, current->matter->layout);
    if (!rebuilt) {
        throw std::runtime_error(rebuilt.error());
    }
    const auto location = world::volumeCentroid(matter->fields->extents.at(1));
    const auto query = world::readPosition(*rebuilt, location);
    require(query && query->fields == matter->fields && query->material && query->material->point == 1 &&
                store.read() == current,
            "S08 Day Time lookup lost the committed recipient after rebuilding the index");
}

void comparePublished(const EvolutionStore::View& first, const EvolutionStore::View& second) {
    require(first->time == second->time && first->continuation == second->continuation &&
                first->matter->entries == second->matter->entries,
            "S08 replay changed time, continuation or the spatial index");
    compareMatter(*first->matter->fields, *second->matter->fields);
}

void compareThermodynamics(const world::MaterialFields& first, const world::MaterialFields& second) {
    const auto recover = [](const auto& fields) {
        auto result = simulation::hydrostatic::recoverMaterialStates(fields);
        if (!result) {
            throw std::runtime_error(result.error().materialError.reason);
        }
        return std::move(*result);
    };
    const auto reference = recover(first);
    const auto replay = recover(second);
    const auto sameComponent = [](const auto& left, const auto& right) {
        return left.component == right.component && left.solidMassKilograms == right.solidMassKilograms &&
               left.liquidMassKilograms == right.liquidMassKilograms &&
               left.solidVolumeCubicMeters == right.solidVolumeCubicMeters &&
               left.liquidVolumeCubicMeters == right.liquidVolumeCubicMeters &&
               left.specificInternalEnergyJoulesPerKilogram == right.specificInternalEnergyJoulesPerKilogram;
    };
    require(reference.size() == first.extents.size() && replay.size() == reference.size(),
            "S08 replay lost material states");
    for (std::size_t point = 0; point < reference.size(); ++point) {
        const auto& left = reference[point];
        const auto& right = replay[point];
        require(left.purpose == right.purpose && left.pressurePascals == right.pressurePascals &&
                    left.temperatureKelvin == right.temperatureKelvin &&
                    left.densityKilogramsPerCubicMeter == right.densityKilogramsPerCubicMeter &&
                    left.volumeCubicMeters == right.volumeCubicMeters &&
                    left.internalEnergyJoules == right.internalEnergyJoules &&
                    left.specificEntropyJoulesPerKilogramKelvin == right.specificEntropyJoulesPerKilogramKelvin &&
                    std::ranges::equal(left.components, right.components, sameComponent),
                std::format("S08 replay changed S04 state at point {}", point));
    }
}

void compareGravity(const world::MatterView& first, const world::MatterView& second) {
    const auto recover = [](const auto& matter) {
        auto mechanics =
            simulation::gravity::assembleGravityField(matter->fields).and_then(simulation::gravity::gravityMechanics);
        if (!mechanics) {
            throw std::runtime_error(mechanics.error());
        }
        return std::move(*mechanics);
    };
    const auto reference = recover(first);
    const auto replay = recover(second);
    const auto sameVolume = [](const auto& left, const auto& right) {
        return left.centroidMeters == right.centroidMeters &&
               left.meanAccelerationMetersPerSecondSquared == right.meanAccelerationMetersPerSecondSquared &&
               left.forceNewtons == right.forceNewtons &&
               left.torqueAboutCentroidNewtonMeters == right.torqueAboutCentroidNewtonMeters &&
               left.selfEnergyJoules == right.selfEnergyJoules;
    };
    compare(replay.potentialEnergyJoules, reference.potentialEnergyJoules, "S08 replay gravity J");
    require(reference.field->massesKilograms == replay.field->massesKilograms &&
                std::ranges::equal(reference.volumes, replay.volumes, sameVolume),
            "S08 replay changed gravity at fixed geometry and masses");
}
} // namespace

void compareEvolution(EvolutionStore& first, EvolutionStore& second, WorkQueue& workers) {
    constexpr double pulseJoules = 0x1p80;
    const auto step = [&](auto prepare) {
        advance(first, workers, prepare(first.read()->time).value(), pulseJoules);
        advance(second, workers, prepare(second.read()->time).value(), pulseJoules);
        const auto reference = first.read();
        const auto replay = second.read();
        comparePublished(reference, replay);
        compareThermodynamics(*reference->matter->fields, *replay->matter->fields);
    };
    step(clock::prepareDeepTimeSample);
    const auto boundary = clock::deepTimeBoundary(1, 1).value();
    require(first.read()->time == boundary, "S08 missed the final Deep Time boundary");
    enterPlay(first);
    enterPlay(second);
    comparePublished(first.read(), second.read());
    const clock::ExactSeconds duration{1, 128};
    step([&](const auto& time) {
        return clock::prepareDayTimeSample(time, duration);
    });
    require(first.read()->time.elapsedSeconds == boundary.elapsedSeconds + duration,
            "S08 lost the first Day Time tick");
    compareGravity(first.read()->matter, second.read()->matter);
    std::printf("S08 replay | points 0 to 1, %.17g J per step, Deep Time 1/1 then Day Time +1/128 s\n", pulseJoules);
}
} // namespace derivean::engine::test::seededReplay
