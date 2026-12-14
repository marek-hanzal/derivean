#include "HeatTransfer.hpp"
#include "HeatGraph.hpp"
#include "calculation-acceptance/Expect.hpp"
#include "material-geometry/fn/VolumeGeometry.hpp"
#include "matter-query/fn/ReadMatter.hpp"
#include "matter-section/fn/ReadSection.hpp"
#include "matter/fn/MaterialTotals.hpp"
#include "thermodynamic-graph/fn/ReadThermodynamics.hpp"
#include <cstdio>

namespace derivean::engine::test::hydrostaticControl {
namespace {
using hydrostatic::Store;
using Pair = std::array<std::size_t, 2>;

// An exactly representable pulse and equal antipodal stocks let both endpoint changes be checked in joules.
constexpr double pulseJoules = 0x1p72;

Pair antipodes(const world::MatterView& matter) {
    const auto& extents = matter->fields->extents;
    for (std::size_t source = 0; source < extents.size(); ++source) {
        const auto center = world::volumeCentroid(extents[source]);
        if (center.coordinateY != 0) {
            continue;
        }
        const auto opposite = world::scaleVector(center, -1);
        const auto query = world::readPosition(matter, opposite).value();
        if (query.material && source != query.material->point &&
            world::volumeCentroid(extents.at(query.material->point)) == opposite) {
            return {source, query.material->point};
        }
    }
    throw std::runtime_error("no antipodal occupied centroids in the Y = 0 section");
}

void advance(Store& store, WorkQueue& queue, Pair pair, double joules) {
    const auto base = store.read();
    const auto& time = base->time;
    const auto prepared = time.mode == clock::TimeMode::DeepTime ? clock::prepareDeepTimeSample(time)
                                                                 : clock::prepareDayTimeSample(time, 1);
    require(prepared.has_value(), "cannot prepare heat control");
    const auto root = interval::rootInterval(base->matter->fields->revision);
    auto attempt = execution::beginSample<HeatGraph>(
        store, base, *prepared, HeatBindings{prepared->physical, pair[1], joules}, {{1, "", pair[0], root}});
    const auto status = execution::executeSample(attempt, queue);
    if (!status) {
        throw std::runtime_error(status.error().reason);
    }
    require(*status == execution::ExecutionStatus::committed && store.read() == attempt.published &&
                attempt.published->time == prepared->after &&
                attempt.published->matter->fields->revision == base->matter->fields->revision + 1 &&
                attempt.counts.evaluations == HeatGraph::plan.nodes.size() && attempt.counts.repetitions == 0,
            "unexpected clock, revision or extra work in heat transfer");
}

void checkInventory(const world::MaterialFields& initial, const world::MaterialFields& current, Pair pair) {
    require(initial.components == current.components && initial.componentOffsets == current.componentOffsets &&
                initial.momentumKilogramMetersPerSecond == current.momentumKilogramMetersPerSecond &&
                initial.extents.size() == current.extents.size(),
            "heat transfer changed matter or momentum");
    world::CompensatedSum before, after;
    for (std::size_t point = 0; point < initial.extents.size(); ++point) {
        require(initial.extents[point].cornersMeters == current.extents[point].cornersMeters, "heat moved a corner");
        const auto change = point == pair[0] ? -pulseJoules : point == pair[1] ? pulseJoules : 0.;
        compare(current.internalEnergyJoules[point] - initial.internalEnergyJoules[point], change, "point change J");
        world::accumulate(before, initial.internalEnergyJoules[point]);
        world::accumulate(after, current.internalEnergyJoules[point]);
    }
    compare(world::combined(after), world::combined(before), "total internal energy J");
}

std::array<double, 2> readTemperatures(const Store::View& current, Pair pair) {
    const auto& matter = current->matter;
    const auto& bounds = matter->layout.coverage;
    const auto span = world::subtractVectors(bounds.upperMeters, bounds.lowerMeters);
    const auto section =
        world::readSection(matter, {{bounds.lowerMeters.coordinateX, 0, bounds.lowerMeters.coordinateZ},
                                    {span.coordinateX, 0, 0},
                                    {0, 0, span.coordinateZ}})
            .value();
    const auto readings = readThermodynamics({{simulation::thermodynamics::ironLaw()}}, matter->fields).value();
    std::array<double, 2> temperatures{};
    for (std::size_t side = 0; side < pair.size(); ++side) {
        const auto point = pair[side];
        const auto patch = std::ranges::find(section.patches, point, &world::SectionPatch::point);
        const auto* state = stateAt(readings, section.fields, point);
        require(patch != section.patches.end() && patch->areaSquareMeters > 0 && state,
                "missing thermal section patch");
        compare(state->internalEnergyJoules, matter->fields->internalEnergyJoules.at(point), "section energy J");
        temperatures[side] = state->temperatureKelvin;
    }
    return temperatures;
}
} // namespace

void checkHeatTransfer(Store& store, WorkQueue& queue, const hydrostatic::Initialization& initial) {
    const auto& matter = initial.sample->matter;
    const auto pair = antipodes(matter);
    const auto temperature = initial.material.at(pair[0]).temperatureKelvin;
    compare(initial.material.at(pair[1]).temperatureKelvin, temperature, "initial antipodes K");
    advance(store, queue, pair, pulseJoules);
    const auto heated = store.read();
    const auto temperatures = readTemperatures(heated, pair);
    checkInventory(*matter->fields, *heated->matter->fields, pair);
    require(temperatures[0] < temperature && temperatures[1] > temperature,
            "heat did not cool the donor and warm the recipient");
    const auto persistent = [&] {
        const auto current = store.read();
        checkInventory(*matter->fields, *current->matter->fields, pair);
        require(readTemperatures(current, pair) == temperatures && store.read() == current,
                "lost temperature contrast or section changed sample");
    };
    advance(store, queue, pair, 0);
    persistent();
    const auto boundary = store.read();
    const auto day = clock::enterDayTime(boundary->time).value();
    store.replace({boundary->matter, day, boundary->continuation});
    require(store.read()->matter == boundary->matter && day.mode == clock::TimeMode::DayTime &&
                day.elapsedSeconds == boundary->time.elapsedSeconds,
            "Day Time entry moved matter or time");
    persistent();
    advance(store, queue, pair, 0);
    persistent();
    const auto distance = world::computeVectorLength(world::volumeCentroid(matter->fields->extents.at(pair[0])));
    std::printf(
        "S06 | points %zu and %zu at %.12g m, %.17g J transferred, %.12g K to %.12g / %.12g K through Day Time\n",
        pair[0], pair[1], distance, pulseJoules, temperature, temperatures[0], temperatures[1]);
}
} // namespace derivean::engine::test::hydrostaticControl
