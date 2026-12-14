#include "CheckThermodynamicGraph.hpp"
#include "ThermalCycle.hpp"
#include "calculation-acceptance/Expect.hpp"
#include "matter/fn/MaterialTotals.hpp"
#include "thermodynamic-graph/schema/ThermodynamicReading.hpp"
#include <chrono>
#include <cstdio>

namespace derivean::engine::test {
namespace cycle {
void checkFailures(const ThermalFrame& initial);
void checkTransfers(const ThermalFrame& initial);

namespace {
const material::ThermodynamicState& reading(const ThermalFrame& frame, std::size_t point) {
    const auto* state = frame.stateAt(frame.matter->fields, point);
    require(state && state->purpose == material::EvaluationPurpose::occupiedVolume, "missing occupied state");
    return *state;
}

void checkFrame(const ThermalFrame& frame, const ThermalFrame& initial, const ThermalFrame& replay, std::size_t stage) {
    const auto& fields = *frame.matter->fields;
    const auto& original = *initial.matter->fields;
    compareMatter(fields, *replay.matter->fields);
    require(fields.revision == stage + 1 && fields.extents.size() == 3 * pointsPerLayer &&
                fields.components == original.components && fields.componentOffsets == original.componentOffsets &&
                fields.momentumKilogramMetersPerSecond == original.momentumKilogramMetersPerSecond,
            "changed point inventory, momentum or revision");
    const auto gap = world::readPosition(frame.matter, {0.5, 0.5, 0.375}).value();
    const auto section = world::readSection(frame.matter, simulation::test::frontSection(1, 0.5)).value();
    const auto volume = world::readVolume(frame.matter, simulation::test::unitCube).value();
    require(!gap.material && gap.fields == section.fields && section.fields == volume.fields &&
                volume.fields == frame.matter->fields && !section.patches.empty(),
            "empty gap, section and volume must refer to the current fields");
    compare(volume.occupiedCubicMeters, 0.75, "occupied m^3", 1e-14);
    for (const auto& patch : section.patches) {
        require(frame.stateAt(section.fields, patch.point) == &reading(frame, patch.point), "section lost point");
    }
    const auto expectedVolume = world::readVolume(initial.matter, simulation::test::unitCube).value();
    constexpr double roundoff = 32 * std::numeric_limits<double>::epsilon();
    compare(volume.internalEnergyJoules, expectedVolume.internalEnergyJoules, "closed cube J",
            roundoff * std::abs(expectedVolume.internalEnergyJoules));
    for (std::size_t point = 0; point < fields.extents.size(); ++point) {
        const auto& state = reading(frame, point);
        const auto& other = reading(replay, point);
        const auto& phases = state.components.at(0);
        const auto properties = world::pointProperties(fields, point);
        const auto& extent = fields.extents[point];
        const auto query = world::readPosition(frame.matter, world::volumeCentroid(extent)).value();
        require(extent.cornersMeters == original.extents.at(point).cornersMeters && query.material &&
                    query.material->point == point && frame.stateAt(query.fields, point) == &state,
                "thermal evaluation moved matter or changed point ownership");
        compare(state.temperatureKelvin, other.temperatureKelvin, "replay K");
        compare(state.pressurePascals, other.pressurePascals, "replay Pa");
        compare(phases.liquidMassKilograms, other.components.at(0).liquidMassKilograms, "replay liquid kg");
        compare(state.densityKilogramsPerCubicMeter, properties.densityKilogramsPerCubicMeter, "point kg/m^3");
        compare(state.volumeCubicMeters, pointVolumeCubicMeters, "point m^3");
        compare(state.internalEnergyJoules, fields.internalEnergyJoules.at(point), "point J");
        compare(phases.solidMassKilograms + phases.liquidMassKilograms, properties.massKilograms, "phase kg",
                roundoff * properties.massKilograms);
        const bool melting =
            stage == 1 ? point >= firstHeatedPoint && point < firstCoverPoint : point < firstHeatedPoint;
        compare(phases.liquidMassKilograms / properties.massKilograms, melting ? requestedLiquidFraction : 0,
                "liquid kg/kg", 1e-7);
        if (melting) {
            compare(state.pressurePascals, meltingPressurePascals, "melting pressure Pa",
                    1e-7 * meltingPressurePascals);
        }
        const double change = point < firstHeatedPoint  ? -pulseJoules(initial)
                              : point < firstCoverPoint ? pulseJoules(initial)
                                                        : 0;
        compare(state.internalEnergyJoules, original.internalEnergyJoules[point] + (stage == 1 ? change : 0),
                "point pulse J", roundoff * (std::abs(original.internalEnergyJoules[point]) + std::abs(change)));
    }
}

void checkIdentity(const ThermalFrame& initial, const ThermalFrame& heated, const ThermalFrame& replay) {
    const auto& fields = initial.matter->fields;
    require(!initial.stateAt(heated.matter->fields, 0) && !heated.stateAt(fields, 0) &&
                !initial.stateAt(replay.matter->fields, 0) && !initial.stateAt({}, 0) &&
                !initial.stateAt(fields, fields->extents.size()) &&
                !stateAt(initial.readings, replay.matter->fields, 0) &&
                !stateAt(initial.readings, heated.matter->fields, 0),
            "stale or absent point supplied a thermodynamic result");
    const auto rebuilt = world::rebuildIndex(initial.matter, simulation::test::controlLayout).value();
    require(initial.stateAt(rebuilt->fields, 0) == &reading(initial, 0), "reindex invalidated unchanged point fields");
    const PointLaws laws{{material::ironLaw()}};
    require(!readThermodynamics(laws, {}), "missing world accepted");
    const auto missing = std::make_shared<const ThermodynamicReading>(fields, BeforeTransfer{});
    require(!stateAt(missing, fields, 0), "missing states supplied a temperature");
    const auto empty = world::assembleMaterialFields({}, fields->revision).value();
    const auto results = readThermodynamics(laws, empty);
    require(results && !stateAt(*results, empty, 0), "empty inventory reported a temperature");

    auto moving = std::make_shared<world::MaterialFields>(*fields);
    for (std::size_t point = 0; point < moving->extents.size(); ++point) {
        const auto mass = world::componentMassKilograms(world::pointComponents(*moving, point));
        moving->momentumKilogramMetersPerSecond[point] = {128 * mass, -32 * mass, 16 * mass};
    }
    const auto translated = readThermodynamics(laws, moving).value();
    for (std::size_t point = 0; point < moving->extents.size(); ++point) {
        const auto* state = stateAt(translated, moving, point);
        require(state && !stateAt(initial.readings, moving, point), "same revision number aliased a different world");
        compare(state->temperatureKelvin, reading(initial, point).temperatureKelvin, "bulk motion K");
        compare(state->pressurePascals, reading(initial, point).pressurePascals, "bulk motion Pa");
    }
}
} // namespace
} // namespace cycle

bool checkThermodynamicGraph() try {
    using namespace cycle;
    const auto start = std::chrono::steady_clock::now();
    const auto day = runThermalCycle();
    const std::chrono::duration<double, std::milli> elapsed = std::chrono::steady_clock::now() - start;
    const auto deep = runCycle(simulation::time::TimeMode::DeepTime, 1);
    for (std::size_t stage = 0; stage < day.size(); ++stage) {
        checkFrame(day[stage], day[0], deep[stage], stage);
        const auto& heated = reading(day[stage], firstHeatedPoint);
        const auto& phases = heated.components.front();
        std::printf("S04 revision %zu | source %.9g K, target %.9g K %.12g Pa %.9g kg/m^3 %.12g J, "
                    "liquid %.9g kg %.9g m^3, cover %.9g K\n",
                    stage + 1, reading(day[stage], 0).temperatureKelvin, heated.temperatureKelvin,
                    heated.pressurePascals, heated.densityKilogramsPerCubicMeter, heated.internalEnergyJoules,
                    phases.liquidMassKilograms, phases.liquidVolumeCubicMeters,
                    reading(day[stage], firstCoverPoint).temperatureKelvin);
    }
    require(reading(day[1], firstHeatedPoint).temperatureKelvin > reading(day[0], firstHeatedPoint).temperatureKelvin &&
                reading(day[1], firstHeatedPoint).temperatureKelvin >
                    reading(day[2], firstHeatedPoint).temperatureKelvin,
            "missing thermal response");
    checkIdentity(day[0], day[1], deep[0]);
    checkFailures(day[0]);
    checkTransfers(day[0]);
    std::printf("S04 | %.12g J per pulse across six pairs, Day Time %.3f ms, Deep Time replay and rollback PASS\n",
                pointsPerLayer * pulseJoules(day[0]), elapsed.count());
    return true;
} catch (const std::exception& failure) {
    std::fprintf(stderr, "S04 thermal graph failed: %s\n", failure.what());
    return false;
}
} // namespace derivean::engine::test
