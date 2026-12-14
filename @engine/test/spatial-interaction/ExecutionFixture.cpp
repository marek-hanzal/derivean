#include "ExecutionFixture.hpp"

#include "matter/schema/MaterialPointInput.hpp"
#include "planet-archive/fn/PlanetArchive.hpp"
#include "planet-restoration/fn/RestoreInventory.hpp"
#include "sample-time/fn/SampleTimeOperations.hpp"
#include "spatial-index/fn/SpatialIndex.hpp"

namespace derivean::engine::test::interaction::executionControl {
namespace {
namespace clock = simulation::time;
constexpr planetArchive::GraphSchema controlGraph{0x534F434950525850, 1};
constexpr planetArchive::Metadata origin{11, 42, 1, 0, 0};
constexpr world::SpatialLayout layout{{{-2, -2, -2}, {4, 4, 4}}, 1, 100};
} // namespace

simulation::transfer::RefinementFlux energyFlux(const simulation::InteractionNeighborhood& neighborhood,
                                                std::uint32_t neighbor, const simulation::interval::Interval& frame,
                                                double rateJoulesPerSquareMeterSecond) {
    return {.firstPoint = neighborhood.query.owner,
            .secondPoint = neighbor,
            .firstInterval = frame,
            .secondInterval = frame,
            .components = {},
            .internalEnergyJoulesPerSquareMeterSecond = rateJoulesPerSquareMeterSecond,
            .contact = simulation::transfer::RefinementContactSelection{neighborhood.matter,
                                                                        neighborhood.query.supportMeters}};
}

Store::Sample initialSample(clock::TimeMode mode) {
    using Position = world::Vector3Double;
    const std::array pieces{
        world::MaterialPointInput{
            {{Position{0, 0, 0}, Position{2, 0, 0}, Position{0, 1, 0}, Position{0, 0, 1}}}, {{1, 4}}, 100, {}},
        world::MaterialPointInput{
            {{Position{0, 0, 0}, Position{0, 1, 0}, Position{2, 0, 0}, Position{0, 0, -1}}}, {{1, 4}}, 120, {}},
    };
    constexpr unsigned deepSteps = 16;
    auto time = checked(clock::deepTimeBoundary(mode == clock::TimeMode::DeepTime ? 14 : deepSteps, deepSteps),
                        "construct control clock");
    if (mode == clock::TimeMode::DayTime) {
        time = checked(clock::enterDayTime(time), "enter control Day Time");
    }
    return {checked(world::makeMatterView(pieces, 5, layout), "construct the touching pair"),
            std::move(time),
            {std::byte{1}, std::byte{9}}};
}

std::vector<std::byte> archiveSample(const Store::Sample& sample) {
    return checked(planetArchive::encodeArchive(
                       {origin, sample.matter->fields, sample.time, {0, 1}, sample.continuation}, controlGraph),
                   "encode v2 execution control");
}

Store::Sample restoreSample(std::span<const std::byte> bytes) {
    auto archive = checked(planetArchive::decodeArchive(bytes, controlGraph), "decode v2 execution control");
    require(archive.metadata == origin && archive.layerByPoint == std::vector<std::size_t>{0, 1},
            "archive changed the control origin or layer assignment");
    return {checked(planetRestoration::restoreInventory(*archive.matter, layout), "rebuild the current matter index"),
            std::move(archive.time), std::move(archive.continuation)};
}
} // namespace derivean::engine::test::interaction::executionControl
