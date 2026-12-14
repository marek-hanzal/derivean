#include "EventPersistence.hpp"
#include "RestartFiles.hpp"
#include "planet-archive/fn/PlanetArchive.hpp"
#include <cmath>
#include <iomanip>
#include <limits>
#include <locale>
#include <sstream>
#include <stdexcept>
#include <vector>

namespace derivean::engine::test::planetRestart {
namespace {
planetArchive::GraphSchema schema(EventGraph graph) {
    return graph == EventGraph::fixedStep ? planetArchive::GraphSchema{0x4649584544535445, 1}
                                          : planetArchive::GraphSchema{0x52455455524e4a4f, 1};
}

// Each control owns its state schema. The production envelope owns the clock, ordered S01, graph identity and checksum.
std::vector<std::byte> encodeContinuation(const EventContinuation& continuation) {
    const auto& [origin, pulse, received, pending, independentIntegral, alert] = continuation;
    std::ostringstream stream;
    stream.imbue(std::locale::classic());
    stream << origin << ' ' << std::setprecision(std::numeric_limits<double>::max_digits10) << pulse << ' ' << received
           << ' ' << pending << ' ' << independentIntegral << ' ' << alert;
    require(stream.good(), "cannot encode control continuation");
    const auto text = std::move(stream).str();
    const auto bytes = std::as_bytes(std::span{text});
    return {bytes.begin(), bytes.end()};
}

EventContinuation decodeContinuation(std::span<const std::byte> bytes) {
    require(!bytes.empty(), "missing required control continuation");
    std::istringstream stream{std::string{reinterpret_cast<const char*>(bytes.data()), bytes.size()}};
    stream.imbue(std::locale::classic());
    EventContinuation continuation;
    auto& [origin, pulse, received, pending, independentIntegral, alert] = continuation;
    std::string originText;
    require(static_cast<bool>(stream >> originText >> pulse >> received >> pending >> independentIntegral >> alert) &&
                stream.peek() == std::char_traits<char>::eof(),
            "control continuation does not match its graph schema");
    origin = simulation::time::ExactSeconds{originText};
    const auto validAmount = [](double amount) {
        return std::isfinite(amount) && amount >= 0;
    };
    require(origin >= 0 &&
                std::ranges::all_of(std::array{pulse, received, pending, independentIntegral, alert}, validAmount),
            "invalid physical inputs in control continuation");
    return continuation;
}

std::vector<std::size_t> eventLayersByPoint(const world::MaterialFields& matter) {
    std::vector<std::size_t> layers;
    layers.reserve(matter.extents.size());
    for (const auto& extent : matter.extents) {
        const auto upperMeters = world::volumeBounds(extent).upperMeters.coordinateZ;
        layers.push_back(upperMeters <= eventLayers.front().upperMeters.coordinateZ ? 0 : 1);
    }
    return layers;
}
} // namespace

void saveEvent(const std::filesystem::path& path, EventGraph graph, const samples::EventStore::Sample& sample) {
    const planetArchive::Archive archive{{1, 42, 1, 0},
                                         sample.matter->fields,
                                         sample.time,
                                         eventLayersByPoint(*sample.matter->fields),
                                         encodeContinuation(sample.continuation)};
    writeSave(path, planetChecks::checked(planetArchive::encodeArchive(archive, schema(graph))));
}

samples::EventStore::Sample restoreEvent(const std::filesystem::path& path, EventGraph graph) {
    const auto bytes = readSave(path);
    require(!planetArchive::decodeArchive(bytes), "production accepted the test-only graph schema");
    auto archive = planetChecks::checked(planetArchive::decodeArchive(bytes, schema(graph)));
    require(archive.layerByPoint == eventLayersByPoint(*archive.matter), "control layer identity changed");
    const auto pendingIndex = std::make_shared<const world::MatterSnapshot>(
        world::MatterSnapshot{archive.matter, simulation::test::controlLayout, {}});
    return {planetChecks::checked(world::rebuildIndex(pendingIndex, simulation::test::controlLayout)),
            std::move(archive.time), decodeContinuation(archive.continuation)};
}
} // namespace derivean::engine::test::planetRestart
