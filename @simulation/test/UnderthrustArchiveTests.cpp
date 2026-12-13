#include "SimulationTestSupport.hpp"
#include "planet-checkpoint/fn/RecoverFlow.hpp"
#include "planet/constant/PlanetConstants.hpp"
#include "world-archive/fn/Encoding.hpp"
#include "world-archive/fn/InventoryCheckpoint.hpp"
#include "world-archive/service/CheckpointFile.hpp"
#include "world-grid/fn/WorldGrid.hpp"

#include <algorithm>
#include <chrono>
#include <filesystem>
#include <string_view>

namespace derivean::simulation::test {
namespace {

using namespace world;
constexpr QuantityCount hostMass = (UnsignedCount{1} << 120u) + 17;
constexpr QuantityCount subsetMass = (UnsignedCount{1} << 96u) + 1;

MaterialInventory makeHosts() {
    const auto grid = buildWorldGrid(3, planet::referenceRadiiMeters, planet::planetReferenceRadiusMeters);
    auto inventory =
        makeInventory(grid, {{{"silicate", 1}, "silicate mixture"}}, {{{{"silicate", 1.}}}}, {"start"}).value();
    inventory.surfaceDisplacementsMeters.resize(grid->totalCellCount);
    inventory.basalDisplacementsMeters.resize(grid->totalCellCount);
    for (const auto cell : {3u, 4u, 5u}) {
        const auto address = columnAddress(*grid, grid->transitionIntervals + 3, cell);
        const MaterialContribution stock{{"silicate", 1}, {{hostMass, hostMass, {}}, 0, 0, address}};
        if (!assignMaterial(inventory, address, std::array{stock})) {
            throw std::runtime_error("Cannot assemble underthrust archive fixture");
        }
    }
    // Both hosts share the middle donor. A binary64 projection loses the low count.
    inventory.underthrusts = {{3, 1, 4, subsetMass, grid->cellAreasSquareMeters[3] / 1024., 1.e15},
                              {5, 0, 4, subsetMass + 1, grid->cellAreasSquareMeters[5] / 1024., 2.e15}};
    return inventory;
}

bool rejects(std::string_view message, auto operation) {
    try {
        operation();
    } catch (const std::runtime_error& error) {
        return std::string_view(error.what()).contains(message);
    }
    return false;
}

void checkEncoding(int& failures, const MaterialInventory& inventory) {
    const auto& grid = *inventory.grid;
    const auto& records = inventory.underthrusts;
    archive::Encoder packed;
    archive::underthrustFields(packed, grid, records);
    archive::Encoder expected;
    expected(std::size_t{2});
    for (const auto& record : records) {
        expected(record.hostCellIndex, record.hostSide, record.sourceCellIndex, record.massCounts,
                 record.footprintSquareMeters, record.normalForceNewtons);
    }
    requireSimulationCondition(failures, packed.bytes == expected.bytes && packed.bytes.size() == 8 + 2 * 44,
                               "Two underthrusts have a count and two packed records without native padding");
    std::vector<Underthrust> restored;
    const auto unpack = [&](const auto& bytes) {
        archive::Decoder decoder{bytes};
        archive::underthrustFields(decoder, grid, restored);
        decoder.finish();
    };
    unpack(packed.bytes);
    requireSimulationCondition(failures, restored == records, "Opening geometry, force and all 128 mass bits survive");
    packed.bytes.pop_back();
    requireSimulationCondition(failures,
                               rejects("Incomplete checkpoint underthrusts",
                                       [&] {
                                           unpack(packed.bytes);
                                       }),
                               "Reject a missing byte of the last force");
    archive::Encoder oversized;
    oversized(std::size_t{4} * grid.totalCellCount + 1);
    requireSimulationCondition(failures,
                               rejects("Too many checkpoint underthrusts",
                                       [&] {
                                           unpack(oversized.bytes);
                                       }),
                               "Reject more records than lateral sides before allocation");
}

// Replace the metadata tail, preserving every plane and recomputing section checksums.
void replaceRecords(const std::filesystem::path& path, const std::vector<Underthrust>& records) {
    archive::CheckpointFile source(path);
    archive::PendingFile output(path);
    std::uint64_t position{};
    auto metadata = source.read(position);
    archive::Encoder tail;
    tail(records, std::size_t{0});
    auto destination = std::span(metadata).last(tail.bytes.size());
    std::ranges::copy(tail.bytes, destination.begin());
    output.append(metadata);
    while (!source.atEnd(position)) {
        output.append(source.read(position));
    }
    static_cast<void>(output.seal());
    output.publish();
}

void checkStorage(int& failures, const MaterialInventory& inventory, const std::filesystem::path& path) {
    const auto& records = inventory.underthrusts;
    const auto saved = saveInventory(path, inventory);
    const auto loaded = loadInventory(path, inventory.definitions, 1).first;
    const auto& grid = *loaded.grid;
    const auto host = columnAddress(grid, grid.transitionIntervals + 3, 3);
    const auto view = materialAt(loaded, host);
    requireSimulationCondition(failures,
                               loaded.underthrusts == records && saved->underthrusts == records &&
                                   view.portions.size() == 1 && view.portions.front().balance.mass == hostMass,
                               "Cold and rebound metadata preserve the subsets without creating extra stock");

    planet::SilicateColumnState columns;
    columns.massCounts.resize(4 * grid.totalCellCount, hostMass);
    columns.heightMeters = loaded.surfaceDisplacementsMeters;
    columns.basalDisplacementsMeters = loaded.basalDisplacementsMeters;
    requireSimulationCondition(failures, planet::validOpeningUnderthrusts(loaded, columns, records),
                               "Opening geometry fits both unchanged hosts");
    columns.massCounts[3 * grid.totalCellCount + 3] = subsetMass - 1;
    requireSimulationCondition(failures,
                               !planet::validOpeningUnderthrusts(loaded, columns, records) &&
                                   materialAt(loaded, host).portions.front().balance.mass == hostMass,
                               "Reject a subset exceeding the opening stock without changing the saved host");

    auto invalid = inventory;
    const auto rejectsSave = [&] {
        saveInventory(path, invalid);
    };
    std::ranges::reverse(invalid.underthrusts);
    requireSimulationCondition(failures, rejects("Invalid checkpoint underthrusts", rejectsSave),
                               "Reject reversed hosts instead of reordering checkpoint history");
    invalid.underthrusts.front() = invalid.underthrusts.back();
    requireSimulationCondition(failures,
                               rejects("Invalid checkpoint underthrusts", rejectsSave) &&
                                   loadInventory(path, inventory.definitions, 1).first.underthrusts == records,
                               "Duplicate host sides cannot replace a published checkpoint");
    invalid.underthrusts = records;
    invalid.underthrusts.front().massCounts = hostMass + 1;
    replaceRecords(path, invalid.underthrusts);
    requireSimulationCondition(failures,
                               rejects("Invalid checkpoint underthrusts",
                                       [&] {
                                           static_cast<void>(loadInventory(path, inventory.definitions, 1));
                                       }),
                               "Reject a checksummed subset larger than its actual stored host");
}

} // namespace

int runUnderthrustArchiveTests() {
    int failures = 0;
    const auto inventory = makeHosts();
    checkEncoding(failures, inventory);
    const auto stamp = std::chrono::steady_clock::now().time_since_epoch().count();
    const auto directory = std::filesystem::current_path().filename() == "@simulation" ? "../.out" : ".out";
    const auto path = std::filesystem::path(directory) / ("underthrust-" + std::to_string(stamp) + ".world");
    checkStorage(failures, inventory, path);
    std::filesystem::remove(path);
    return failures;
}

} // namespace derivean::simulation::test
