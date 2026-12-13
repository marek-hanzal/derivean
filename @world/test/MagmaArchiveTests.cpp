#include "MagmaValidationChecks.hpp"
#include "world-archive/fn/Encoding.hpp"
#include "world-archive/fn/InventoryCheckpoint.hpp"
#include "world-archive/fn/MagmaFields.hpp"
#include "world-archive/service/CheckpointFile.hpp"
#include "world-grid/fn/WorldGrid.hpp"
#include "world-magma/fn/ValidateMagma.hpp"
#include "world-material/fn/Inventory.hpp"
#include "world-volume/fn/Volume.hpp"

#include <chrono>
#include <filesystem>
#include <limits>
#include <string_view>

namespace derivean::simulation::test {
namespace {

using namespace world;
constexpr QuantityCount mass = (UnsignedCount{1} << 119u) + 1;
constexpr QuantityCount energy = (UnsignedCount{1} << 121u) + 7;

MaterialInventory makeInventoryWithMagma() {
    const auto grid = buildWorldGrid(2, std::array{100., 400., 600., 800., 1000., 1400.}, 1000.);
    auto inventory = makeInventory(grid, {{{"rock", 1}, "silicate"}}, {{{{"silicate", 1.}}}}, {"start"}).value();
    auto& magma = inventory.magma;
    magma.byCell.resize(grid->totalCellCount);
    for (auto cell : {1u, 5u}) {
        const auto address = columnAddress(*grid, grid->transitionIntervals + 3, cell);
        const MaterialContribution stock{{"rock", 1}, {{mass, energy, {}}, 0, 0, address}};
        if (!assignMaterial(inventory, address, std::array{stock})) {
            throw std::runtime_error("Cannot assemble magma host");
        }
        magma.byCell[cell] = {{mass + 9, energy + 19}, {mass, energy}};
    }
    magma.outlets = {{1, 4, grid->cellDirections[1], -3.25, .75, {mass - 3, energy - 5}},
                     {5, 6, grid->cellDirections[5], 8., 1., {13, 17}},
                     {1, 4, grid->cellDirections[1], -2.5, .25, {3, 5}}};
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

void checkOpening(int& failures, const MagmaInventory& magma) {
    archive::Encoder packed;
    archive::magmaFields(packed, magma);
    archive::Encoder expected;
    expected(magma.byCell.size());
    for (const auto& budget : magma.byCell) {
        expected(budget.extracted.mass, budget.extracted.internalEnergy, budget.delivered.mass,
                 budget.delivered.internalEnergy);
    }
    expected(magma.outlets.size());
    for (const auto& outlet : magma.outlets) {
        expected(outlet.cellIndex, outlet.markerIndex, outlet.direction.coordinateX, outlet.direction.coordinateY,
                 outlet.direction.coordinateZ, outlet.heightMeters, outlet.widthMeters, outlet.liquid.mass,
                 outlet.liquid.internalEnergy);
    }
    requireSimulationCondition(failures,
                               packed.bytes == expected.bytes &&
                                   packed.bytes.size() == 16 + 64 * magma.byCell.size() + 80 * magma.outlets.size(),
                               "Two counts, four exact quantities per cell and packed batches without padding");
    MagmaInventory restored;
    const auto unpack = [&](const auto& bytes) {
        archive::Decoder decoder{bytes};
        archive::magmaFields(decoder, restored);
        decoder.finish();
    };
    unpack(packed.bytes);
    requireSimulationCondition(failures, restored == magma, "Opening accounts retain the low bits and batch order");
    archive::Encoder empty;
    const MagmaInventory initial;
    archive::magmaFields(empty, initial);
    unpack(empty.bytes);
    requireSimulationCondition(failures, restored == initial, "Empty opening clears both vectors on reuse");
    const auto reject = [&](std::string_view message, const char* description) {
        requireSimulationCondition(failures,
                                   rejects(message,
                                           [&] {
                                               unpack(packed.bytes);
                                           }),
                                   description);
        packed.bytes.clear();
    };
    packed.bytes.pop_back();
    reject("Incomplete checkpoint magma outlets", "A truncated final outlet cannot be decoded");
    packed(std::size_t{1}, QuantityCount{}, QuantityCount{}, QuantityCount{}, QuantityCount{},
           std::numeric_limits<std::size_t>::max());
    reject("Incomplete checkpoint magma outlets", "Check the encoded outlet count against bytes before allocation");
    packed(std::size_t{1});
    reject("Incomplete checkpoint magma accounts", "Check the encoded account count against bytes before allocation");
    packed(std::size_t{1} + planetSurfaceCellCount);
    reject("Too many checkpoint magma accounts", "No supported grid can have this many sources");
    packed(std::size_t{0}, std::size_t{1});
    reject("Missing checkpoint magma accounts", "An empty opening has no batches");
}

// Rewrite a valid section and its damage check so the reader must verify the
// layout revision or the aggregate claim against the actual stored plane.
void changeCheckpoint(const std::filesystem::path& path, bool oldLayout) {
    archive::PendingFile output(path);
    archive::CheckpointFile source(path);
    std::uint64_t position{};
    auto metadata = source.read(position);
    if (oldLayout) {
        archive::Decoder reader{metadata};
        std::string signature;
        reader(signature);
        archive::Encoder header;
        header(signature, std::uint32_t{8});
        std::ranges::copy(header.bytes, metadata.begin());
    }
    output.append(metadata);
    if (!oldLayout) {
        const auto bytes = source.read(position);
        archive::Decoder plane{bytes};
        std::pair<std::uint32_t, std::uint32_t> key;
        MaterialBlock block;
        plane(key, block);
        plane.finish();
        --block.portions.at(0).balance.internalEnergy;
        archive::Encoder changed;
        changed(key, block);
        output.append(changed.bytes);
    }
    while (!source.atEnd(position)) {
        output.append(source.read(position));
    }
    static_cast<void>(output.seal());
    output.publish();
}

} // namespace

int runMagmaValidationTests() {
    int failures = 0;
    const auto inventory = makeInventoryWithMagma();
    checkpoint::checkMagmaAccounts(failures, inventory);
    checkOpening(failures, inventory.magma);
    checkpoint::checkMagmaStocks(failures, inventory);
    return failures;
}

int runMagmaArchiveTests() {
    int failures = 0;
    const auto inventory = makeInventoryWithMagma();
    const auto stamp = std::chrono::steady_clock::now().time_since_epoch().count();
    const auto directory = std::filesystem::current_path().filename() == "@simulation" ? "../.out" : ".out";
    const auto path = std::filesystem::path(directory) / ("magma-" + std::to_string(stamp) + ".world");
    const std::vector<std::byte> continuation{std::byte{23}, std::byte{91}};
    const auto saved = saveInventory(path, inventory, continuation, 1);
    const auto load = [&] {
        return loadInventory(path, inventory.definitions, 1);
    };
    const auto [loaded, bytes] = load();
    requireSimulationCondition(
        failures, loaded.magma == inventory.magma && saved->magma == inventory.magma && bytes == continuation,
        "Cold and rebound snapshots preserve the cumulative budgets and three ordered outlets");
    evictStoredBlocks(loaded);
    const auto& grid = *loaded.grid;
    const auto host = columnAddress(grid, grid.transitionIntervals + 3, 1);
    const auto contents = materialAt(loaded, host);
    requireSimulationCondition(failures,
                               validMagma(loaded) && contents.portions.size() == 1 &&
                                   contents.portions.front().balance == MaterialBalance{mass, energy},
                               "Restoring deliveries after eviction adds neither mass nor energy to the stock");
    auto invalid = loaded;
    --writableBlock(invalid, host).portions.front().balance.mass;
    requireSimulationCondition(failures,
                               rejects("Invalid checkpoint magma",
                                       [&] {
                                           saveInventory(path, invalid);
                                       }) &&
                                   load().first.magma == inventory.magma,
                               "A combined overdraft cannot replace the last valid checkpoint");
    changeCheckpoint(path, false);
    requireSimulationCondition(failures, rejects("Invalid checkpoint magma", load),
                               "Reject a checksummed host short by one energy count after loading its plane");
    saveInventory(path, inventory);
    changeCheckpoint(path, true);
    requireSimulationCondition(failures, rejects("Unsupported world checkpoint", load),
                               "Reject layout 8 before reading magma fields");
    std::filesystem::remove(path);
    return failures;
}

} // namespace derivean::simulation::test
