#include "MagmaValidationChecks.hpp"
#include "world-archive/fn/Encoding.hpp"
#include "world-archive/fn/InventoryCheckpoint.hpp"
#include "world-archive/fn/MagmaFields.hpp"
#include "world-archive/service/CheckpointFile.hpp"
#include "world-grid/fn/WorldGrid.hpp"
#include "world-magma/fn/ValidateMagma.hpp"
#include "world-material/fn/Inventory.hpp"
#include "world-volume/fn/Volume.hpp"

#include <algorithm>
#include <array>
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
    // Cell 5 retains just 13 mass and 17 energy counts at the outlet.
    magma.assimilated = {2, 3};
    magma.lava.push_back({.markerIndex = 6,
                          .pulses = 2,
                          .delivered = {mass - 15, energy - 20},
                          .emittedEnergy = 7,
                          .conductedEnergy = 9,
                          .floorMass = mass - 28,
                          .roofMass = 5,
                          .gapVolumeCubicMeters = 2.75,
                          .stationMass = {8}});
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
    const auto outletEnd = expected.bytes.size();
    expected(std::size_t{1}, std::uint32_t{6}, std::uint64_t{2}, mass - 15, energy - 20, QuantityCount{7},
             QuantityCount{9}, mass - 28, QuantityCount{5}, 2.75, std::array<std::uint8_t, 10>{1}, QuantityCount{8},
             QuantityCount{2}, QuantityCount{3});
    const auto expectedBytes = 56 + 64 * magma.byCell.size() + 80 * magma.outlets.size() + 142;
    requireSimulationCondition(failures, packed.bytes == expected.bytes && packed.bytes.size() == expectedBytes,
                               "Three counts, packed budgets, outlets and a deposit with one occupied station");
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
    requireSimulationCondition(failures, restored == initial,
                               "Empty opening clears all three vectors and assimilation on reuse");
    const auto reject = [&](std::string_view message, const char* description) {
        requireSimulationCondition(failures,
                                   rejects(message,
                                           [&] {
                                               unpack(packed.bytes);
                                           }),
                                   description);
        packed.bytes.clear();
    };
    packed.bytes.resize(outletEnd - 1);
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

enum class Damage { OldLayout, MissingHeat, ShortHost };

// Recompute the section checksum so only the layout, global accounting or host check can reject the change.
void changeCheckpoint(const std::filesystem::path& path, Damage damage) {
    archive::PendingFile output(path);
    archive::CheckpointFile source(path);
    std::uint64_t position{};
    auto metadata = source.read(position);
    if (damage == Damage::OldLayout) {
        archive::Decoder reader{metadata};
        std::string signature;
        reader(signature);
        archive::Encoder header;
        header(signature, std::uint32_t{9});
        std::ranges::copy(header.bytes, metadata.begin());
    } else if (damage == Damage::MissingHeat) {
        const auto inventory = makeInventoryWithMagma();
        archive::Encoder original;
        archive::magmaFields(original, inventory.magma);
        const auto location = std::ranges::search(metadata, original.bytes);
        if (location.empty()) {
            throw std::runtime_error("Missing magma in archived inventory");
        }
        // The last signed word is the assimilated energy. Reduce three counts to two.
        location[location.size() - sizeof(QuantityCount)] ^= std::byte{1};
    }
    output.append(metadata);
    if (damage == Damage::ShortHost) {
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
        "Cold and rebound snapshots preserve budgets, ordered outlets and the frozen deposit");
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
    changeCheckpoint(path, Damage::ShortHost);
    requireSimulationCondition(failures, rejects("Invalid checkpoint magma", load),
                               "Reject a checksummed host short by one energy count after loading its plane");
    saveInventory(path, inventory);
    changeCheckpoint(path, Damage::MissingHeat);
    requireSimulationCondition(failures, rejects("Invalid checkpoint magma", load),
                               "A fresh checksum cannot hide one missing count of assimilated energy");
    saveInventory(path, inventory);
    changeCheckpoint(path, Damage::OldLayout);
    requireSimulationCondition(failures, rejects("Unsupported world checkpoint", load),
                               "Reject layout 9 before reading lava fields");
    std::filesystem::remove(path);
    return failures;
}

} // namespace derivean::simulation::test
