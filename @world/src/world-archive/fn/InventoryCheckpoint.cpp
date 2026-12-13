#include "world-archive/fn/InventoryCheckpoint.hpp"
#include "world-archive/fn/Encoding.hpp"
#include "world-archive/fn/ValidateInventory.hpp"
#include "world-archive/service/BlockStore.hpp"
#include "world-balance/constant/Resolution.hpp"
#include "world-grid/fn/WorldGrid.hpp"
#include "world-material/fn/Inventory.hpp"
#include "world-volume/fn/Coordinates.hpp"
#include <algorithm>
#include <numeric>

namespace derivean::world {
namespace {
using namespace archive;

// Layout, accounting and spatial reconstruction are independently versioned.
constexpr std::array<std::uint32_t, 7> format{
    10, 2, 6, massFractionBits, internalEnergyFractionBits, momentumFractionBits, maximumRefinements};
constexpr std::string_view signature = "DeRivean world";

std::vector<std::size_t> resolveCatalog(const MaterialInventory& inventory,
                                        std::span<const MaterialDefinition> catalog) {
    std::vector<std::size_t> mapping;
    for (const auto& saved : inventory.definitions) {
        const auto match = std::ranges::find(catalog, saved.identity, &MaterialDefinition::identity);
        if (match == catalog.end() || match->structure != saved.structure) {
            throw std::runtime_error("Missing or incompatible material " + saved.identity.name + " v" +
                                     std::to_string(saved.identity.version));
        }
        mapping.push_back(static_cast<std::size_t>(match - catalog.begin()));
    }
    return mapping;
}

template <class Visit> void eachPlane(const WorldGrid& grid, Visit visit) {
    for (std::uint32_t block = 0; block <= centerBlock; ++block) {
        for (std::uint32_t plane = 0; plane < intervalCount(grid, block, 2); ++plane) {
            visit(BlockKey{block, plane});
        }
    }
}
} // namespace

std::shared_ptr<const MaterialInventory> saveInventory(const std::filesystem::path& path,
                                                       const MaterialInventory& inventory,
                                                       std::span<const std::byte> continuation, std::size_t capacity) {
    require(capacity > 0, "A checkpoint cache requires at least one block");
    require(inventory.grid != nullptr, "Missing checkpoint grid");
    auto owners = recordOwners(inventory);
    const auto& grid = *inventory.grid;
    Encoder encoder;
    encoder(std::string(signature), format, grid.panelWidth, grid.planetRadiusMeters, grid.sphericalRadiiMeters);
    inventoryMetadata(encoder, inventory);
    encoder(continuation.size());
    encoder.bytes.insert(encoder.bytes.end(), continuation.begin(), continuation.end());
    PendingFile output(path);
    output.append(encoder.bytes);
    std::map<BlockKey, std::uint64_t> positions;
    eachPlane(grid, [&](BlockKey key) {
        const auto block = readBlock(inventory, key.first, key.second);
        if (!block) {
            return;
        }
        validateBlock(inventory, *block, owners);
        encoder.bytes.clear();
        encoder(key, *block);
        positions.emplace(key, output.position());
        output.append(encoder.bytes);
    });
    validateMetadata(inventory, owners);
    encoder.bytes.clear();
    encoder(BlockKey{centerBlock + 1, 0});
    output.append(encoder.bytes);
    // Pin exactly the file just written before replacing its name. Rebinding releases dirty planes
    // without replacing the shared grid or advancing the physical snapshot.
    auto stored = std::make_shared<MaterialInventory>(inventory);
    stored->blocks = {};
    std::vector<std::size_t> mapping(inventory.definitions.size());
    std::iota(mapping.begin(), mapping.end(), 0);
    stored->backing =
        std::make_shared<BlockStore>(CheckpointFile(output.seal()), std::move(positions), std::move(mapping), capacity);
    output.publish();
    return stored;
}

std::pair<MaterialInventory, std::vector<std::byte>> loadInventory(const std::filesystem::path& path,
                                                                   std::span<const MaterialDefinition> catalog,
                                                                   std::size_t capacity) {
    require(capacity > 0, "A checkpoint cache requires at least one block");
    CheckpointFile file(path);
    std::uint64_t position{};
    const auto metadata = file.read(position);
    Decoder decoder{metadata};
    std::string identifier;
    std::array<std::uint32_t, format.size()> version{};
    decoder(identifier, version);
    require(identifier == signature && version == format, "Unsupported world checkpoint or numerical format");
    MaterialInventory inventory;
    std::uint32_t width{};
    double radius{};
    std::vector<double> radii;
    decoder(width, radius, radii);
    inventory.grid = buildWorldGrid(width, radii, radius);
    require(inventory.grid != nullptr, "Invalid checkpoint grid");
    inventoryMetadata(decoder, inventory);
    const auto size = decoder.count();
    require(size == decoder.remaining.size(), "Invalid continuation size");
    std::vector<std::byte> continuation(decoder.remaining.begin(), decoder.remaining.end());
    auto owners = recordOwners(inventory);
    require(makeInventory(inventory.grid, {catalog.begin(), catalog.end()}, {}, {}).has_value(), "Invalid catalog");
    auto mapping = resolveCatalog(inventory, catalog);
    std::map<BlockKey, std::uint64_t> positions;
    MaterialBlock block;
    for (;;) {
        const auto start = position;
        const auto bytes = file.read(position);
        Decoder section{bytes};
        BlockKey key{};
        section(key);
        if (key == BlockKey{centerBlock + 1, 0}) {
            section.finish();
            require(file.atEnd(position), "Unexpected trailing checkpoint section");
            break;
        }
        require(key.first <= centerBlock && key.second < intervalCount(*inventory.grid, key.first, 2) &&
                    positions.emplace(key, start).second,
                "Invalid checkpoint block key");
        section(block);
        section.finish();
        validateBlock(inventory, block, owners);
    }
    inventory.backing =
        std::make_shared<BlockStore>(std::move(file), std::move(positions), std::move(mapping), capacity);
    inventory.definitions.assign(catalog.begin(), catalog.end());
    validateMetadata(inventory, owners);
    return {std::move(inventory), std::move(continuation)};
}

BlockResidency blockResidency(const MaterialInventory& inventory) {
    auto result = inventory.backing ? inventory.backing->residency() : BlockResidency{};
    for (const auto& planes : inventory.blocks) {
        result.modified += std::ranges::count_if(planes, [](const auto& block) {
            return block != nullptr;
        });
    }
    return result;
}

void evictStoredBlocks(const MaterialInventory& inventory) {
    if (inventory.backing) {
        inventory.backing->evict();
    }
}
} // namespace derivean::world
