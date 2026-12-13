#pragma once
#include "planet/schema/PlanetMaterials.hpp"
#include "world-archive/fn/Encoding.hpp"
#include "world-archive/fn/ValidateInventory.hpp"
#include "world-material/fn/Inventory.hpp"

namespace derivean::simulation::planet::storage {

// Save only fields that continuous transport can change. Addresses, owner order,
// history, material definitions and immutable geometry are shared by both endpoints.
inline void flowFields(world::archive::Encoder& stream, const PlanetMaterials& materials) {
    stream(materials.flowOrigin.has_value());
    if (!materials.flowOrigin) {
        return;
    }
    const auto& origin = *materials.flowOrigin;
    const auto& inventory = *origin.inventory;
    stream(origin.clock.epochSeconds, origin.clock.localSeconds, origin.mechanicalChangeJoules,
           origin.gasBoundaryWorkJoules, origin.evolved, inventory.nextIdentifier, inventory.compositions,
           inventory.layouts, inventory.surfaceDisplacementsMeters);
    for (const auto& layer : materials.magmaOcean.layers) {
        for (std::uint32_t panel = 0; panel < world::centerBlock; ++panel) {
            const auto block = world::readBlock(inventory, panel, layer.radialIndex);
            world::archive::require(block != nullptr, "Missing integration origin");
            stream(block->portions.size());
            for (const auto& portion : block->portions) {
                stream(portion.identifier, portion.balance, portion.composition);
            }
        }
    }
}

inline void flowFields(world::archive::Decoder& stream, PlanetMaterials& materials) {
    bool partial{};
    stream(partial);
    if (!partial) {
        return;
    }
    auto& origin = materials.flowOrigin.emplace();
    auto inventory = std::make_shared<world::MaterialInventory>(*materials.inventory);
    stream(origin.clock.epochSeconds, origin.clock.localSeconds, origin.mechanicalChangeJoules,
           origin.gasBoundaryWorkJoules, origin.evolved, inventory->nextIdentifier, inventory->compositions,
           inventory->layouts, inventory->surfaceDisplacementsMeters);
    auto owners = world::archive::recordOwners(*inventory);
    for (const auto& layer : materials.magmaOcean.layers) {
        for (std::uint32_t panel = 0; panel < world::centerBlock; ++panel) {
            auto& block = world::writableBlock(*inventory, {panel, {0, 0, layer.radialIndex}});
            std::size_t count{};
            stream(count);
            world::archive::require(count == block.portions.size(), "Changed portion order in integration origin");
            for (auto& portion : block.portions) {
                stream(portion.identifier, portion.balance, portion.composition);
            }
            world::archive::validateBlock(*inventory, block, owners);
        }
    }
    world::archive::validateMetadata(*inventory, owners);
    origin.inventory = std::move(inventory);
}
} // namespace derivean::simulation::planet::storage
