#pragma once
#include "world-archive/schema/BlockResidency.hpp"
#include "world-material/schema/MaterialInventory.hpp"

#include <filesystem>
#include <span>

namespace derivean::world {
std::shared_ptr<const MaterialInventory> saveInventory(const std::filesystem::path& path,
                                                       const MaterialInventory& inventory,
                                                       std::span<const std::byte> continuation = {},
                                                       std::size_t capacity = 6);
[[nodiscard]] std::pair<MaterialInventory, std::vector<std::byte>> loadInventory(
    const std::filesystem::path& path, std::span<const MaterialDefinition> catalog, std::size_t capacity);
[[nodiscard]] BlockResidency blockResidency(const MaterialInventory& inventory);
void evictStoredBlocks(const MaterialInventory& inventory);
} // namespace derivean::world
