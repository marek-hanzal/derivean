#include "world-archive/service/BlockStore.hpp"
#include "world-archive/fn/Encoding.hpp"
#include "world-archive/schema/BlockReadError.hpp"

#include <algorithm>

namespace derivean::world {
BlockStore::BlockStore(archive::CheckpointFile file, std::map<BlockKey, std::uint64_t> positions,
                       std::vector<std::size_t> catalog, std::size_t capacity)
    : file(std::move(file)), positions(std::move(positions)), catalog(std::move(catalog)),
      statistics{capacity, this->positions.size()} {
}

std::shared_ptr<const MaterialBlock> BlockStore::read(BlockKey key) try {
    std::unique_lock lock(guard);
    const auto cached = [&]() -> std::shared_ptr<const MaterialBlock> {
        auto found = std::ranges::find(recent, key, &decltype(recent)::value_type::first);
        if (found == recent.end()) {
            return {};
        }
        recent.splice(recent.begin(), recent, found);
        return recent.front().second;
    };
    if (auto current = cached()) {
        return current;
    }
    auto position = positions.find(key);
    if (position == positions.end()) {
        return {};
    }
    auto offset = position->second;
    lock.unlock();

    // Misses can decode independently. Never hold the cache lock while waiting for storage.
    const auto bytes = [&] {
        std::lock_guard access(fileGuard);
        return file.read(offset);
    }();
    archive::Decoder decoder{bytes};
    auto block = std::make_shared<MaterialBlock>();
    BlockKey stored{};
    decoder(stored, *block);
    archive::require(stored == key, "Wrong checkpoint plane");
    decoder.finish();
    for (auto& index : block->palette) {
        index = catalog.at(index);
    }

    lock.lock();
    ++statistics.reads;
    if (auto current = cached()) {
        return current;
    }
    recent.emplace_front(key, block);
    if (recent.size() > statistics.capacity) {
        recent.pop_back();
        ++statistics.evictions;
    }
    return block;
} catch (const std::runtime_error& failure) {
    throw BlockReadError(failure.what());
}

void BlockStore::evict() {
    std::lock_guard lock(guard);
    statistics.evictions += recent.size();
    recent.clear();
}

BlockResidency BlockStore::residency() const {
    std::lock_guard lock(guard);
    auto result = statistics;
    result.cached = recent.size();
    return result;
}
} // namespace derivean::world
