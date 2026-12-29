#pragma once

#include <algorithm>
#include <cstdint>
#include <utility>
#include <vector>

namespace derivean::render::world {

template <typename CacheMap, typename ShouldStop, typename OnErase>
void evictLeastRecentlyUsedEntries(CacheMap& cacheMap, std::uint64_t currentFrame, const ShouldStop& shouldStop,
                                   const OnErase& onErase) {
    std::vector<std::pair<std::uint64_t, typename CacheMap::key_type>> candidates;
    candidates.reserve(cacheMap.size());
    for (const auto& [key, value] : cacheMap) {
        if (value.lastUsedFrame < currentFrame) {
            candidates.emplace_back(value.lastUsedFrame, key);
        }
    }
    std::ranges::sort(candidates, [](const auto& first, const auto& second) {
        return first.first < second.first;
    });
    for (const auto& [unusedFrame, key] : candidates) {
        if (shouldStop()) {
            break;
        }
        auto iterator = cacheMap.find(key);
        if (iterator != cacheMap.end()) {
            onErase(iterator->second);
            cacheMap.erase(iterator);
        }
    }
}

} // namespace derivean::render::world
