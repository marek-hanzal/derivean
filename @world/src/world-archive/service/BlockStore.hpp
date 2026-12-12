#pragma once
#include "world-archive/schema/BlockResidency.hpp"
#include "world-archive/service/CheckpointFile.hpp"
#include "world-material/schema/MaterialBlock.hpp"
#include <list>
#include <map>
#include <mutex>

namespace derivean::world {
using BlockKey = std::pair<std::uint32_t, std::uint32_t>;

class BlockStore {
  public:
    BlockStore(archive::CheckpointFile file, std::map<BlockKey, std::uint64_t> positions,
               std::vector<std::size_t> catalog, std::size_t capacity);
    [[nodiscard]] std::shared_ptr<const MaterialBlock> read(BlockKey key);
    [[nodiscard]] BlockResidency residency() const;
    void evict();

  private:
    archive::CheckpointFile file;
    std::map<BlockKey, std::uint64_t> positions;
    std::vector<std::size_t> catalog;
    std::mutex fileGuard;
    mutable std::mutex guard;
    BlockResidency statistics;
    std::list<std::pair<BlockKey, std::shared_ptr<const MaterialBlock>>> recent;
};
} // namespace derivean::world
