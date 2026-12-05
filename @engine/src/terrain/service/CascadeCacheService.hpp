#pragma once

#include "geometry/type/CubedSphere.hpp"
#include "geometry/type/Vec3.hpp"
#include "geomorphology/type/CascadePipeline.hpp"
#include "geomorphology/type/CascadeTile.hpp"

#include <atomic>
#include <condition_variable>
#include <cstdint>
#include <deque>
#include <filesystem>
#include <functional>
#include <memory>
#include <mutex>
#include <string>
#include <thread>
#include <unordered_map>
#include <vector>

namespace derivean::core { class Workers; }

namespace derivean {

struct CascadeCacheConfig {
    std::filesystem::path cacheDir{}; // empty -> geomorphology::defaultCascadeCacheRoot()
    uint64_t maxDiskBytes{256ULL * 1024ULL * 1024ULL};
    size_t maxMemoryTiles{128u};
    unsigned backgroundThreads{2u};
    geomorphology::CascadeBuildOptions buildOptions{};
    geomorphology::CascadePipelineConfig pipelineConfig{};
};

struct CascadeLandingProgress {
    geomorphology::CascadeTier tier{geomorphology::CascadeTier::Region};
    geometry::TileKey key{};
    std::string stageId;
    float fraction{}; // [0, 1] across Region -> Local -> Site landing build
};

using CascadeProgressCallback = std::function<void(const CascadeLandingProgress&)>;

struct CascadeLandingStack {
    std::shared_ptr<const geomorphology::CascadeTile> region;
    std::shared_ptr<const geomorphology::CascadeTile> local;
    std::shared_ptr<const geomorphology::CascadeTile> site;

    [[nodiscard]] bool valid() const noexcept {
        return region && region->valid() && local && local->valid() && site && site->valid();
    }
};

struct CascadeCacheStats {
    uint64_t memoryHits{};
    uint64_t diskHits{};
    uint64_t builds{};
    uint64_t diskBytes{};
    size_t memoryTiles{};
    size_t pendingBackgroundJobs{};
    uint64_t focusGeneration{};
};

// Manages priority P-core landing builds, background E-core precomputation (`QOS_CLASS_BACKGROUND` on macOS,
// `THREAD_PRIORITY_LOWEST` on Windows), compressed atomic disk caching, LRU eviction, and instant teleport
// reprioritization for the sphere-native cubed-sphere cascade.
class CascadeCacheService {
public:
    explicit CascadeCacheService(CascadeCacheConfig config = {});
    ~CascadeCacheService();
    CascadeCacheService(const CascadeCacheService&) = delete;
    CascadeCacheService& operator=(const CascadeCacheService&) = delete;

    void stop();

    // Synchronously resolves the Region -> Local -> Site stack for `unitDir` on P-cores (or cache)
    // with per-stage progress reporting, then schedules surrounding tiles on the E-core pool.
    CascadeLandingStack buildLandingStack(
        geometry::Vec3 unitDir,
        std::shared_ptr<const geomorphology::CascadeParentSource> source,
        core::Workers* pCoreWorkers = nullptr,
        CascadeProgressCallback onProgress = {});

    // Instant teleport reprioritization: bumps generation, discards stale background queue entries,
    // and schedules surrounding tiles around the new `unitDir` on E-cores.
    void setFocus(geometry::Vec3 unitDir,
                  std::shared_ptr<const geomorphology::CascadeParentSource> source);

    // Non-blocking lookup in memory cache, falling back to validated disk cache if present.
    std::shared_ptr<const geomorphology::CascadeTile> tryGetCached(
        geometry::TileKey key, uint64_t seed, uint64_t snapshotRevision, uint32_t physicsModelVersion);

    CascadeCacheStats stats() const;
    const std::filesystem::path& cacheDir() const noexcept { return cacheDir_; }

private:
    struct CacheId {
        uint64_t seed{};
        uint64_t revision{};
        uint32_t physicsVersion{};
        uint64_t packedKey{};
        bool operator==(const CacheId&) const noexcept = default;
    };
    struct CacheIdHash {
        size_t operator()(const CacheId& id) const noexcept;
    };
    struct MemoryEntry {
        std::shared_ptr<const geomorphology::CascadeTile> tile;
        uint64_t lastUse{};
    };
    struct DiskEntry {
        std::filesystem::path path;
        uint64_t bytes{};
        uint64_t lastUse{};
        uint64_t packedKey{};
    };
    struct BackgroundJob {
        uint64_t generation{};
        geometry::TileKey key{};
        std::shared_ptr<const geomorphology::CascadeParentSource> source;
    };

    std::shared_ptr<const geomorphology::CascadeTile> resolveTile(
        geometry::TileKey key,
        const geomorphology::CascadeParentSource& source,
        const geomorphology::CascadeTile* parentTile,
        core::Workers* workers,
        geomorphology::CascadeObserver* observer);

    void storeMemory(const CacheId& id, std::shared_ptr<const geomorphology::CascadeTile> tile);
    void persistDisk(const geomorphology::CascadeTile& tile);
    void scanExistingDiskCache();
    void evictDiskLruLocked();
    void enqueueFocusRingLocked(uint64_t generation, geometry::Vec3 unitDir,
                                const std::shared_ptr<const geomorphology::CascadeParentSource>& source);
    void workerLoop(unsigned workerIndex);

    CascadeCacheConfig config_;
    std::filesystem::path cacheDir_;
    geomorphology::CompiledCascadePipeline pipeline_;

    mutable std::mutex mutex_;
    std::condition_variable wake_;
    std::vector<std::thread> workers_;
    bool stopping_{false};

    uint64_t accessTick_{0};
    uint64_t focusGeneration_{0};
    std::unordered_map<CacheId, MemoryEntry, CacheIdHash> memoryCache_;
    std::unordered_map<std::string, DiskEntry> diskIndex_;
    uint64_t totalDiskBytes_{0};
    std::vector<uint64_t> pinnedKeys_;
    std::deque<BackgroundJob> pendingJobs_;

    std::atomic<uint64_t> memoryHits_{0};
    std::atomic<uint64_t> diskHits_{0};
    std::atomic<uint64_t> builds_{0};
};

} // namespace derivean
