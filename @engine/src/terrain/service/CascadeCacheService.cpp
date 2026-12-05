// P-core landing builder, E-core background precomputation pool, atomic compressed disk cache,
// and LRU byte-cap eviction for sphere-native cubed-sphere cascade tiles (#14).
#include "terrain/service/CascadeCacheService.hpp"

#include "core/fn/Hash.hpp"
#include "geometry/fn/CubedSphere.hpp"
#include "geometry/fn/Metric.hpp"
#include "geomorphology/fn/CascadeBuild.hpp"
#include "geomorphology/fn/CascadeCache.hpp"
#include "geomorphology/fn/CascadePipeline.hpp"

#include <algorithm>
#include <cstdio>

#if defined(__APPLE__)
#include <pthread.h>
#include <pthread/qos.h>
#elif defined(_WIN32)
#ifndef NOMINMAX
#define NOMINMAX
#endif
#include <windows.h>
#endif

namespace derivean {
namespace {

void applyBackgroundEcoreHints(unsigned index) noexcept {
#if defined(__APPLE__)
    char name[32];
    std::snprintf(name, sizeof(name), "cascade-ec-%u", index);
    pthread_setname_np(name);
    pthread_set_qos_class_self_np(QOS_CLASS_BACKGROUND, 0);
#elif defined(_WIN32)
    (void)index;
    SetThreadPriority(GetCurrentThread(), THREAD_PRIORITY_LOWEST);
#else
    (void)index;
#endif
}

struct StageProgressObserver final : geomorphology::CascadeObserver {
    StageProgressObserver(geomorphology::CascadeTier t, geometry::TileKey k, size_t idx,
                          size_t total, CascadeProgressCallback cb)
        : tier(t), key(k), tierIndex(idx), totalStages(total), callback(std::move(cb)) {}

    geomorphology::CascadeTier tier;
    geometry::TileKey key;
    size_t tierIndex{};
    size_t totalStages{};
    size_t completedStages{};
    CascadeProgressCallback callback;

    void beforeNode(const geomorphology::CascadeTile&, const geomorphology::CascadeNodeEvent&) noexcept override {}
    void afterNode(const geomorphology::CascadeTile&, const geomorphology::CascadeNodeEvent& ev) noexcept override {
        ++completedStages;
        if (!callback || totalStages == 0u) return;
        const float tierFrac = std::min(1.0f, float(completedStages) / float(totalStages));
        const float overall = (float(tierIndex) + tierFrac) / 3.0f;
        callback({tier, key, std::string(ev.nodeId), overall});
    }
};

} // namespace

size_t CascadeCacheService::CacheIdHash::operator()(const CacheId& id) const noexcept {
    const uint64_t h = core::hash(id.seed ^ (uint64_t(id.physicsVersion) << 32),
                                  int64_t(id.revision), int64_t(id.packedKey));
    return size_t(h);
}

CascadeCacheService::CascadeCacheService(CascadeCacheConfig config)
    : config_(std::move(config)),
      cacheDir_(config_.cacheDir.empty() ? geomorphology::defaultCascadeCacheRoot() : config_.cacheDir),
      pipeline_(geomorphology::compileCascadePipeline(config_.pipelineConfig)) {
    if (!pipeline_.valid) pipeline_ = geomorphology::defaultCascadePipeline();
    scanExistingDiskCache();
    for (unsigned i = 0; i < config_.backgroundThreads; ++i) {
        workers_.emplace_back([this, i] { workerLoop(i); });
    }
}

CascadeCacheService::~CascadeCacheService() { stop(); }

void CascadeCacheService::stop() {
    {
        std::lock_guard<std::mutex> lock(mutex_);
        if (stopping_) return;
        stopping_ = true;
        pendingJobs_.clear();
    }
    wake_.notify_all();
    for (std::thread& t : workers_) {
        if (t.joinable()) t.join();
    }
    workers_.clear();
}

CascadeLandingStack CascadeCacheService::buildLandingStack(
    geometry::Vec3 unitDir,
    std::shared_ptr<const geomorphology::CascadeParentSource> source,
    core::Workers* pCoreWorkers,
    CascadeProgressCallback onProgress) {
    CascadeLandingStack stack{};
    if (!source || source->sampleFn == nullptr) return stack;

    const geometry::Vec3 dir = geometry::normalized(unitDir);
    const geometry::TileKey regKey = geometry::tileKeyForUnitDir(dir, uint8_t(geometry::RegionLevel));
    const geometry::TileKey locKey = geometry::tileKeyForUnitDir(dir, uint8_t(geometry::LocalLevel));
    const geometry::TileKey siteKey = geometry::tileKeyForUnitDir(dir, uint8_t(geometry::SiteLevel));

    {
        std::lock_guard<std::mutex> lock(mutex_);
        pinnedKeys_ = {geometry::packTileKey(regKey), geometry::packTileKey(locKey), geometry::packTileKey(siteKey)};
    }

    const size_t totalStages = pipeline_.nodes.size();
    StageProgressObserver obsReg{geomorphology::CascadeTier::Region, regKey, 0u, totalStages, onProgress};
    stack.region = resolveTile(regKey, *source, nullptr, pCoreWorkers, onProgress ? &obsReg : nullptr);
    if (!stack.region || !stack.region->valid()) return stack;
    if (onProgress && obsReg.completedStages == 0u) onProgress({geomorphology::CascadeTier::Region, regKey, "cache.hit", 1.0f / 3.0f});

    StageProgressObserver obsLoc{geomorphology::CascadeTier::Local, locKey, 1u, totalStages, onProgress};
    stack.local = resolveTile(locKey, *source, stack.region.get(), pCoreWorkers, onProgress ? &obsLoc : nullptr);
    if (!stack.local || !stack.local->valid()) return stack;
    if (onProgress && obsLoc.completedStages == 0u) onProgress({geomorphology::CascadeTier::Local, locKey, "cache.hit", 2.0f / 3.0f});

    StageProgressObserver obsSite{geomorphology::CascadeTier::Site, siteKey, 2u, totalStages, onProgress};
    stack.site = resolveTile(siteKey, *source, stack.local.get(), pCoreWorkers, onProgress ? &obsSite : nullptr);
    if (onProgress && obsSite.completedStages == 0u) onProgress({geomorphology::CascadeTier::Site, siteKey, "cache.hit", 1.0f});

    setFocus(dir, std::move(source));
    return stack;
}

void CascadeCacheService::setFocus(geometry::Vec3 unitDir,
                                   std::shared_ptr<const geomorphology::CascadeParentSource> source) {
    if (!source || source->sampleFn == nullptr) return;
    const geometry::Vec3 dir = geometry::normalized(unitDir);
    {
        std::lock_guard<std::mutex> lock(mutex_);
        if (stopping_) return;
        const uint64_t gen = ++focusGeneration_;
        pendingJobs_.clear();
        enqueueFocusRingLocked(gen, dir, source);
    }
    wake_.notify_all();
}

std::shared_ptr<const geomorphology::CascadeTile> CascadeCacheService::tryGetCached(
    geometry::TileKey key, uint64_t seed, uint64_t snapshotRevision, uint32_t physicsModelVersion) {
    const CacheId id{seed, snapshotRevision, physicsModelVersion, geometry::packTileKey(key)};
    {
        std::lock_guard<std::mutex> lock(mutex_);
        if (const auto it = memoryCache_.find(id); it != memoryCache_.end()) {
            it->second.lastUse = ++accessTick_;
            memoryHits_.fetch_add(1u, std::memory_order_relaxed);
            return it->second.tile;
        }
    }
    const std::filesystem::path file = geomorphology::cascadeTileCachePath(
        cacheDir_, seed, snapshotRevision, physicsModelVersion, key);
    auto loaded = geomorphology::readCascadeTileFile(file, physicsModelVersion);
    if (!loaded) return nullptr;
    diskHits_.fetch_add(1u, std::memory_order_relaxed);
    auto ptr = std::make_shared<const geomorphology::CascadeTile>(std::move(*loaded));
    storeMemory(id, ptr);
    std::lock_guard<std::mutex> lock(mutex_);
    if (const auto dit = diskIndex_.find(file.string()); dit != diskIndex_.end()) dit->second.lastUse = ++accessTick_;
    return ptr;
}

CascadeCacheStats CascadeCacheService::stats() const {
    std::lock_guard<std::mutex> lock(mutex_);
    return {
        memoryHits_.load(std::memory_order_relaxed),
        diskHits_.load(std::memory_order_relaxed),
        builds_.load(std::memory_order_relaxed),
        totalDiskBytes_,
        memoryCache_.size(),
        pendingJobs_.size(),
        focusGeneration_,
    };
}

std::shared_ptr<const geomorphology::CascadeTile> CascadeCacheService::resolveTile(
    geometry::TileKey key, const geomorphology::CascadeParentSource& source,
    const geomorphology::CascadeTile* parentTile, core::Workers* workers,
    geomorphology::CascadeObserver* observer) {
    if (auto hit = tryGetCached(key, source.seed, source.snapshotRevision, source.physicsModelVersion)) return hit;

    geomorphology::CascadeTile built = parentTile
        ? geomorphology::buildCascadeChildTile(key, *parentTile, config_.buildOptions, &pipeline_, observer, workers)
        : geomorphology::buildCascadeRegionTile(key, source, config_.buildOptions, &pipeline_, observer, workers);
    if (!built.valid()) return nullptr;

    builds_.fetch_add(1u, std::memory_order_relaxed);
    persistDisk(built);
    auto ptr = std::make_shared<const geomorphology::CascadeTile>(std::move(built));
    storeMemory({source.seed, source.snapshotRevision, source.physicsModelVersion, geometry::packTileKey(key)}, ptr);
    return ptr;
}

void CascadeCacheService::storeMemory(const CacheId& id, std::shared_ptr<const geomorphology::CascadeTile> tile) {
    std::lock_guard<std::mutex> lock(mutex_);
    memoryCache_[id] = MemoryEntry{std::move(tile), ++accessTick_};
    while (config_.maxMemoryTiles > 0u && memoryCache_.size() > config_.maxMemoryTiles) {
        auto oldest = memoryCache_.begin();
        for (auto it = memoryCache_.begin(); it != memoryCache_.end(); ++it) {
            if (it->second.lastUse < oldest->second.lastUse) oldest = it;
        }
        memoryCache_.erase(oldest);
    }
}

void CascadeCacheService::persistDisk(const geomorphology::CascadeTile& tile) {
    if (config_.maxDiskBytes == 0u) return;
    const std::filesystem::path file = geomorphology::cascadeTileCachePath(
        cacheDir_, tile.seed, tile.snapshotRevision, tile.physicsModelVersion, tile.key);
    if (!geomorphology::writeCascadeTileFile(file, tile)) return;
    std::error_code ec;
    const uint64_t bytes = uint64_t(std::filesystem::file_size(file, ec));
    if (ec) return;

    std::lock_guard<std::mutex> lock(mutex_);
    const std::string keyStr = file.string();
    if (const auto it = diskIndex_.find(keyStr); it != diskIndex_.end()) {
        totalDiskBytes_ = (totalDiskBytes_ >= it->second.bytes) ? (totalDiskBytes_ - it->second.bytes) : 0u;
    }
    diskIndex_[keyStr] = DiskEntry{file, bytes, ++accessTick_, geometry::packTileKey(tile.key)};
    totalDiskBytes_ += bytes;
    evictDiskLruLocked();
}

void CascadeCacheService::scanExistingDiskCache() {
    std::error_code ec;
    if (!std::filesystem::exists(cacheDir_, ec)) return;
    for (const auto& entry : std::filesystem::recursive_directory_iterator(cacheDir_, ec)) {
        if (!entry.is_regular_file(ec) || entry.path().extension() != ".drvt") continue;
        const uint64_t bytes = uint64_t(entry.file_size(ec));
        if (ec) continue;
        diskIndex_[entry.path().string()] = DiskEntry{entry.path(), bytes, ++accessTick_, 0ULL};
        totalDiskBytes_ += bytes;
    }
    evictDiskLruLocked();
}

void CascadeCacheService::evictDiskLruLocked() {
    while (totalDiskBytes_ > config_.maxDiskBytes && !diskIndex_.empty()) {
        auto victim = diskIndex_.end();
        for (auto it = diskIndex_.begin(); it != diskIndex_.end(); ++it) {
            const bool pinned = std::find(pinnedKeys_.begin(), pinnedKeys_.end(), it->second.packedKey) != pinnedKeys_.end();
            if (pinned) continue;
            if (victim == diskIndex_.end() || it->second.lastUse < victim->second.lastUse) victim = it;
        }
        if (victim == diskIndex_.end()) break;
        std::error_code ec;
        std::filesystem::remove(victim->second.path, ec);
        totalDiskBytes_ = (totalDiskBytes_ >= victim->second.bytes) ? (totalDiskBytes_ - victim->second.bytes) : 0u;
        diskIndex_.erase(victim);
    }
}

void CascadeCacheService::enqueueFocusRingLocked(
    uint64_t generation, geometry::Vec3 unitDir,
    const std::shared_ptr<const geomorphology::CascadeParentSource>& source) {
    auto pushSortedRing = [&](uint8_t targetLevel) {
        const geometry::TileKey center = geometry::tileKeyForUnitDir(unitDir, targetLevel);
        std::vector<geometry::TileKey> ring = geometry::tileAdjacentKeys(center);
        ring.insert(ring.begin(), center);
        std::sort(ring.begin(), ring.end(), [&](geometry::TileKey a, geometry::TileKey b) {
            return geometry::distanceBetween(unitDir, geometry::tileCenterUnit(a))
                 < geometry::distanceBetween(unitDir, geometry::tileCenterUnit(b));
        });
        for (geometry::TileKey k : ring) pendingJobs_.push_back({generation, k, source});
    };
    pushSortedRing(uint8_t(geometry::RegionLevel));
    pushSortedRing(uint8_t(geometry::LocalLevel));
    pushSortedRing(uint8_t(geometry::SiteLevel));
}

void CascadeCacheService::workerLoop(unsigned workerIndex) {
    applyBackgroundEcoreHints(workerIndex);
    for (;;) {
        BackgroundJob job{};
        {
            std::unique_lock<std::mutex> lock(mutex_);
            wake_.wait(lock, [&] { return stopping_ || !pendingJobs_.empty(); });
            if (stopping_) return;
            job = std::move(pendingJobs_.front());
            pendingJobs_.pop_front();
            if (job.generation != focusGeneration_) continue;
        }
        if (!job.source || job.source->sampleFn == nullptr) continue;

        // Strictly top-down ancestor resolution: Region -> Local -> Site (zero sibling reads).
        const geometry::TileKey regKey = geometry::tileAncestor(job.key, uint8_t(geometry::RegionLevel));
        auto regTile = resolveTile(regKey, *job.source, nullptr, nullptr, nullptr);
        if (!regTile || job.key.level <= uint8_t(geometry::RegionLevel)) continue;
        {
            std::lock_guard<std::mutex> lock(mutex_);
            if (stopping_ || job.generation != focusGeneration_) continue;
        }
        const geometry::TileKey locKey = geometry::tileAncestor(job.key, uint8_t(geometry::LocalLevel));
        auto locTile = resolveTile(locKey, *job.source, regTile.get(), nullptr, nullptr);
        if (!locTile || job.key.level <= uint8_t(geometry::LocalLevel)) continue;
        {
            std::lock_guard<std::mutex> lock(mutex_);
            if (stopping_ || job.generation != focusGeneration_) continue;
        }
        (void)resolveTile(job.key, *job.source, locTile.get(), nullptr, nullptr);
    }
}

} // namespace derivean
