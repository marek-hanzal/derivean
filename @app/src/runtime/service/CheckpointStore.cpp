// Cohesive disk checkpoint store: atomic save, LRU file/byte pruning, verified loadNearest, nearest path lookup, and saved-world listing (322 lines).
#include "runtime/service/CheckpointStore.hpp"

#include "core/fn/ByteCodec.hpp"
#include "planet/fn/Checkpoint.hpp"
#include "planet/fn/WorldSnapshot.hpp"

#include <SDL3/SDL.h>

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <fstream>
#include <string>
#include <unordered_map>
#include <utility>
#include <vector>

namespace derivean::app {
namespace {

bool isCheckpointCacheDisabledByEnv() {
    const char* val = std::getenv("DERIVEAN_DISABLE_CHECKPOINT_CACHE");
    if (!val || val[0] == '\0') return false;
    return std::strcmp(val, "0") != 0
        && std::strcmp(val, "false") != 0
        && std::strcmp(val, "FALSE") != 0;
}

std::filesystem::path resolveDefaultCheckpointDir() {
    const std::string versionDir = "v" + std::to_string(planet::CheckpointSchemaVersion)
        + "_p" + std::to_string(planet::PhysicsModelVersion);
    if (char* pref = SDL_GetPrefPath("DeRivean", "DeRivean")) {
        std::filesystem::path base(reinterpret_cast<const char8_t*>(pref));
        SDL_free(pref);
        return base / "checkpoints" / versionDir;
    }
    return std::filesystem::path(".out") / "checkpoints" / versionDir;
}

std::string makeCheckpointFilename(const planet::PlanetSummary& summary) {
    const uint64_t ageYears = summary.ageYears > 0.0 ? static_cast<uint64_t>(std::llround(summary.ageYears)) : 0ULL;
    char buf[128];
    std::snprintf(buf, sizeof(buf), "s%llu_g%d-%d-%d_y%llu.drvc",
                  static_cast<unsigned long long>(summary.seed),
                  summary.gridSpec.synopticLevel, summary.gridSpec.tectonicLevel, summary.gridSpec.catchmentLevel,
                  static_cast<unsigned long long>(ageYears));
    return std::string(buf);
}

bool readFileBytes(const std::filesystem::path& path, std::vector<uint8_t>& out, size_t maxBytes = 0) {
    std::ifstream in(path, std::ios::binary | std::ios::ate);
    if (!in) return false;
    const std::streamoff size = in.tellg();
    if (size <= 0) return false;
    const size_t want = maxBytes > 0 ? std::min(static_cast<size_t>(size), maxBytes) : static_cast<size_t>(size);
    in.seekg(0, std::ios::beg);
    out.resize(want);
    in.read(reinterpret_cast<char*>(out.data()), static_cast<std::streamsize>(want));
    return in.good() && static_cast<size_t>(in.gcount()) == want;
}

bool verifyCheckpointFileIntegrity(const std::filesystem::path& path,
                                   const planet::CheckpointHeader& hdr,
                                   uintmax_t fileSize,
                                   std::vector<uint8_t>& payloadBuf) {
    const uint64_t expectedBytes = uint64_t(planet::CheckpointHeaderBytes) + hdr.compressedBytes;
    if (fileSize != expectedBytes) return false;
    if (!readFileBytes(path, payloadBuf) || payloadBuf.size() != expectedBytes) return false;
    const auto compressed = std::span<const uint8_t>(payloadBuf).subspan(
        planet::CheckpointHeaderBytes, size_t(hdr.compressedBytes));
    const auto raw = core::decompressBlock(compressed, size_t(hdr.rawPayloadBytes));
    return raw.has_value() && core::crc32Bytes(*raw) == hdr.payloadCrc32;
}

} // namespace

CheckpointStore::CheckpointStore(std::filesystem::path directory, size_t maxFiles, uint64_t maxTotalBytes)
    : dir_(directory.empty() ? resolveDefaultCheckpointDir() : std::move(directory)),
      maxFiles_(std::max<size_t>(1, maxFiles)),
      maxTotalBytes_(std::max<uint64_t>(1, maxTotalBytes)) {}

bool CheckpointStore::save(const planet::Planet& planet) {
    const planet::PlanetSummary summary = planet::planetMeta(planet);
    const std::vector<uint8_t> bytes = planet::serializePlanet(planet);
    if (bytes.empty()) return false;

    std::lock_guard lock(mutex_);
    std::error_code ec;
    std::filesystem::create_directories(dir_, ec);
    if (ec) return false;

    const std::filesystem::path finalPath = dir_ / makeCheckpointFilename(summary);
    const uint64_t seq = ++tempSeq_;
    const std::filesystem::path tmpPath = dir_ / (finalPath.filename().string() + ".tmp." + std::to_string(seq));
    {
        std::ofstream out(tmpPath, std::ios::binary | std::ios::trunc);
        if (!out) return false;
        out.write(reinterpret_cast<const char*>(bytes.data()), static_cast<std::streamsize>(bytes.size()));
        out.flush();
        if (!out.good()) {
            out.close();
            std::filesystem::remove(tmpPath, ec);
            return false;
        }
    }

    // Attempt atomic POSIX rename first; fall back to remove+rename on Windows when overwriting an existing file.
    std::filesystem::rename(tmpPath, finalPath, ec);
    if (ec) {
        ec.clear();
        std::filesystem::remove(finalPath, ec);
        ec.clear();
        std::filesystem::rename(tmpPath, finalPath, ec);
        if (ec) {
            std::filesystem::remove(tmpPath, ec);
            return false;
        }
    }

    pruneLocked();
    return true;
}

std::shared_ptr<const planet::Planet> CheckpointStore::loadNearest(
    uint64_t seed, double maxAgeYears, core::Workers* workers, double minAgeYears,
    grid::PlanetaryGridSpec gridSpec) {
    if (isCheckpointCacheDisabledByEnv()) {
        std::fprintf(stderr,
                     "[checkpoint] Disk checkpoint cache disabled via DERIVEAN_DISABLE_CHECKPOINT_CACHE; bypassing load\n");
        return nullptr;
    }
    std::lock_guard lock(mutex_);
    std::error_code ec;
    if (!std::filesystem::exists(dir_, ec) || ec) return nullptr;

    struct Candidate {
        std::filesystem::path path;
        double ageYears{};
    };
    std::vector<Candidate> candidates;
    std::vector<uint8_t> headerBuf;

    for (const auto& entry : std::filesystem::directory_iterator(dir_, ec)) {
        if (ec) break;
        if (!entry.is_regular_file(ec) || ec) { ec.clear(); continue; }
        const std::filesystem::path& p = entry.path();
        if (p.extension() != ".drvc") continue;
        if (!readFileBytes(p, headerBuf, planet::CheckpointHeaderBytes)) continue;
        const auto hdr = planet::peekCheckpoint(headerBuf);
        if (!hdr) continue;
        if (hdr->seed != seed || hdr->gridSpec != gridSpec) continue;
        if (hdr->physicsModelVersion != planet::PhysicsModelVersion) {
            std::fprintf(stderr,
                         "[checkpoint] Ignoring stale-physics checkpoint %s (cached physicsModelVersion=%u != current %u)\n",
                         p.string().c_str(), hdr->physicsModelVersion, planet::PhysicsModelVersion);
            continue;
        }
        if (hdr->ageYears > maxAgeYears || hdr->ageYears <= minAgeYears) continue;
        candidates.push_back({p, hdr->ageYears});
    }

    std::sort(candidates.begin(), candidates.end(), [](const Candidate& a, const Candidate& b) {
        return a.ageYears > b.ageYears;
    });

    std::vector<uint8_t> payload;
    for (const Candidate& cand : candidates) {
        if (!readFileBytes(cand.path, payload)) continue;
        auto loaded = planet::loadCheckpoint(payload, workers, planet::PhysicsModelVersion, gridSpec);
        if (loaded.status == planet::CheckpointStatus::Ok && loaded.planet) {
            std::error_code touchEc;
            std::filesystem::last_write_time(cand.path, std::filesystem::file_time_type::clock::now(), touchEc);
            return std::make_shared<const planet::Planet>(std::move(*loaded.planet));
        }
        if (loaded.status == planet::CheckpointStatus::PhysicsModelMismatch && loaded.header) {
            std::fprintf(stderr,
                         "[checkpoint] Ignoring stale-physics checkpoint %s (cached physicsModelVersion=%u != current %u)\n",
                         cand.path.string().c_str(), loaded.header->physicsModelVersion, planet::PhysicsModelVersion);
        } else if (loaded.status == planet::CheckpointStatus::GridSpecMismatch) {
            std::fprintf(stderr, "[checkpoint] Ignoring mismatched grid-profile checkpoint %s\n",
                         cand.path.string().c_str());
        } else {
            std::fprintf(stderr, "[checkpoint] Skipping corrupt checkpoint %s\n", cand.path.string().c_str());
        }
    }
    return nullptr;
}

std::filesystem::path CheckpointStore::findNearestPath(
    uint64_t seed, double maxAgeYears, grid::PlanetaryGridSpec gridSpec) const {
    if (!std::isfinite(maxAgeYears)) return {};
    std::lock_guard lock(mutex_);
    std::error_code ec;
    if (!std::filesystem::exists(dir_, ec) || ec) return {};
    std::filesystem::path bestPath;
    double bestAge = -1.0;
    std::vector<uint8_t> headerBuf;
    std::vector<uint8_t> payloadBuf;
    for (const auto& entry : std::filesystem::directory_iterator(dir_, ec)) {
        if (ec) break;
        if (!entry.is_regular_file(ec) || ec) { ec.clear(); continue; }
        const std::filesystem::path& p = entry.path();
        if (p.extension() != ".drvc") continue;
        const uintmax_t fileSize = entry.file_size(ec);
        if (ec || fileSize < planet::CheckpointHeaderBytes) { ec.clear(); continue; }
        if (!readFileBytes(p, headerBuf, planet::CheckpointHeaderBytes)) continue;
        const auto hdr = planet::peekCheckpoint(headerBuf);
        if (!hdr || hdr->seed != seed || hdr->gridSpec != gridSpec) continue;
        if (hdr->physicsModelVersion != planet::PhysicsModelVersion) continue;
        if (!(hdr->ageYears <= maxAgeYears + 1.0) || !(hdr->ageYears > bestAge)) continue;
        if (!verifyCheckpointFileIntegrity(p, *hdr, fileSize, payloadBuf)) continue;
        bestAge = hdr->ageYears;
        bestPath = p;
    }
    return bestPath;
}

std::vector<SavedWorldInfo> CheckpointStore::listSavedWorlds(grid::PlanetaryGridSpec gridSpec) const {
    std::lock_guard lock(mutex_);
    std::error_code ec;
    if (!std::filesystem::exists(dir_, ec) || ec) return {};

    std::unordered_map<uint64_t, SavedWorldInfo> bySeed;
    std::vector<uint8_t> headerBuf;
    std::vector<uint8_t> payloadBuf;

    for (const auto& entry : std::filesystem::directory_iterator(dir_, ec)) {
        if (ec) break;
        if (!entry.is_regular_file(ec) || ec) { ec.clear(); continue; }
        const std::filesystem::path& p = entry.path();
        if (p.extension() != ".drvc") continue;

        const uintmax_t fileSize = entry.file_size(ec);
        if (ec || fileSize < planet::CheckpointHeaderBytes) { ec.clear(); continue; }
        if (!readFileBytes(p, headerBuf, planet::CheckpointHeaderBytes)) continue;

        const auto hdr = planet::peekCheckpoint(headerBuf);
        if (!hdr) continue;
        if (hdr->physicsModelVersion != planet::PhysicsModelVersion) continue;
        if (hdr->gridSpec != gridSpec) continue;
        if (!verifyCheckpointFileIntegrity(p, *hdr, fileSize, payloadBuf)) continue;

        const auto mt = entry.last_write_time(ec);
        if (ec) { ec.clear(); continue; }

        auto& info = bySeed[hdr->seed];
        if (info.checkpointAges.empty()) {
            info.seed = hdr->seed;
            info.earliestAgeYears = hdr->ageYears;
            info.latestAgeYears = hdr->ageYears;
            info.lastUpdated = mt;
        } else {
            info.earliestAgeYears = std::min(info.earliestAgeYears, hdr->ageYears);
            info.latestAgeYears = std::max(info.latestAgeYears, hdr->ageYears);
            if (mt > info.lastUpdated) info.lastUpdated = mt;
        }
        info.checkpointAges.push_back(hdr->ageYears);
        info.totalBytes += static_cast<uint64_t>(fileSize);
    }

    std::vector<SavedWorldInfo> out;
    out.reserve(bySeed.size());
    for (auto& [seed, info] : bySeed) {
        (void)seed;
        std::sort(info.checkpointAges.begin(), info.checkpointAges.end());
        info.checkpointAges.erase(std::unique(info.checkpointAges.begin(), info.checkpointAges.end()),
                                  info.checkpointAges.end());
        info.earliestAgeYears = info.checkpointAges.front();
        info.latestAgeYears = info.checkpointAges.back();
        out.push_back(std::move(info));
    }

    std::sort(out.begin(), out.end(), [](const SavedWorldInfo& a, const SavedWorldInfo& b) {
        if (a.lastUpdated != b.lastUpdated) return a.lastUpdated > b.lastUpdated;
        return a.seed < b.seed;
    });
    return out;
}

void CheckpointStore::pruneLocked() {
    std::error_code ec;
    struct EntryInfo {
        std::filesystem::path path;
        std::filesystem::file_time_type mtime{};
        uint64_t bytes{};
    };
    std::vector<EntryInfo> files;
    for (const auto& entry : std::filesystem::directory_iterator(dir_, ec)) {
        if (ec) break;
        if (!entry.is_regular_file(ec) || ec) { ec.clear(); continue; }
        if (entry.path().extension() != ".drvc") continue;
        const auto mt = entry.last_write_time(ec);
        if (ec) { ec.clear(); continue; }
        const uintmax_t sz = entry.file_size(ec);
        if (ec) { ec.clear(); continue; }
        files.push_back({entry.path(), mt, static_cast<uint64_t>(sz)});
    }
    if (files.size() <= 1) return;
    std::sort(files.begin(), files.end(), [](const EntryInfo& a, const EntryInfo& b) {
        if (a.mtime != b.mtime) return a.mtime > b.mtime;
        return a.path > b.path;
    });

    size_t keptCount = 0;
    uint64_t keptBytes = 0;
    for (const auto& f : files) {
        const bool withinCount = keptCount < maxFiles_;
        const bool withinBytes = (keptBytes + f.bytes) <= maxTotalBytes_;
        if (keptCount == 0 || (withinCount && withinBytes)) {
            ++keptCount;
            keptBytes += f.bytes;
        } else {
            std::filesystem::remove(f.path, ec);
            ec.clear();
        }
    }
}

} // namespace derivean::app
