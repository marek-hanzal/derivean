#include "runtime/service/CheckpointStore.hpp"

#include "sphere/fn/SphereCheckpoint.hpp"
#include "sphere/type/SpherePlanet.hpp"

#include <SDL3/SDL.h>

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <fstream>
#include <string>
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
    const std::string versionDir = "v" + std::to_string(sim::SphereCheckpointSchemaVersion)
        + "_p" + std::to_string(sim::SpherePhysicsModelVersion);
    if (char* pref = SDL_GetPrefPath("DeRivean", "DeRivean")) {
        std::filesystem::path base(reinterpret_cast<const char8_t*>(pref));
        SDL_free(pref);
        return base / "checkpoints" / versionDir;
    }
    return std::filesystem::path(".out") / "checkpoints" / versionDir;
}

std::string makeCheckpointFilename(const sim::SpherePlanet& planet) {
    const uint64_t ageYears = planet.time > 0.0 ? static_cast<uint64_t>(std::llround(planet.time)) : 0ULL;
    const int level = planet.grid ? planet.grid->level : sim::AuthoritativeGlobeLevel;
    char buf[96];
    std::snprintf(buf, sizeof(buf), "s%llu_l%d_y%llu.drvc",
                  static_cast<unsigned long long>(planet.seed), level,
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

} // namespace

CheckpointStore::CheckpointStore(std::filesystem::path directory, size_t maxFiles)
    : dir_(directory.empty() ? resolveDefaultCheckpointDir() : std::move(directory)),
      maxFiles_(std::max<size_t>(1, maxFiles)) {}

bool CheckpointStore::save(const sim::SpherePlanet& planet) {
    if (!planet.grid) return false;
    const std::vector<uint8_t> bytes = sim::serializeSpherePlanet(planet);
    if (bytes.empty()) return false;

    std::lock_guard lock(mutex_);
    std::error_code ec;
    std::filesystem::create_directories(dir_, ec);
    if (ec) return false;

    const std::filesystem::path finalPath = dir_ / makeCheckpointFilename(planet);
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

    // Remove destination first so atomic-style replace works uniformly on both macOS and Windows.
    std::filesystem::remove(finalPath, ec);
    ec.clear();
    std::filesystem::rename(tmpPath, finalPath, ec);
    if (ec) {
        std::filesystem::remove(tmpPath, ec);
        return false;
    }

    pruneLocked();
    return true;
}

std::shared_ptr<const sim::SpherePlanet> CheckpointStore::loadNearest(
    uint64_t seed, int icoLevel, double maxAgeYears, core::Workers* workers, double minAgeYears) {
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
        if (!readFileBytes(p, headerBuf, 64)) continue;
        const auto hdr = sim::peekSphereCheckpoint(headerBuf);
        if (!hdr) continue;
        if (hdr->seed != seed || hdr->icoLevel != icoLevel) continue;
        if (hdr->physicsModelVersion != sim::SpherePhysicsModelVersion) {
            std::fprintf(stderr,
                         "[checkpoint] Ignoring stale-physics checkpoint %s (cached physicsModelVersion=%u != current %u)\n",
                         p.string().c_str(), hdr->physicsModelVersion, sim::SpherePhysicsModelVersion);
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
        auto loaded = sim::loadSphereCheckpoint(payload, workers, sim::SpherePhysicsModelVersion);
        if (loaded.status == sim::SphereCheckpointStatus::Ok && loaded.planet) {
            return std::make_shared<const sim::SpherePlanet>(std::move(*loaded.planet));
        }
        if (loaded.status == sim::SphereCheckpointStatus::PhysicsModelMismatch && loaded.header) {
            std::fprintf(stderr,
                         "[checkpoint] Ignoring stale-physics checkpoint %s (cached physicsModelVersion=%u != current %u)\n",
                         cand.path.string().c_str(), loaded.header->physicsModelVersion, sim::SpherePhysicsModelVersion);
        } else {
            std::fprintf(stderr, "[checkpoint] Skipping corrupt checkpoint %s\n", cand.path.string().c_str());
        }
    }
    return nullptr;
}

void CheckpointStore::pruneLocked() {
    std::error_code ec;
    struct EntryInfo {
        std::filesystem::path path;
        std::filesystem::file_time_type mtime{};
    };
    std::vector<EntryInfo> files;
    for (const auto& entry : std::filesystem::directory_iterator(dir_, ec)) {
        if (ec) break;
        if (!entry.is_regular_file(ec) || ec) { ec.clear(); continue; }
        if (entry.path().extension() != ".drvc") continue;
        const auto mt = entry.last_write_time(ec);
        if (ec) { ec.clear(); continue; }
        files.push_back({entry.path(), mt});
    }
    if (files.size() <= maxFiles_) return;
    std::sort(files.begin(), files.end(), [](const EntryInfo& a, const EntryInfo& b) {
        return a.mtime > b.mtime;
    });
    for (size_t i = maxFiles_; i < files.size(); ++i) {
        std::filesystem::remove(files[i].path, ec);
        ec.clear();
    }
}

} // namespace derivean::app
