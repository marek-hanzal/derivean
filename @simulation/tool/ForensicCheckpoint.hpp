#pragma once

#include "ForensicArgs.hpp"

#include "core/service/Workers.hpp"
#include "planet/fn/Checkpoint.hpp"
#include "planet/fn/Planet.hpp"
#include "planet/fn/WorldSnapshot.hpp"

#include <algorithm>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <filesystem>
#include <fstream>
#include <optional>
#include <set>
#include <string>
#include <string_view>
#include <vector>

namespace derivean::forensic {

inline bool readBytes(const std::filesystem::path& path, std::vector<uint8_t>& out, size_t maxBytes = 0) {
    std::ifstream in(path, std::ios::binary | std::ios::ate);
    if (!in) return false;
    const std::streamoff sz = in.tellg();
    if (sz <= 0) return false;
    const size_t want = maxBytes > 0 ? std::min(size_t(sz), maxBytes) : size_t(sz);
    in.seekg(0, std::ios::beg);
    out.resize(want);
    in.read(reinterpret_cast<char*>(out.data()), std::streamsize(want));
    return in.good() && size_t(in.gcount()) == want;
}

inline bool writeBytes(const std::filesystem::path& path, const std::vector<uint8_t>& bytes) {
    std::error_code ec;
    if (std::filesystem::is_directory(path, ec) && !ec) return false;
    if (path.has_parent_path()) std::filesystem::create_directories(path.parent_path(), ec);
    const std::filesystem::path tmp = path.parent_path() / (path.filename().string() + ".tmp");
    {
        std::ofstream out(tmp, std::ios::binary | std::ios::trunc);
        if (!out) return false;
        out.write(reinterpret_cast<const char*>(bytes.data()), std::streamsize(bytes.size()));
        out.flush();
        out.close();
        if (!out || out.fail()) { std::filesystem::remove(tmp, ec); return false; }
    }
    std::filesystem::rename(tmp, path, ec);
    if (ec) { std::filesystem::remove(tmp, ec); return false; }
    return true;
}

// Reads the fixed 20-byte DRVC prefix (magic + schemaVersion + physicsVersion + seed) so CLI diagnostics
// can distinguish legacy schema upgrades (e.g. v35 -> v36) without weakening runtime strict checks.
inline bool peekRawDrvcPrefix(const std::vector<uint8_t>& bytes, uint32_t& schemaOut, uint64_t& seedOut) noexcept {
    if (bytes.size() < 20 || std::memcmp(bytes.data(), "DRVC", 4) != 0) return false;
    std::memcpy(&schemaOut, bytes.data() + 4, sizeof(uint32_t));
    std::memcpy(&seedOut, bytes.data() + 12, sizeof(uint64_t));
    return true;
}

inline std::vector<std::filesystem::path> checkpointRoots(const Arguments& args) {
    std::vector<std::filesystem::path> roots;
    if (const std::string explicitDir = args.text("checkpoint-dir", ""); !explicitDir.empty()) {
        roots.emplace_back(explicitDir);
        return roots;
    }
#if defined(__APPLE__)
    if (const char* home = std::getenv("HOME"); home && home[0] != '\0')
        roots.push_back(std::filesystem::path(home) / "Library" / "Application Support" / "DeRivean" / "DeRivean" / "checkpoints");
#elif defined(_WIN32)
    if (const char* appdata = std::getenv("APPDATA"); appdata && appdata[0] != '\0')
        roots.push_back(std::filesystem::path(appdata) / "DeRivean" / "DeRivean" / "checkpoints");
#else
    if (const char* home = std::getenv("HOME"); home && home[0] != '\0')
        roots.push_back(std::filesystem::path(home) / ".local" / "share" / "DeRivean" / "checkpoints");
#endif
    roots.push_back(std::filesystem::path(".out") / "checkpoints");
    return roots;
}

inline void collectCheckpointDirs(const Arguments& args, bool allowStalePhysics,
                                  std::vector<std::filesystem::path>& currentDirs,
                                  std::vector<std::filesystem::path>& legacyDirs) {
    const bool explicitDir = !args.text("checkpoint-dir", "").empty();
    const std::string exactSub = "v" + std::to_string(planet::CheckpointSchemaVersion)
        + "_p" + std::to_string(planet::PhysicsModelVersion);
    const std::string schemaPrefix = "v" + std::to_string(planet::CheckpointSchemaVersion) + "_p";
    for (const auto& root : checkpointRoots(args)) {
        std::error_code ec;
        if (!std::filesystem::exists(root, ec) || ec) continue;
        if (explicitDir) currentDirs.push_back(root);
        const auto exact = root / exactSub;
        if (std::filesystem::exists(exact, ec) && !ec) currentDirs.push_back(exact);
        for (const auto& entry : std::filesystem::directory_iterator(root, ec)) {
            if (ec) break;
            if (!entry.is_directory(ec) || ec) { ec.clear(); continue; }
            const std::string name = entry.path().filename().string();
            if (name == exactSub) continue;
            if (name.rfind(schemaPrefix, 0) == 0) { if (allowStalePhysics) currentDirs.push_back(entry.path()); }
            else if (name.size() >= 4 && name[0] == 'v' && name.find("_p") != std::string::npos) legacyDirs.push_back(entry.path());
        }
    }
}

struct LoadedPlanetSource {
    planet::Planet planet;
    std::string sourcePath;
    bool loadedFromCheckpoint{false};
    bool stalePhysicsLoaded{false};
    uint32_t checkpointPhysicsVersion{planet::PhysicsModelVersion};
};

inline std::optional<LoadedPlanetSource> resolvePlanetForForensics(const Arguments& args, double maxAgeYears,
                                                                   core::Workers* workers, std::string& errorOut) {
    const bool allowStale = args.has("allow-stale-physics");
    const bool explicitFresh = args.has("fresh") || args.has("no-checkpoint");
    const std::string explicitCkpt = args.text("checkpoint", "");
    const auto loadOne = [&](const std::filesystem::path& path, std::optional<LoadedPlanetSource>& out) -> bool {
        std::vector<uint8_t> bytes;
        if (!readBytes(path, bytes)) { errorOut = "cannot read checkpoint: " + path.string(); return false; }
        const auto hdr = planet::peekCheckpoint(bytes);
        if (!hdr) {
            uint32_t rawSchema = 0; uint64_t rawSeed = 0;
            if (peekRawDrvcPrefix(bytes, rawSchema, rawSeed) && rawSchema != planet::CheckpointSchemaVersion) {
                errorOut = "checkpoint schemaVersion=" + std::to_string(rawSchema) + " != current "
                         + std::to_string(planet::CheckpointSchemaVersion) + " (" + path.string()
                         + "); refresh checkpoints or pass --fresh / --no-checkpoint to evolve from t=0";
            } else {
                errorOut = "invalid checkpoint header: " + path.string();
            }
            return false;
        }
        if (!allowStale && hdr->physicsModelVersion != planet::PhysicsModelVersion) {
            errorOut = "checkpoint physicsModelVersion=" + std::to_string(hdr->physicsModelVersion)
                     + " != current " + std::to_string(planet::PhysicsModelVersion)
                     + " (pass --allow-stale-physics for CLI-only dev replay)";
            return false;
        }
        const auto loaded = planet::loadCheckpoint(bytes, workers, allowStale ? hdr->physicsModelVersion : planet::PhysicsModelVersion, std::nullopt);
        if (loaded.status != planet::CheckpointStatus::Ok || !loaded.planet) {
            errorOut = "failed to load checkpoint " + path.string() + " (status=" + std::to_string(int(loaded.status)) + ")";
            return false;
        }
        out = LoadedPlanetSource{std::move(*loaded.planet), path.string(), true,
                                 hdr->physicsModelVersion != planet::PhysicsModelVersion, hdr->physicsModelVersion};
        return true;
    };

    if (args.has("checkpoint")) {
        if (explicitCkpt.empty()) { errorOut = "--checkpoint requires a non-empty file path"; return std::nullopt; }
        std::optional<LoadedPlanetSource> out;
        return loadOne(explicitCkpt, out) ? out : std::nullopt;
    }

    const uint64_t seed = args.seed();
    const grid::PlanetaryGridSpec spec = planet::productionGridSpec();
    if (!explicitFresh) {
        std::vector<std::filesystem::path> currentDirs, legacyDirs;
        collectCheckpointDirs(args, allowStale, currentDirs, legacyDirs);
        struct Cand { std::filesystem::path path; double age{}; bool exactPhys{}; };
        std::vector<Cand> cands;
        std::vector<uint8_t> hdrBuf;
        std::set<uint32_t> legacySchemas;
        size_t legacyCount = 0;
        const auto scanDir = [&](const std::filesystem::path& dir, bool acceptCurrent) {
            std::error_code ec;
            for (const auto& entry : std::filesystem::directory_iterator(dir, ec)) {
                if (ec) break;
                if (!entry.is_regular_file(ec) || ec) { ec.clear(); continue; }
                const auto& p = entry.path();
                if (p.extension() != ".drvc" || !readBytes(p, hdrBuf, planet::CheckpointHeaderBytes)) continue;
                if (acceptCurrent) {
                    if (const auto hdr = planet::peekCheckpoint(hdrBuf)) {
                        const bool exactPhys = hdr->physicsModelVersion == planet::PhysicsModelVersion;
                        if (hdr->seed == seed && hdr->gridSpec == spec && (allowStale || exactPhys) && hdr->ageYears <= maxAgeYears + 1.0)
                            cands.push_back({p, hdr->ageYears, exactPhys});
                        continue;
                    }
                }
                uint32_t rawSchema = 0; uint64_t rawSeed = 0;
                if (peekRawDrvcPrefix(hdrBuf, rawSchema, rawSeed) && rawSeed == seed && rawSchema != planet::CheckpointSchemaVersion) {
                    legacySchemas.insert(rawSchema); ++legacyCount;
                }
            }
        };
        for (const auto& d : currentDirs) scanDir(d, true);
        std::sort(cands.begin(), cands.end(), [](const Cand& a, const Cand& b) {
            return a.exactPhys != b.exactPhys ? a.exactPhys > b.exactPhys : a.age > b.age;
        });
        for (const auto& c : cands) { std::optional<LoadedPlanetSource> out; if (loadOne(c.path, out)) return out; }
        for (const auto& d : legacyDirs) scanDir(d, false);
        if (legacyCount > 0) {
            errorOut = "no compatible v" + std::to_string(planet::CheckpointSchemaVersion) + "_p"
                     + std::to_string(planet::PhysicsModelVersion) + " checkpoint for seed "
                     + std::to_string(seed) + " (found " + std::to_string(legacyCount) + " legacy v"
                     + std::to_string(*legacySchemas.rbegin()) + " file(s) in cache); refresh checkpoints or pass --fresh / --no-checkpoint to evolve from t=0";
            return std::nullopt;
        }
        errorOut = "no cached v" + std::to_string(planet::CheckpointSchemaVersion) + "_p"
                 + std::to_string(planet::PhysicsModelVersion) + " checkpoint for seed "
                 + std::to_string(seed) + " at <= " + std::to_string(maxAgeYears)
                 + " yr; pass --fresh (or --no-checkpoint) to explicitly evolve from t=0";
        return std::nullopt;
    }

    LoadedPlanetSource fresh;
    fresh.planet = planet::evolvePlanet(seed, 0.0, spec, workers);
    fresh.sourcePath = "fresh(seed=" + std::to_string(seed) + ")";
    return fresh;
}

} // namespace derivean::forensic
