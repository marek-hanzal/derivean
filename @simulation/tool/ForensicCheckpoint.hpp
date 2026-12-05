#pragma once

#include "Arguments.hpp"

#include "core/service/Workers.hpp"
#include "geometry/type/Vec3.hpp"
#include "planet/fn/Checkpoint.hpp"
#include "planet/fn/Planet.hpp"
#include "planet/fn/WorldSnapshot.hpp"

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <filesystem>
#include <fstream>
#include <numbers>
#include <optional>
#include <string>
#include <string_view>
#include <vector>

namespace derivean::forensic {

inline constexpr double kDegToRad = std::numbers::pi / 180.0;
inline constexpr double kRadToDeg = 180.0 / std::numbers::pi;

inline geometry::Vec3 latLonToUnit(double latDeg, double lonDeg) noexcept {
    const double lat = latDeg * kDegToRad;
    const double lon = lonDeg * kDegToRad;
    const double cl = std::cos(lat);
    return {cl * std::cos(lon), cl * std::sin(lon), std::sin(lat)};
}

inline void unitToLatLon(geometry::Vec3 u, double& latDeg, double& lonDeg) noexcept {
    const double r = geometry::length(u);
    if (r <= 1e-12) { latDeg = 0.0; lonDeg = 0.0; return; }
    const geometry::Vec3 n = u * (1.0 / r);
    latDeg = std::asin(std::clamp(n.z, -1.0, 1.0)) * kRadToDeg;
    lonDeg = std::atan2(n.y, n.x) * kRadToDeg;
}

inline std::string jsonEscape(std::string_view s) {
    std::string out;
    out.reserve(s.size() + 8);
    for (unsigned char c : s) {
        if (c == '\\') out += "\\\\";
        else if (c == '"') out += "\\\"";
        else if (c == '\n') out += "\\n";
        else if (c == '\r') out += "\\r";
        else if (c == '\t') out += "\\t";
        else if (c < 0x20) { char buf[8]; std::snprintf(buf, sizeof(buf), "\\u%04x", unsigned(c)); out += buf; }
        else out.push_back(char(c));
    }
    return out;
}

inline double safeJsonNum(double v) noexcept { return std::isfinite(v) ? v : 0.0; }

inline bool parseStrictDouble(const std::string& s, double& out) noexcept {
    if (s.empty()) return false;
    char* end = nullptr;
    const double v = std::strtod(s.c_str(), &end);
    if (end == s.c_str() || *end != '\0' || !std::isfinite(v)) return false;
    out = v;
    return true;
}

inline bool parseOptionalDouble(const Arguments& args, const std::string& key, double fallback,
                                double& out, std::string& errOut) {
    if (!args.has(key)) { out = fallback; return true; }
    if (!parseStrictDouble(args.text(key, ""), out)) {
        errOut = "invalid numeric value for --" + key + ": '" + args.text(key, "") + "'";
        return false;
    }
    return true;
}

inline bool parseLatLon(const Arguments& args, double& latDeg, double& lonDeg) {
    const std::string at = args.text("at", "");
    if (!at.empty()) {
        const size_t comma = at.find(',');
        if (comma == std::string::npos || at.find(',', comma + 1) != std::string::npos) return false;
        if (!parseStrictDouble(at.substr(0, comma), latDeg) || !parseStrictDouble(at.substr(comma + 1), lonDeg)) return false;
        return latDeg >= -90.0 && latDeg <= 90.0 && lonDeg >= -360.0 && lonDeg <= 360.0;
    }
    if (args.has("lat") && !parseStrictDouble(args.text("lat", ""), latDeg)) return false;
    else if (!args.has("lat")) latDeg = 0.0;
    if (args.has("lon") && !parseStrictDouble(args.text("lon", ""), lonDeg)) return false;
    else if (!args.has("lon")) lonDeg = 0.0;
    return latDeg >= -90.0 && latDeg <= 90.0 && lonDeg >= -360.0 && lonDeg <= 360.0;
}

inline std::vector<std::string> parseCsvList(const std::string& csv) {
    std::vector<std::string> out;
    size_t pos = 0;
    while (pos < csv.size()) {
        size_t end = csv.find(',', pos);
        if (end == std::string::npos) end = csv.size();
        std::string tok = csv.substr(pos, end - pos);
        while (!tok.empty() && tok.front() == ' ') tok.erase(tok.begin());
        while (!tok.empty() && tok.back() == ' ') tok.pop_back();
        if (!tok.empty()) out.push_back(std::move(tok));
        pos = end + 1;
    }
    return out;
}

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
    if (path.has_parent_path()) std::filesystem::create_directories(path.parent_path(), ec);
    std::ofstream out(path, std::ios::binary | std::ios::trunc);
    if (!out) return false;
    out.write(reinterpret_cast<const char*>(bytes.data()), std::streamsize(bytes.size()));
    return out.good();
}

inline std::vector<std::filesystem::path> candidateCheckpointDirs(const Arguments& args, bool allowStalePhysics) {
    std::vector<std::filesystem::path> dirs;
    if (const std::string explicitDir = args.text("checkpoint-dir", ""); !explicitDir.empty()) {
        dirs.emplace_back(explicitDir);
        return dirs;
    }
    const std::string exactSub = "v" + std::to_string(planet::CheckpointSchemaVersion)
        + "_p" + std::to_string(planet::PhysicsModelVersion);
    const std::string schemaPrefix = "v" + std::to_string(planet::CheckpointSchemaVersion) + "_p";
    auto addRoot = [&](const std::filesystem::path& root) {
        std::error_code ec;
        if (!std::filesystem::exists(root, ec) || ec) return;
        const auto exact = root / exactSub;
        if (std::filesystem::exists(exact, ec) && !ec) dirs.push_back(exact);
        if (allowStalePhysics) {
            for (const auto& entry : std::filesystem::directory_iterator(root, ec)) {
                if (ec) break;
                if (!entry.is_directory(ec) || ec) { ec.clear(); continue; }
                const std::string name = entry.path().filename().string();
                if (name != exactSub && name.rfind(schemaPrefix, 0) == 0) dirs.push_back(entry.path());
            }
        }
    };
#if defined(__APPLE__)
    if (const char* home = std::getenv("HOME"); home && home[0] != '\0')
        addRoot(std::filesystem::path(home) / "Library" / "Application Support" / "DeRivean" / "DeRivean" / "checkpoints");
#elif defined(_WIN32)
    if (const char* appdata = std::getenv("APPDATA"); appdata && appdata[0] != '\0')
        addRoot(std::filesystem::path(appdata) / "DeRivean" / "DeRivean" / "checkpoints");
#else
    if (const char* home = std::getenv("HOME"); home && home[0] != '\0')
        addRoot(std::filesystem::path(home) / ".local" / "share" / "DeRivean" / "checkpoints");
#endif
    addRoot(std::filesystem::path(".out") / "checkpoints");
    return dirs;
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
    const std::string explicitCkpt = args.text("checkpoint", "");
    const auto loadOne = [&](const std::filesystem::path& path, std::optional<LoadedPlanetSource>& out) -> bool {
        std::vector<uint8_t> bytes;
        if (!readBytes(path, bytes)) { errorOut = "cannot read checkpoint: " + path.string(); return false; }
        const auto hdr = planet::peekCheckpoint(bytes);
        if (!hdr) { errorOut = "invalid checkpoint header: " + path.string(); return false; }
        if (!allowStale && hdr->physicsModelVersion != planet::PhysicsModelVersion) {
            errorOut = "checkpoint physicsModelVersion=" + std::to_string(hdr->physicsModelVersion)
                     + " != current " + std::to_string(planet::PhysicsModelVersion)
                     + " (pass --allow-stale-physics for CLI-only dev replay)";
            return false;
        }
        const uint32_t expectPhys = allowStale ? hdr->physicsModelVersion : planet::PhysicsModelVersion;
        const auto loaded = planet::loadCheckpoint(bytes, workers, expectPhys, std::nullopt);
        if (loaded.status != planet::CheckpointStatus::Ok || !loaded.planet) {
            errorOut = "failed to load checkpoint " + path.string() + " (status=" + std::to_string(int(loaded.status)) + ")";
            return false;
        }
        LoadedPlanetSource src;
        src.planet = std::move(*loaded.planet);
        src.sourcePath = path.string();
        src.loadedFromCheckpoint = true;
        src.stalePhysicsLoaded = hdr->physicsModelVersion != planet::PhysicsModelVersion;
        src.checkpointPhysicsVersion = hdr->physicsModelVersion;
        out = std::move(src);
        return true;
    };

    if (args.has("checkpoint")) {
        if (explicitCkpt.empty()) { errorOut = "--checkpoint requires a non-empty file path"; return std::nullopt; }
        std::optional<LoadedPlanetSource> out;
        if (!loadOne(explicitCkpt, out)) return std::nullopt;
        return out;
    }

    const uint64_t seed = args.seed();
    const grid::PlanetaryGridSpec spec = planet::productionGridSpec();
    if (!args.has("no-checkpoint")) {
        struct Cand { std::filesystem::path path; double age{}; bool exactPhys{}; };
        std::vector<Cand> cands;
        std::vector<uint8_t> hdrBuf;
        for (const auto& dir : candidateCheckpointDirs(args, allowStale)) {
            std::error_code ec;
            for (const auto& entry : std::filesystem::directory_iterator(dir, ec)) {
                if (ec) break;
                if (!entry.is_regular_file(ec) || ec) { ec.clear(); continue; }
                const auto& p = entry.path();
                if (p.extension() != ".drvc") continue;
                if (!readBytes(p, hdrBuf, planet::CheckpointHeaderBytes)) continue;
                const auto hdr = planet::peekCheckpoint(hdrBuf);
                if (!hdr || hdr->seed != seed || hdr->gridSpec != spec) continue;
                const bool exactPhys = hdr->physicsModelVersion == planet::PhysicsModelVersion;
                if (!allowStale && !exactPhys) continue;
                if (!(hdr->ageYears <= maxAgeYears + 1.0)) continue;
                cands.push_back({p, hdr->ageYears, exactPhys});
            }
        }
        std::sort(cands.begin(), cands.end(), [](const Cand& a, const Cand& b) {
            return a.exactPhys != b.exactPhys ? a.exactPhys > b.exactPhys : a.age > b.age;
        });
        for (const auto& c : cands) {
            std::optional<LoadedPlanetSource> out;
            if (loadOne(c.path, out)) return out;
        }
    }

    LoadedPlanetSource fresh;
    fresh.planet = planet::evolvePlanet(seed, 0.0, spec, workers);
    fresh.sourcePath = "fresh(seed=" + std::to_string(seed) + ")";
    return fresh;
}

} // namespace derivean::forensic
