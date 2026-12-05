#pragma once

#include "Arguments.hpp"
#include "Png.hpp"

#include "astronomy/constant/Sky.hpp"
#include "carbon/fn/Carbon.hpp"
#include "core/service/Workers.hpp"
#include "geometry/constant/Sphere.hpp"
#include "grid/fn/IcoGrid.hpp"
#include "landform/fn/LandformSample.hpp"
#include "ocean/constant/SeaLevel.hpp"
#include "planet/fn/Checkpoint.hpp"
#include "planet/fn/DeepEarthContext.hpp"
#include "planet/fn/Planet.hpp"
#include "planet/fn/PlanetWater.hpp"
#include "planet/fn/SurfaceContext.hpp"
#include "planet/fn/WorldSnapshot.hpp"
#include "tectonics/fn/Crust.hpp"

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <filesystem>
#include <fstream>
#include <numbers>
#include <optional>
#include <sstream>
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
        switch (c) {
            case '\\': out += "\\\\"; break;
            case '"': out += "\\\""; break;
            case '\n': out += "\\n"; break;
            case '\r': out += "\\r"; break;
            case '\t': out += "\\t"; break;
            default:
                if (c < 0x20) {
                    char buf[8];
                    std::snprintf(buf, sizeof(buf), "\\u%04x", unsigned(c));
                    out += buf;
                } else {
                    out.push_back(char(c));
                }
                break;
        }
    }
    return out;
}

inline double safeJsonNum(double v) noexcept {
    return std::isfinite(v) ? v : 0.0;
}

inline bool parseStrictDouble(const std::string& s, double& out) noexcept {
    if (s.empty()) return false;
    char* end = nullptr;
    const double v = std::strtod(s.c_str(), &end);
    if (end == s.c_str() || *end != '\0' || !std::isfinite(v)) return false;
    out = v;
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
    const std::string explicitDir = args.text("checkpoint-dir", "");
    if (!explicitDir.empty()) {
        dirs.emplace_back(explicitDir);
        return dirs;
    }
    const std::string exactSub = "v" + std::to_string(planet::CheckpointSchemaVersion)
        + "_p" + std::to_string(planet::PhysicsModelVersion);
    const std::string schemaPrefix = "v" + std::to_string(planet::CheckpointSchemaVersion) + "_p";

    auto addRoot = [&](const std::filesystem::path& ckptRoot) {
        std::error_code ec;
        if (!std::filesystem::exists(ckptRoot, ec) || ec) return;
        const auto exact = ckptRoot / exactSub;
        if (std::filesystem::exists(exact, ec) && !ec) dirs.push_back(exact);
        if (allowStalePhysics) {
            for (const auto& entry : std::filesystem::directory_iterator(ckptRoot, ec)) {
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

inline std::optional<LoadedPlanetSource> resolvePlanetForForensics(const Arguments& args,
                                                                   double maxAgeYears,
                                                                   core::Workers* workers,
                                                                   std::string& errorOut) {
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

    if (!explicitCkpt.empty()) {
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
                if (!hdr) continue;
                if (hdr->seed != seed || hdr->gridSpec != spec) continue;
                const bool exactPhys = hdr->physicsModelVersion == planet::PhysicsModelVersion;
                if (!allowStale && !exactPhys) continue;
                if (hdr->ageYears > maxAgeYears + 1.0) continue;
                cands.push_back({p, hdr->ageYears, exactPhys});
            }
        }
        std::sort(cands.begin(), cands.end(), [](const Cand& a, const Cand& b) {
            if (a.exactPhys != b.exactPhys) return a.exactPhys > b.exactPhys;
            return a.age > b.age;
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

struct ConservationErrors {
    double rock{};
    double water{};
    double carbon{};
    double calcium{};
    double maxErr() const noexcept { return std::max({rock, water, carbon, calcium}); }
};

inline ConservationErrors measureConservation(const planet::Planet& p) {
    const auto cv = planet::planetCarbonView(p);
    return {
        tectonics::rockBudgetError(planet::planetRockBudgetInput(p)),
        planet::waterBudgetError(p),
        carbon::carbonBudgetError(cv),
        carbon::calciumBudgetError(cv),
    };
}

struct CellForensicSample {
    int cell{-1};
    double elevationM{};
    double seaLevelM{};
    double elevAslM{};
    double felsicKm{};
    double basaltKm{};
    double sedimentKm{};
    double basaltSedimentKm{};
    double magmaticKm{};
    double alteredKm{};
    double iceM{};
    double freshwaterM{};
    double marineM{};
    double lidM{};
    double speedCmYr{};
    double divergencePerYr{};
    double strainRatePerS{};
    double damage{};
    double arcSupply{};
    double mantleTempK{};
    double dynamicTopoM{};
    double landformReliefM{};
    bool oceanWet{false};
};

inline CellForensicSample sampleCellForensic(const planet::Planet& p, int cell) {
    CellForensicSample s{};
    if (!p.grid || cell < 0 || cell >= p.grid->cells) return s;
    const size_t i = size_t(cell);
    const double area = p.grid->area[i];
    const double invAreaKm = area > 0.0 ? (1.0 / (area * 1000.0)) : 0.0;
    const double invAreaM = area > 0.0 ? (1.0 / area) : 0.0;
    s.cell = cell;
    s.elevationM = i < p.topography.elevation.size() ? double(p.topography.elevation[i]) : 0.0;
    s.seaLevelM = p.ocean.seaLevel;
    const bool hasOcean = p.ocean.surfaceWater > 0.0 && p.ocean.seaLevel > ocean::DryWaterLevel * 0.5;
    s.elevAslM = hasOcean ? (s.elevationM - p.ocean.seaLevel) : s.elevationM;
    s.oceanWet = hasOcean && i < p.ocean.oceanWet.size() && p.ocean.oceanWet[i] != 0;
    if (i < p.crust.felsic.size()) s.felsicKm = p.crust.felsic[i] * invAreaKm;
    if (i < p.crust.basalt.size()) s.basaltKm = p.crust.basalt[i] * invAreaKm;
    if (i < p.crust.sediment.size()) s.sedimentKm = p.crust.sediment[i] * invAreaKm;
    if (i < p.crust.basaltSediment.size()) s.basaltSedimentKm = p.crust.basaltSediment[i] * invAreaKm;
    if (i < p.crust.magmaticCrust.size()) {
        const auto& m = p.crust.magmaticCrust[i];
        s.magmaticKm = (m.intrusion.volume + m.felsic.volume + m.lava.volume) * invAreaKm;
    }
    if (i < p.crust.alteredCrust.size()) {
        const auto& a = p.crust.alteredCrust[i];
        s.alteredKm = (tectonics::granuliteVolume(a.granulite) + tectonics::residueVolume(a.residue)) * invAreaKm;
    }
    if (i < p.ice.thicknessM.size()) s.iceM = p.ice.thicknessM[i];
    if (i < p.hydrology.freshwaterCellM3.size()) s.freshwaterM = p.hydrology.freshwaterCellM3[i] * invAreaM;
    if (i < p.ocean.marineCellM3.size()) s.marineM = p.ocean.marineCellM3[i] * invAreaM;
    if (i < p.lid.solidLid.size()) s.lidM = double(p.lid.solidLid[i]);
    if (i < p.lid.velocity.size()) s.speedCmYr = geometry::length(p.lid.velocity[i]) * 100.0;
    if (i < p.lid.divergence.size()) s.divergencePerYr = double(p.lid.divergence[i]);
    if (i < p.lid.strainRate.size()) s.strainRatePerS = double(p.lid.strainRate[i]) / astronomy::JulianYear;
    if (i < p.tectonics.damage.size()) s.damage = double(p.tectonics.damage[i]);
    if (i < p.tectonics.arcSupply.size()) {
        const auto& arc = p.tectonics.arcSupply[i];
        s.arcSupply = arc.basalt * invAreaKm;
    }
    if (i < p.mantleTemp.size()) s.mantleTempK = double(p.mantleTemp[i]);
    if (i < p.mantle.dynamicTopographyM.size()) s.dynamicTopoM = double(p.mantle.dynamicTopographyM[i]);
    if (p.landform) {
        const auto tri = grid::locateTriangleUnit(*p.grid, p.grid->centre[i], cell);
        const auto lf = landform::sampleLandformLayers(*p.landform, tri);
        s.landformReliefM = double(lf[0]) + double(lf[1]) + double(lf[2]) + double(lf[3]);
    }
    return s;
}

inline void writeLocalFieldCrops(const planet::Planet& p, geometry::Vec3 center,
                                 double radiusKm, const std::string& outDir) {
    if (!p.grid || outDir.empty()) return;
    std::error_code ec;
    std::filesystem::create_directories(outDir, ec);
    constexpr int S = 160;
    const geometry::Vec3 up = geometry::normalized(center);
    const geometry::Vec3 ref = std::abs(up.z) < 0.9 ? geometry::Vec3{0, 0, 1} : geometry::Vec3{1, 0, 0};
    const geometry::Vec3 east = geometry::normalized(geometry::cross(ref, up));
    const geometry::Vec3 north = geometry::cross(up, east);
    const double spanM = std::max(100.0, radiusKm) * 1000.0;
    const grid::IcoGrid& g = *p.grid;
    const bool hasOcean = p.ocean.surfaceWater > 0.0 && p.ocean.seaLevel > ocean::DryWaterLevel * 0.5;

    std::vector<uint8_t> elevImg(size_t(S) * S * 3, 0);
    std::vector<uint8_t> felsicImg(size_t(S) * S * 3, 0);
    std::vector<uint8_t> strainImg(size_t(S) * S * 3, 0);
    std::vector<uint8_t> lfImg(size_t(S) * S * 3, 0);
    int32_t hint = -1;
    for (int y = 0; y < S; ++y) {
        const double ny = (0.5 - (double(y) + 0.5) / double(S)) * 2.0 * spanM;
        for (int x = 0; x < S; ++x) {
            const double ex = ((double(x) + 0.5) / double(S) - 0.5) * 2.0 * spanM;
            const geometry::Vec3 u = geometry::normalized(up * geometry::PlanetRadius + east * ex + north * ny);
            int32_t coarseFace = -1;
            const auto tri = grid::locateTriangleUnit(g, u, hint, &coarseFace);
            hint = tri.v[0];
            const int cell = tri.v[tri.w[1] > tri.w[0] ? (tri.w[2] > tri.w[1] ? 2 : 1) : (tri.w[2] > tri.w[0] ? 2 : 0)];
            const size_t px = (size_t(y) * S + size_t(x)) * 3;
            const bool cross = (std::abs(x - S / 2) <= 1 && std::abs(y - S / 2) <= 6)
                            || (std::abs(y - S / 2) <= 1 && std::abs(x - S / 2) <= 6);
            auto put = [&](std::vector<uint8_t>& buf, uint8_t r, uint8_t gg, uint8_t b) {
                if (cross) { buf[px] = 255; buf[px + 1] = 40; buf[px + 2] = 40; }
                else { buf[px] = r; buf[px + 1] = gg; buf[px + 2] = b; }
            };
            const bool wet = hasOcean && size_t(cell) < p.ocean.oceanWet.size() && p.ocean.oceanWet[size_t(cell)] != 0;
            const double rel = double(p.topography.elevation[size_t(cell)]) - (hasOcean ? p.ocean.seaLevel : -4000.0);
            if (wet) {
                const double t = std::clamp(-rel / 6000.0, 0.0, 1.0);
                put(elevImg, uint8_t(30 * (1.0 - t)), uint8_t(110 * (1.0 - 0.7 * t)), uint8_t(200 - 110 * t));
            } else {
                const double t = std::clamp(rel / 4000.0, 0.0, 1.0);
                put(elevImg, uint8_t(60 + 185 * t), uint8_t(145 + 75 * t - 60 * t * t), uint8_t(55 + 140 * t * t));
            }
            const double fKm = size_t(cell) < p.crust.felsic.size()
                ? (p.crust.felsic[size_t(cell)] / g.area[size_t(cell)]) / 1000.0 : 0.0;
            const double ft = std::clamp(fKm / 40.0, 0.0, 1.0);
            put(felsicImg, uint8_t(20 + 235 * ft), uint8_t(25 + 180 * std::sqrt(ft)), uint8_t(45 + 60 * (1.0 - ft)));
            const double strainRaw = size_t(cell) < p.lid.strainRate.size() ? double(p.lid.strainRate[size_t(cell)]) : 0.0;
            const double st = std::clamp(std::log10(std::max(1e-18, strainRaw / astronomy::JulianYear) + 1e-19) + 18.0, 0.0, 4.0) / 4.0;
            put(strainImg, uint8_t(255 * st), uint8_t(220 * st * (1.0 - 0.5 * st)), uint8_t(120 * (1.0 - st)));
            double lfr = 0.0;
            if (p.landform) {
                const auto lf = landform::sampleLandformLayers(*p.landform, tri, coarseFace);
                lfr = double(lf[0]) + double(lf[1]) + double(lf[2]) + double(lf[3]);
            }
            const double lt = std::clamp(0.5 + lfr / 2000.0, 0.0, 1.0);
            put(lfImg, uint8_t(255 * lt), uint8_t(255 * (1.0 - std::abs(2.0 * lt - 1.0))), uint8_t(255 * (1.0 - lt)));
        }
    }
    const std::filesystem::path dir(outDir);
    derivean::tool::writePng((dir / "probe_elev.png").string(), S, S, elevImg);
    derivean::tool::writePng((dir / "probe_felsic.png").string(), S, S, felsicImg);
    derivean::tool::writePng((dir / "probe_strain.png").string(), S, S, strainImg);
    derivean::tool::writePng((dir / "probe_landform.png").string(), S, S, lfImg);
}

} // namespace derivean::forensic
