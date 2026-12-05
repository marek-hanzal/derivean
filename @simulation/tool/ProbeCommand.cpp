#include "Arguments.hpp"
#include "ProbeFormat.hpp"

#include "planet/fn/GeologyPipeline.hpp"
#include "planet/fn/PlanetInternal.hpp"
#include "terrain/fn/Terrain.hpp"

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <set>
#include <string>
#include <vector>

using namespace derivean;
using namespace derivean::forensic;

namespace {

RingSummary summarizeCells(const planet::Planet& p, int centerCell, const std::vector<int>& cells) {
    RingSummary r{};
    if (!p.grid || cells.empty() || centerCell < 0 || centerCell >= p.grid->cells) return r;
    r.minElevM = 1e30;
    r.maxElevM = -1e30;
    double sumElev = 0.0;
    for (int nb : cells) {
        const auto s = sampleCellForensic(p, nb);
        r.minElevM = std::min(r.minElevM, s.elevationM);
        r.maxElevM = std::max(r.maxElevM, s.elevationM);
        r.maxFelsicKm = std::max(r.maxFelsicKm, s.felsicKm);
        r.maxBasaltKm = std::max(r.maxBasaltKm, s.basaltKm);
        r.maxStrainPerS = std::max(r.maxStrainPerS, s.strainRatePerS);
        sumElev += s.elevationM;
    }
    r.count = int(cells.size());
    r.meanElevM = sumElev / double(r.count);
    const double centerElev = double(p.topography.elevation[size_t(centerCell)]);
    r.spikeDevM = centerElev - r.meanElevM;
    const double centerSign = r.spikeDevM > 250.0 ? 1.0 : (r.spikeDevM < -250.0 ? -1.0 : 0.0);
    if (centerSign != 0.0) {
        for (int nb : cells) {
            const double nbDev = double(p.topography.elevation[size_t(nb)]) - r.meanElevM;
            const double nbSign = nbDev > 250.0 ? 1.0 : (nbDev < -250.0 ? -1.0 : 0.0);
            if (nbSign != 0.0 && nbSign == -centerSign) ++r.nyquistFlips;
        }
    }
    return r;
}

RingSummary summarizeRings(const planet::Planet& p, int centerCell, int rings) {
    if (!p.grid || centerCell < 0 || centerCell >= p.grid->cells) return {};
    const grid::IcoGrid& g = *p.grid;
    std::set<int> visited{centerCell};
    std::vector<int> frontier{centerCell}, neighbors;
    for (int d = 0; d < rings; ++d) {
        std::vector<int> next;
        for (int c : frontier) {
            const uint8_t deg = g.degree[size_t(c)];
            for (uint8_t k = 0; k < deg; ++k) {
                const int nb = g.neighbors[size_t(c)][k];
                if (nb >= 0 && visited.insert(nb).second) { next.push_back(nb); neighbors.push_back(nb); }
            }
        }
        frontier = std::move(next);
    }
    return summarizeCells(p, centerCell, neighbors);
}

RingSummary summarizeRadius(const planet::Planet& p, geometry::Vec3 center, int centerCell, double radiusKm) {
    if (!p.grid || centerCell < 0) return {};
    const grid::IcoGrid& g = *p.grid;
    const double cosLim = std::cos(std::clamp((radiusKm * 1000.0) / geometry::PlanetRadius, 0.0, 3.14));
    std::vector<int> patch;
    for (int i = 0; i < g.cells; ++i)
        if (geometry::dot(g.centre[size_t(i)], center) >= cosLim) patch.push_back(i);
    return summarizeCells(p, centerCell, patch);
}

} // namespace

int probeCommand(const Arguments& args) {
    if (args.has("pipeline") || args.has("mermaid")) {
        planet::GeologyPipelineConfig cfg;
        cfg.disabledProcesses = parseCsvList(args.text("disable", ""));
        const auto plan = planet::compileGeologyPipeline(cfg);
        if (!plan.valid) {
            std::fprintf(stderr, "pipeline error: %s\n", plan.error.c_str());
            return 1;
        }
        std::fputs(planet::formatGeologyPipeline(plan, args.has("mermaid")).c_str(), stdout);
        if (!args.has("at") && !args.has("lat") && !args.has("checkpoint")) return 0;
    }

    double latDeg = 0.0, lonDeg = 0.0;
    if (!parseLatLon(args, latDeg, lonDeg)) {
        std::fprintf(stderr, "usage: terra probe --at <lat,lon> [--seed N] [--age Y] [--checkpoint FILE] [--allow-stale-physics] [--json] [--out-dir DIR]\n");
        return 2;
    }

    const bool explicitCkpt = args.has("checkpoint");
    const bool hasExplicitAge = args.has("age");
    double targetAge = 4.6e9, filterMeters = 0.0, radiusKm = 1500.0, workersNum = 4.0;
    std::string err;
    if (!parseOptionalDouble(args, "age", 4.6e9, targetAge, err)
        || !parseOptionalDouble(args, "filter-m", 0.0, filterMeters, err)
        || !parseOptionalDouble(args, "radius-km", 1500.0, radiusKm, err)
        || !parseOptionalDouble(args, "workers", 4.0, workersNum, err)) {
        std::fprintf(stderr, "probe error: %s\n", err.c_str());
        return 2;
    }
    if (targetAge < 0.0 || filterMeters < 0.0 || radiusKm <= 0.0 || workersNum < 1.0) {
        std::fprintf(stderr, "probe error: numeric arguments out of range\n");
        return 2;
    }
    const int workerCount = std::max(1, int(workersNum));
    core::Workers workers(workerCount);

    auto loaded = resolvePlanetForForensics(args, targetAge, &workers, err);
    if (!loaded) {
        std::fprintf(stderr, "probe error: %s\n", err.c_str());
        return 1;
    }
    planet::Planet& planet = loaded->planet;
    if (hasExplicitAge && planet.time > targetAge + 1.0) {
        std::fprintf(stderr, "probe error: checkpoint age %.6g yr exceeds requested --age %.6g yr\n", planet.time, targetAge);
        return 1;
    }
    const double requestedAge = (!explicitCkpt || hasExplicitAge) ? targetAge : planet.time;
    const bool shouldAdvance = !args.has("no-advance") && (!explicitCkpt || hasExplicitAge);
    const bool exactHit = !shouldAdvance || !(planet.time + 1.0 < targetAge);
    bool completed = true;
    bool changed = false;
    double elapsedYears = 0.0;
    std::string haltReason;
    if (!exactHit) {
        changed = planet::advanceGeology(planet, targetAge, &workers, {}, nullptr, &elapsedYears);
        if (!planet.lastGeologyStatus.committed && planet.lastGeologyStatus.reason != planet::GeologyFailureReason::None) {
            completed = false;
            haltReason = planet::geologyFailureReasonLabel(planet.lastGeologyStatus.reason);
        }
    }
    if (!args.has("no-publish")) {
        // Share the exact publish policy with seekPlanet and WorldLoader: preserve genuine
        // epoch-matched published surfaces, keep inter-step pendingYears on zero-commit forward
        // seeks (resetting only on exactHit), publish stale/raw cadence checkpoints, and keep
        // SST thermal memory on short forward seeks.
        planet::publishSurfaceForSeek(planet, changed, elapsedYears, exactHit, &workers);
    }
    if (completed) {
        if (const std::string savePath = args.text("save-checkpoint", ""); !savePath.empty()) {
            // Retain the stale source physics identity so normal game/CLI loaders reject hybrid
            // stale-physics exports while --allow-stale-physics dev replays can reopen them.
            const uint32_t savePhysVer = loaded->stalePhysicsLoaded
                ? loaded->checkpointPhysicsVersion : planet::PhysicsModelVersion;
            if (!writeBytes(savePath, planet::serializePlanet(planet, savePhysVer))) {
                std::fprintf(stderr, "probe error: failed to write checkpoint '%s'\n", savePath.c_str());
                return 1;
            }
            if (loaded->stalePhysicsLoaded) {
                std::fprintf(stderr, "probe note: preserved stale physicsModelVersion=%u on saved checkpoint '%s' (rejected by normal loader)\n",
                             savePhysVer, savePath.c_str());
            }
        }
    }

    const geometry::Vec3 u = latLonToUnit(latDeg, lonDeg);
    int32_t hint = -1;
    terrain::TerrainBreakdown bd{};
    const terrain::TerrainColumn col = terrain::sampleTerrain(
        planet::planetTerrainContext(planet), u, &hint, filterMeters, &bd);
    const int cell = bd.dominantCell;
    const auto cellSample = sampleCellForensic(planet, cell, u);
    const auto ring1 = summarizeRings(planet, cell, 1);
    const auto ring2 = summarizeRings(planet, cell, 2);
    const auto radiusPatch = summarizeRadius(planet, u, cell, radiusKm);
    const auto cons = measureConservation(planet);
    const double layerSumM = bd.macroElevationM + bd.landformDFelsicM + bd.landformDBasaltM
                           + bd.landformDCoverM + bd.impactOffsetM + bd.glacierIceM + bd.volcanicDepositOffsetM;
    const double sumErrM = std::abs(layerSumM - bd.finalGroundM);
    const double residualYears = std::max(0.0, requestedAge - planet.time);

    if (const std::string outDir = args.text("out-dir", ""); !outDir.empty()) {
        writeLocalFieldCrops(planet, u, radiusKm, outDir);
    }
    int nearbyFaults = 0;
    if (cell >= 0 && size_t(cell) + 1 < planet.tectonics.fabric.faultCellOffsets.size()) {
        nearbyFaults = int(planet.tectonics.fabric.faultCellOffsets[size_t(cell) + 1]
                         - planet.tectonics.fabric.faultCellOffsets[size_t(cell)]);
    }

    const ProbeReport report{
        *loaded, planet, col, bd, cellSample, ring1, ring2, radiusPatch, cons,
        latDeg, lonDeg, radiusKm, requestedAge, residualYears, sumErrM, completed, haltReason, nearbyFaults,
    };
    if (args.has("json")) printProbeJson(report);
    else printProbeText(report);
    return completed ? 0 : 1;
}
