#include "Arguments.hpp"
#include "ForensicCommon.hpp"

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

const char* regimeName(tectonics::TectonicRegime r) noexcept {
    switch (r) {
        case tectonics::TectonicRegime::Oceanic: return "Oceanic";
        case tectonics::TectonicRegime::StableInterior: return "StableInterior";
        case tectonics::TectonicRegime::PassiveMargin: return "PassiveMargin";
        case tectonics::TectonicRegime::ActiveRift: return "ActiveRift";
        case tectonics::TectonicRegime::VolcanicArc: return "VolcanicArc";
        case tectonics::TectonicRegime::CollisionalOrogen: return "CollisionalOrogen";
        case tectonics::TectonicRegime::TransformBelt: return "TransformBelt";
    }
    return "Unknown";
}

const char* lithologyName(tectonics::StratigraphicLithology l) noexcept {
    switch (l) {
        case tectonics::StratigraphicLithology::Limestone: return "Limestone";
        case tectonics::StratigraphicLithology::Mudstone: return "Mudstone";
        case tectonics::StratigraphicLithology::Sandstone: return "Sandstone";
        case tectonics::StratigraphicLithology::Conglomerate: return "Conglomerate";
        case tectonics::StratigraphicLithology::Evaporite: return "Evaporite";
        case tectonics::StratigraphicLithology::VolcanicBasalt: return "VolcanicBasalt";
        case tectonics::StratigraphicLithology::VolcanicFelsic: return "VolcanicFelsic";
        case tectonics::StratigraphicLithology::Hornfels: return "Hornfels";
        case tectonics::StratigraphicLithology::Metamorphic: return "Metamorphic";
    }
    return "Unknown";
}

struct RingSummary {
    int count{};
    double minElevM{1e30};
    double meanElevM{};
    double maxElevM{-1e30};
    double maxFelsicKm{};
    double maxBasaltKm{};
    double maxStrainPerS{};
    double spikeDevM{};
    int nyquistFlips{};
};

RingSummary summarizeNeighborhood(const planet::Planet& p, int centerCell, int rings) {
    RingSummary r{};
    if (!p.grid || centerCell < 0 || centerCell >= p.grid->cells) return r;
    const grid::IcoGrid& g = *p.grid;
    std::set<int> visited{centerCell};
    std::vector<int> frontier{centerCell};
    std::vector<int> neighbors;
    for (int depth = 0; depth < rings; ++depth) {
        std::vector<int> next;
        for (int c : frontier) {
            const uint8_t deg = g.degree[size_t(c)];
            for (uint8_t k = 0; k < deg; ++k) {
                const int nb = g.neighbors[size_t(c)][k];
                if (nb >= 0 && visited.insert(nb).second) {
                    next.push_back(nb);
                    neighbors.push_back(nb);
                }
            }
        }
        frontier = std::move(next);
    }
    if (neighbors.empty()) { r.minElevM = 0.0; r.maxElevM = 0.0; return r; }
    double sumElev = 0.0;
    for (int nb : neighbors) {
        const auto s = sampleCellForensic(p, nb);
        r.minElevM = std::min(r.minElevM, s.elevationM);
        r.maxElevM = std::max(r.maxElevM, s.elevationM);
        r.maxFelsicKm = std::max(r.maxFelsicKm, s.felsicKm);
        r.maxBasaltKm = std::max(r.maxBasaltKm, s.basaltKm);
        r.maxStrainPerS = std::max(r.maxStrainPerS, s.strainRatePerS);
        sumElev += s.elevationM;
    }
    r.count = int(neighbors.size());
    r.meanElevM = sumElev / double(r.count);
    const double centerElev = double(p.topography.elevation[size_t(centerCell)]);
    r.spikeDevM = centerElev - r.meanElevM;

    const double centerSign = r.spikeDevM > 250.0 ? 1.0 : (r.spikeDevM < -250.0 ? -1.0 : 0.0);
    if (centerSign != 0.0) {
        for (int nb : neighbors) {
            const double nbElev = double(p.topography.elevation[size_t(nb)]);
            const double nbDev = nbElev - r.meanElevM;
            const double nbSign = nbDev > 250.0 ? 1.0 : (nbDev < -250.0 ? -1.0 : 0.0);
            if (nbSign != 0.0 && nbSign == -centerSign) ++r.nyquistFlips;
        }
    }
    return r;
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
    const double targetAge = args.number("age", 4.6e9);
    const double filterMeters = args.number("filter-m", 0.0);
    const int workerCount = std::max(1, int(args.number("workers", 4)));
    core::Workers workers(workerCount);

    std::string err;
    auto loaded = resolvePlanetForForensics(args, targetAge, &workers, err);
    if (!loaded) {
        std::fprintf(stderr, "probe error: %s\n", err.c_str());
        return 1;
    }
    planet::Planet& planet = loaded->planet;
    const bool shouldAdvance = !args.has("no-advance") && (!explicitCkpt || hasExplicitAge);
    if (shouldAdvance && planet.time + 1.0 < targetAge) {
        planet::advanceGeology(planet, targetAge, &workers);
    }
    if (const std::string savePath = args.text("save-checkpoint", ""); !savePath.empty()) {
        writeBytes(savePath, planet::serializePlanet(planet));
    }
    if (!args.has("no-publish")) {
        planet::publishPlanetSurface(planet, &workers);
    }

    const geometry::Vec3 u = latLonToUnit(latDeg, lonDeg);
    int32_t hint = -1;
    terrain::TerrainBreakdown bd{};
    const terrain::TerrainColumn col = terrain::sampleTerrain(
        planet::planetTerrainContext(planet), u, &hint, filterMeters, &bd);
    const int cell = bd.dominantCell;
    const auto cellSample = sampleCellForensic(planet, cell);
    const auto ring1 = summarizeNeighborhood(planet, cell, 1);
    const auto ring2 = summarizeNeighborhood(planet, cell, 2);
    const auto cons = measureConservation(planet);
    const double layerSumM = bd.macroElevationM + bd.landformDFelsicM + bd.landformDBasaltM
                           + bd.landformDCoverM + bd.impactOffsetM + bd.glacierIceM + bd.volcanicDepositOffsetM;
    const double sumErrM = std::abs(layerSumM - bd.finalGroundM);
    const double flexureDynOffsetM = bd.hasColumnLoad ? (bd.macroElevationM - bd.columnLoadAiryM) : 0.0;

    if (const std::string outDir = args.text("out-dir", ""); !outDir.empty()) {
        writeLocalFieldCrops(planet, u, args.number("radius-km", 1500.0), outDir);
    }

    const bool hasFabric = cell >= 0 && size_t(cell) < planet.tectonics.fabric.cells.size();
    int nearbyFaults = 0;
    if (hasFabric && size_t(cell) + 1 < planet.tectonics.fabric.faultCellOffsets.size()) {
        nearbyFaults = int(planet.tectonics.fabric.faultCellOffsets[size_t(cell) + 1]
                         - planet.tectonics.fabric.faultCellOffsets[size_t(cell)]);
    }

    if (args.has("json")) {
        std::printf("{\n");
        std::printf("  \"source\": \"%s\",\n", jsonEscape(loaded->sourcePath).c_str());
        std::printf("  \"stalePhysics\": %s,\n", loaded->stalePhysicsLoaded ? "true" : "false");
        std::printf("  \"seed\": %llu,\n", static_cast<unsigned long long>(planet.seed));
        std::printf("  \"ageYears\": %.6g,\n", safeJsonNum(planet.time));
        std::printf("  \"target\": {\"latDeg\": %.4f, \"lonDeg\": %.4f, \"cell\": %d},\n", safeJsonNum(latDeg), safeJsonNum(lonDeg), cell);
        std::printf("  \"conservation\": {\"rock\": %.3e, \"water\": %.3e, \"carbon\": %.3e, \"calcium\": %.3e},\n",
                    safeJsonNum(cons.rock), safeJsonNum(cons.water), safeJsonNum(cons.carbon), safeJsonNum(cons.calcium));
        std::printf("  \"cell\": {\"elevM\": %.2f, \"seaLevelM\": %.2f, \"elevAslM\": %.2f, \"oceanWet\": %s, "
                    "\"felsicKm\": %.3f, \"basaltKm\": %.3f, \"sedimentKm\": %.3f, \"basaltSedKm\": %.3f, "
                    "\"magmaticKm\": %.3f, \"alteredKm\": %.3f, \"iceM\": %.2f, \"lidKm\": %.2f, "
                    "\"speedCmYr\": %.3f, \"divPerYr\": %.3e, \"strainPerS\": %.3e, \"damage\": %.4f, "
                    "\"arcSupplyKm\": %.3f, \"mantleTempK\": %.1f, \"dynamicTopoM\": %.2f, \"landformReliefM\": %.2f},\n",
                    safeJsonNum(cellSample.elevationM), safeJsonNum(cellSample.seaLevelM), safeJsonNum(cellSample.elevAslM), cellSample.oceanWet ? "true" : "false",
                    safeJsonNum(cellSample.felsicKm), safeJsonNum(cellSample.basaltKm), safeJsonNum(cellSample.sedimentKm), safeJsonNum(cellSample.basaltSedimentKm),
                    safeJsonNum(cellSample.magmaticKm), safeJsonNum(cellSample.alteredKm), safeJsonNum(cellSample.iceM), safeJsonNum(cellSample.lidM * 1e-3),
                    safeJsonNum(cellSample.speedCmYr), safeJsonNum(cellSample.divergencePerYr), safeJsonNum(cellSample.strainRatePerS), safeJsonNum(cellSample.damage),
                    safeJsonNum(cellSample.arcSupply), safeJsonNum(cellSample.mantleTempK), safeJsonNum(cellSample.dynamicTopoM), safeJsonNum(cellSample.landformReliefM));
        std::printf("  \"terrainBreakdown\": {\"macroElevM\": %.2f, \"compactedSedM\": %.2f, \"lfDFelsicM\": %.2f, "
                    "\"lfDBasaltM\": %.2f, \"lfDCoverM\": %.2f, \"impactOffsetM\": %.2f, \"glacierIceM\": %.2f, "
                    "\"volcanicOffsetM\": %.2f, \"riverDepthM\": %.2f, \"finalGroundM\": %.2f, \"sumErrM\": %.3e, "
                    "\"airyM\": %.2f, \"flexureDynOffsetM\": %.2f, \"basaltDensityKgM3\": %.1f, \"continental\": %s},\n",
                    safeJsonNum(bd.macroElevationM), safeJsonNum(bd.compactedSedimentM), safeJsonNum(bd.landformDFelsicM), safeJsonNum(bd.landformDBasaltM), safeJsonNum(bd.landformDCoverM),
                    safeJsonNum(bd.impactOffsetM), safeJsonNum(bd.glacierIceM), safeJsonNum(bd.volcanicDepositOffsetM), safeJsonNum(bd.riverDepthM), safeJsonNum(bd.finalGroundM), safeJsonNum(sumErrM),
                    safeJsonNum(bd.columnLoadAiryM), safeJsonNum(flexureDynOffsetM), safeJsonNum(bd.columnLoadBasaltDensityKgM3),
                    bd.columnLoadContinental ? "true" : "false");
        std::printf("  \"ring1\": {\"count\": %d, \"minElevM\": %.2f, \"meanElevM\": %.2f, \"maxElevM\": %.2f, "
                    "\"spikeDevM\": %.2f, \"nyquistFlips\": %d, \"maxFelsicKm\": %.2f, \"maxStrainPerS\": %.3e},\n",
                    ring1.count, safeJsonNum(ring1.minElevM), safeJsonNum(ring1.meanElevM), safeJsonNum(ring1.maxElevM),
                    safeJsonNum(ring1.spikeDevM), ring1.nyquistFlips, safeJsonNum(ring1.maxFelsicKm), safeJsonNum(ring1.maxStrainPerS));
        std::printf("  \"ring2\": {\"count\": %d, \"minElevM\": %.2f, \"meanElevM\": %.2f, \"maxElevM\": %.2f, "
                    "\"spikeDevM\": %.2f, \"maxFelsicKm\": %.2f},\n",
                    ring2.count, safeJsonNum(ring2.minElevM), safeJsonNum(ring2.meanElevM), safeJsonNum(ring2.maxElevM),
                    safeJsonNum(ring2.spikeDevM), safeJsonNum(ring2.maxFelsicKm));
        std::printf("  \"nearbyFaults\": %d,\n", nearbyFaults);
        std::printf("  \"strataCount\": %u\n", unsigned(col.strataCount));
        std::printf("}\n");
        return 0;
    }

    std::printf("=== TERRA PROBE ===\n");
    std::printf("source=%s%s seed=%llu age=%.4f Gyr (%.0f yr) at=(%.4f, %.4f) cell=%d\n",
                loaded->sourcePath.c_str(), loaded->stalePhysicsLoaded ? " [STALE-PHYSICS]" : "",
                static_cast<unsigned long long>(planet.seed), planet.time * 1e-9, planet.time, latDeg, lonDeg, cell);
    std::printf("global: seaLevel=%.1f m surfaceK=%.1f K co2=%.4g bar magmaClosed=%d snowball=%d\n",
                planet.ocean.seaLevel, planet.climate.surfaceKelvin, planet.state.co2Bar,
                int(planet.state.magmaOceanClosed), int(planet.state.snowballActive));
    std::printf("conservation: rock=%.2e water=%.2e carbon=%.2e calcium=%.2e\n",
                cons.rock, cons.water, cons.carbon, cons.calcium);
    std::printf("\n[Cell Anatomy]\n");
    std::printf("  elev=%.1f m (ASL=%.1f m, wet=%d) | felsic=%.2f km basalt=%.2f km sed=%.2f km basSed=%.2f km magma=%.2f km altered=%.2f km\n",
                cellSample.elevationM, cellSample.elevAslM, int(cellSample.oceanWet),
                cellSample.felsicKm, cellSample.basaltKm, cellSample.sedimentKm, cellSample.basaltSedimentKm,
                cellSample.magmaticKm, cellSample.alteredKm);
    std::printf("  lid=%.1f km speed=%.2f cm/yr div=%.3e /yr strain=%.3e /s damage=%.3f arc=%.3f km mantleK=%.1f K dynTopo=%.1f m ice=%.1f m\n",
                cellSample.lidM * 1e-3, cellSample.speedCmYr, cellSample.divergencePerYr, cellSample.strainRatePerS,
                cellSample.damage, cellSample.arcSupply, cellSample.mantleTempK, cellSample.dynamicTopoM, cellSample.iceM);
    std::printf("\n[TerrainColumn Breakdown]\n");
    std::printf("  macroElev=%.2f m -> lf(dFelsic=%+.2f, dBasalt=%+.2f, dCover=%+.2f) impact=%+.2f m ice=%+.2f m volc=%+.2f m => ground=%.2f m (sumErr=%.2e m)\n",
                bd.macroElevationM, bd.landformDFelsicM, bd.landformDBasaltM, bd.landformDCoverM,
                bd.impactOffsetM, bd.glacierIceM, bd.volcanicDepositOffsetM, bd.finalGroundM, sumErrM);
    if (bd.hasColumnLoad) {
        std::printf("  buoyancy(ColumnLoad): airy=%.1f m | flexure+dynOffset=%+.1f m | crust=%.2f km | basaltRho=%.0f kg/m3 | continental=%d\n",
                    bd.columnLoadAiryM, flexureDynOffsetM, bd.columnLoadCrustM * 1e-3,
                    bd.columnLoadBasaltDensityKgM3, int(bd.columnLoadContinental));
        std::printf("  sinkingExcess: total=%.2e thermal=%.2e eclogite=%.2e kg/m2 | compactedSed=%.1f m | riverDepth=%.2f m\n",
                    bd.columnLoadExcessKgM2, bd.columnLoadThermalExcessKgM2, bd.columnLoadEclogiteExcessKgM2,
                    bd.compactedSedimentM, bd.riverDepthM);
    }
    std::printf("\n[Neighborhood]\n");
    std::printf("  1-ring(%d): min=%.1f mean=%.1f max=%.1f m | spikeDev=%+.1f m | nyquistFlips=%d | maxFelsic=%.2f km maxStrain=%.2e /s\n",
                ring1.count, ring1.minElevM, ring1.meanElevM, ring1.maxElevM,
                ring1.spikeDevM, ring1.nyquistFlips, ring1.maxFelsicKm, ring1.maxStrainPerS);
    std::printf("  2-ring(%d): min=%.1f mean=%.1f max=%.1f m | spikeDev=%+.1f m | maxFelsic=%.2f km\n",
                ring2.count, ring2.minElevM, ring2.meanElevM, ring2.maxElevM, ring2.spikeDevM, ring2.maxFelsicKm);
    if (hasFabric) {
        const auto& cf = planet.tectonics.fabric.cells[size_t(cell)];
        std::printf("\n[Geological Memory]\n");
        std::printf("  regime=%s aniso=%.3f burial=%.1f m peakBurial=%.1f m peakTemp=%.1f K exhum=%.1f m nearbyFaults=%d strata=%u\n",
                    regimeName(cf.regime), cf.anisotropy, cf.currentBurialM, cf.peakBurialM, cf.peakTempK,
                    cf.cumulativeExhumationM, nearbyFaults, unsigned(col.strataCount));
        for (uint8_t s = 0; s < col.strataCount; ++s) {
            const auto& u0 = col.strata[s];
            std::printf("    [%u] %s thick=%.1f m age=%.3f Gyr dip=%.1f deg comp=%.2f\n",
                        unsigned(s), lithologyName(u0.lithology), u0.thicknessM,
                        u0.depositionAgeYears * 1e-9, u0.beddingDipRad * kRadToDeg, u0.competence);
        }
    }
    return 0;
}
