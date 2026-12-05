#pragma once

#include "ForensicCheckpoint.hpp"
#include "ForensicSample.hpp"

#include "terrain/type/TerrainBreakdown.hpp"
#include "terrain/type/TerrainColumn.hpp"

#include <nlohmann/json.hpp>

#include <cmath>
#include <cstdio>
#include <string>
#include <vector>

namespace derivean::forensic {

inline const char* regimeName(tectonics::TectonicRegime r) noexcept {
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

inline const char* lithologyName(tectonics::StratigraphicLithology l) noexcept {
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
    double minElevM{};
    double meanElevM{};
    double maxElevM{};
    double maxFelsicKm{};
    double maxBasaltKm{};
    double maxStrainPerS{};
    double spikeDevM{};
    int nyquistFlips{};
};

struct ProbeReport {
    const LoadedPlanetSource& loaded;
    const planet::Planet& planet;
    const terrain::TerrainColumn& col;
    const terrain::TerrainBreakdown& bd;
    const CellForensicSample& cellSample;
    const RingSummary& ring1;
    const RingSummary& ring2;
    const RingSummary& radiusPatch;
    const ConservationErrors& cons;
    double latDeg{};
    double lonDeg{};
    double radiusKm{};
    double requestedAgeYears{};
    double residualYears{};
    double sumErrM{};
    bool completed{true};
    std::string haltReason;
    int nearbyFaults{};
};

inline void printProbeJson(const ProbeReport& r) {
    using json = nlohmann::ordered_json;
    const auto num = [](double v) noexcept { return std::isfinite(v) ? v : 0.0; };
    const double cellResidual = r.bd.hasColumnLoad ? (r.bd.dominantCellElevM - r.bd.columnLoadAiryM) : 0.0;
    const double triResidual = r.bd.hasColumnLoad ? (r.bd.macroElevationM - r.bd.triAiryM) : 0.0;
    const int cell = r.bd.dominantCell;
    const bool hasFabric = cell >= 0 && size_t(cell) < r.planet.tectonics.fabric.cells.size();

    json j = {
        {"status", r.completed ? "ok" : "halted"},
        {"completed", r.completed},
        {"haltReason", r.haltReason},
        {"source", r.loaded.sourcePath},
        {"stalePhysics", r.loaded.stalePhysicsLoaded},
        {"seed", r.planet.seed},
        {"requestedAgeYears", num(r.requestedAgeYears)},
        {"committedAgeYears", num(r.planet.time)},
        {"residualYears", num(r.residualYears)},
        {"target", {{"latDeg", num(r.latDeg)}, {"lonDeg", num(r.lonDeg)}, {"cell", cell}}},
        {"conservation", {{"rock", num(r.cons.rock)}, {"water", num(r.cons.water)}, {"carbon", num(r.cons.carbon)}, {"calcium", num(r.cons.calcium)}}},
        {"cell", {
            {"elevM", num(r.cellSample.elevationM)}, {"seaLevelM", num(r.cellSample.seaLevelM)},
            {"elevAslM", num(r.cellSample.elevAslM)}, {"oceanWet", r.cellSample.oceanWet},
            {"felsicKm", num(r.cellSample.felsicKm)}, {"basaltKm", num(r.cellSample.basaltKm)},
            {"sedimentKm", num(r.cellSample.sedimentKm)}, {"basaltSedKm", num(r.cellSample.basaltSedimentKm)},
            {"magmaticKm", num(r.cellSample.magmaticKm)}, {"alteredKm", num(r.cellSample.alteredKm)},
            {"iceM", num(r.cellSample.iceM)}, {"lidKm", num(r.cellSample.lidM * 1e-3)},
            {"speedCmYr", num(r.cellSample.speedCmYr)}, {"divPerYr", num(r.cellSample.divergencePerYr)},
            {"strainPerS", num(r.cellSample.strainRatePerS)}, {"damage", num(r.cellSample.damage)},
            {"arcSupplyKm", num(r.cellSample.arcSupply)}, {"mantleTempK", num(r.cellSample.mantleTempK)},
            {"dynamicTopoM", num(r.cellSample.dynamicTopoM)}, {"oceanSstK", num(r.cellSample.oceanSstK)},
            {"oceanSalinityKgM3", num(r.cellSample.oceanSalinityKgM3)},
            {"landformReliefM", num(r.cellSample.landformReliefM)}, {"channelReliefM", num(r.cellSample.channelReliefM)},
        }},
        {"terrainBreakdown", {
            {"macroElevM", num(r.bd.macroElevationM)}, {"dominantCellElevM", num(r.bd.dominantCellElevM)},
            {"compactedSedM", num(r.bd.compactedSedimentM)}, {"lfDFelsicM", num(r.bd.landformDFelsicM)},
            {"lfDBasaltM", num(r.bd.landformDBasaltM)}, {"lfDCoverM", num(r.bd.landformDCoverM)},
            {"impactOffsetM", num(r.bd.impactOffsetM)}, {"glacierIceM", num(r.bd.glacierIceM)},
            {"volcanicOffsetM", num(r.bd.volcanicDepositOffsetM)}, {"riverDepthM", num(r.bd.riverDepthM)},
            {"finalGroundM", num(r.bd.finalGroundM)}, {"sumErrM", num(r.sumErrM)},
            {"cellAiryM", num(r.bd.columnLoadAiryM)}, {"triAiryM", num(r.bd.triAiryM)},
            {"cellNonAiryResidualM", num(cellResidual)}, {"triNonAiryResidualM", num(triResidual)},
            {"basaltDensityKgM3", num(r.bd.columnLoadBasaltDensityKgM3)}, {"continental", r.bd.columnLoadContinental},
        }},
        {"ring1", {
            {"count", r.ring1.count}, {"minElevM", num(r.ring1.minElevM)}, {"meanElevM", num(r.ring1.meanElevM)},
            {"maxElevM", num(r.ring1.maxElevM)}, {"spikeDevM", num(r.ring1.spikeDevM)},
            {"nyquistFlips", r.ring1.nyquistFlips}, {"maxFelsicKm", num(r.ring1.maxFelsicKm)},
            {"maxStrainPerS", num(r.ring1.maxStrainPerS)},
        }},
        {"ring2", {
            {"count", r.ring2.count}, {"minElevM", num(r.ring2.minElevM)}, {"meanElevM", num(r.ring2.meanElevM)},
            {"maxElevM", num(r.ring2.maxElevM)}, {"spikeDevM", num(r.ring2.spikeDevM)}, {"maxFelsicKm", num(r.ring2.maxFelsicKm)},
        }},
        {"radiusPatch", {
            {"radiusKm", num(r.radiusKm)}, {"count", r.radiusPatch.count}, {"minElevM", num(r.radiusPatch.minElevM)},
            {"meanElevM", num(r.radiusPatch.meanElevM)}, {"maxElevM", num(r.radiusPatch.maxElevM)}, {"maxFelsicKm", num(r.radiusPatch.maxFelsicKm)},
        }},
        {"nearbyFaults", r.nearbyFaults},
    };
    if (hasFabric) {
        const auto& cf = r.planet.tectonics.fabric.cells[size_t(cell)];
        j["fabric"] = {
            {"regime", regimeName(cf.regime)}, {"anisotropy", num(cf.anisotropy)},
            {"burialM", num(cf.currentBurialM)}, {"peakBurialM", num(cf.peakBurialM)},
            {"peakTempK", num(cf.peakTempK)}, {"exhumM", num(cf.cumulativeExhumationM)},
        };
    }
    json strata = json::array();
    for (uint8_t s = 0; s < r.col.strataCount; ++s) {
        const auto& u0 = r.col.strata[s];
        strata.push_back({
            {"lithology", lithologyName(u0.lithology)}, {"thicknessM", num(u0.thicknessM)},
            {"ageGyr", num(u0.depositionAgeYears * 1e-9)}, {"dipDeg", num(u0.beddingDipRad * kRadToDeg)},
            {"competence", num(u0.competence)},
        });
    }
    j["strata"] = std::move(strata);
    std::puts(j.dump(2).c_str());
}

inline void printProbeText(const ProbeReport& r) {
    const double cellResidual = r.bd.hasColumnLoad ? (r.bd.dominantCellElevM - r.bd.columnLoadAiryM) : 0.0;
    const double triResidual = r.bd.hasColumnLoad ? (r.bd.macroElevationM - r.bd.triAiryM) : 0.0;
    const int cell = r.bd.dominantCell;
    const bool hasFabric = cell >= 0 && size_t(cell) < r.planet.tectonics.fabric.cells.size();
    std::printf("=== TERRA PROBE ===\n");
    std::printf("status=%s%s source=%s%s seed=%llu age=%.6f Gyr (req=%.6f Gyr, residual=%.0f yr) at=(%.6f, %.6f) cell=%d\n",
                r.completed ? "ok" : "halted", r.haltReason.empty() ? "" : ("(" + r.haltReason + ")").c_str(),
                r.loaded.sourcePath.c_str(), r.loaded.stalePhysicsLoaded ? " [STALE-PHYSICS]" : "",
                static_cast<unsigned long long>(r.planet.seed), r.planet.time * 1e-9, r.requestedAgeYears * 1e-9,
                r.residualYears, r.latDeg, r.lonDeg, cell);
    std::printf("global: seaLevel=%.1f m surfaceK=%.1f K co2=%.4g bar magmaClosed=%d snowball=%d\n",
                r.planet.ocean.seaLevel, r.planet.climate.surfaceKelvin, r.planet.state.co2Bar,
                int(r.planet.state.magmaOceanClosed), int(r.planet.state.snowballActive));
    std::printf("conservation: rock=%.2e water=%.2e carbon=%.2e calcium=%.2e\n\n", r.cons.rock, r.cons.water, r.cons.carbon, r.cons.calcium);
    std::printf("[Cell Anatomy]\n");
    std::printf("  elev=%.1f m (ASL=%.1f m, wet=%d) | felsic=%.2f km basalt=%.2f km sed=%.2f km basSed=%.2f km magma=%.2f km altered=%.2f km\n",
                r.cellSample.elevationM, r.cellSample.elevAslM, int(r.cellSample.oceanWet),
                r.cellSample.felsicKm, r.cellSample.basaltKm, r.cellSample.sedimentKm, r.cellSample.basaltSedimentKm,
                r.cellSample.magmaticKm, r.cellSample.alteredKm);
    std::printf("  lid=%.1f km speed=%.2f cm/yr div=%.3e /yr strain=%.3e /s damage=%.3f arc=%.3f km mantleK=%.1f K dynTopo=%.1f m ice=%.1f m\n\n",
                r.cellSample.lidM * 1e-3, r.cellSample.speedCmYr, r.cellSample.divergencePerYr, r.cellSample.strainRatePerS,
                r.cellSample.damage, r.cellSample.arcSupply, r.cellSample.mantleTempK, r.cellSample.dynamicTopoM, r.cellSample.iceM);
    std::printf("[TerrainColumn Breakdown]\n");
    std::printf("  macroElev=%.2f m -> lf(dFelsic=%+.2f, dBasalt=%+.2f, dCover=%+.2f) impact=%+.2f m ice=%+.2f m volc=%+.2f m => ground=%.2f m (sumErr=%.2e m)\n",
                r.bd.macroElevationM, r.bd.landformDFelsicM, r.bd.landformDBasaltM, r.bd.landformDCoverM,
                r.bd.impactOffsetM, r.bd.glacierIceM, r.bd.volcanicDepositOffsetM, r.bd.finalGroundM, r.sumErrM);
    if (r.bd.hasColumnLoad) {
        std::printf("  buoyancy: cellAiry=%.1f m (cellNonAiryResidual=%+.1f m) | triAiry=%.1f m (triNonAiryResidual=%+.1f m) | crust=%.2f km | basaltRho=%.0f kg/m3 | cont=%d\n",
                    r.bd.columnLoadAiryM, cellResidual, r.bd.triAiryM, triResidual, r.bd.columnLoadCrustM * 1e-3,
                    r.bd.columnLoadBasaltDensityKgM3, int(r.bd.columnLoadContinental));
        std::printf("  sinkingExcess: total=%.2e thermal=%.2e eclogite=%.2e kg/m2 | compactedSed=%.1f m | riverDepth=%.2f m\n",
                    r.bd.columnLoadExcessKgM2, r.bd.columnLoadThermalExcessKgM2, r.bd.columnLoadEclogiteExcessKgM2,
                    r.bd.compactedSedimentM, r.bd.riverDepthM);
    }
    std::printf("\n[Neighborhood]\n");
    std::printf("  1-ring(%d): min=%.1f mean=%.1f max=%.1f m | spikeDev=%+.1f m | nyquistFlips=%d | maxFelsic=%.2f km maxStrain=%.2e /s\n",
                r.ring1.count, r.ring1.minElevM, r.ring1.meanElevM, r.ring1.maxElevM,
                r.ring1.spikeDevM, r.ring1.nyquistFlips, r.ring1.maxFelsicKm, r.ring1.maxStrainPerS);
    std::printf("  2-ring(%d): min=%.1f mean=%.1f max=%.1f m | spikeDev=%+.1f m | maxFelsic=%.2f km\n",
                r.ring2.count, r.ring2.minElevM, r.ring2.meanElevM, r.ring2.maxElevM, r.ring2.spikeDevM, r.ring2.maxFelsicKm);
    std::printf("  radius(%.0f km, %d cells): min=%.1f mean=%.1f max=%.1f m | maxFelsic=%.2f km\n",
                r.radiusKm, r.radiusPatch.count, r.radiusPatch.minElevM, r.radiusPatch.meanElevM, r.radiusPatch.maxElevM, r.radiusPatch.maxFelsicKm);
    if (hasFabric) {
        const auto& cf = r.planet.tectonics.fabric.cells[size_t(cell)];
        std::printf("\n[Geological Memory]\n");
        std::printf("  regime=%s aniso=%.3f burial=%.1f m peakBurial=%.1f m peakTemp=%.1f K exhum=%.1f m nearbyFaults=%d strata=%u\n",
                    regimeName(cf.regime), cf.anisotropy, cf.currentBurialM, cf.peakBurialM, cf.peakTempK,
                    cf.cumulativeExhumationM, r.nearbyFaults, unsigned(r.col.strataCount));
        for (uint8_t s = 0; s < r.col.strataCount; ++s) {
            const auto& u0 = r.col.strata[s];
            std::printf("    [%u] %s thick=%.1f m age=%.3f Gyr dip=%.1f deg comp=%.2f\n",
                        unsigned(s), lithologyName(u0.lithology), u0.thicknessM,
                        u0.depositionAgeYears * 1e-9, u0.beddingDipRad * kRadToDeg, u0.competence);
        }
    }
}

} // namespace derivean::forensic
