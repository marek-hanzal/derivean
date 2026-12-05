#pragma once

#include "ForensicCheckpoint.hpp"
#include "ForensicSample.hpp"

#include "terrain/type/TerrainBreakdown.hpp"
#include "terrain/type/TerrainColumn.hpp"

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
    const double cellResidual = r.bd.hasColumnLoad ? (r.bd.dominantCellElevM - r.bd.columnLoadAiryM) : 0.0;
    const double triResidual = r.bd.hasColumnLoad ? (r.bd.macroElevationM - r.bd.triAiryM) : 0.0;
    const int cell = r.bd.dominantCell;
    const bool hasFabric = cell >= 0 && size_t(cell) < r.planet.tectonics.fabric.cells.size();
    std::printf("{\n");
    std::printf("  \"status\": \"%s\", \"completed\": %s, \"haltReason\": \"%s\",\n",
                r.completed ? "ok" : "halted", r.completed ? "true" : "false", jsonEscape(r.haltReason).c_str());
    std::printf("  \"source\": \"%s\", \"stalePhysics\": %s, \"seed\": %llu,\n",
                jsonEscape(r.loaded.sourcePath).c_str(), r.loaded.stalePhysicsLoaded ? "true" : "false",
                static_cast<unsigned long long>(r.planet.seed));
    std::printf("  \"requestedAgeYears\": %.17g, \"committedAgeYears\": %.17g, \"residualYears\": %.6g,\n",
                safeJsonNum(r.requestedAgeYears), safeJsonNum(r.planet.time), safeJsonNum(r.residualYears));
    std::printf("  \"target\": {\"latDeg\": %.8f, \"lonDeg\": %.8f, \"cell\": %d},\n", safeJsonNum(r.latDeg), safeJsonNum(r.lonDeg), cell);
    std::printf("  \"conservation\": {\"rock\": %.3e, \"water\": %.3e, \"carbon\": %.3e, \"calcium\": %.3e},\n",
                safeJsonNum(r.cons.rock), safeJsonNum(r.cons.water), safeJsonNum(r.cons.carbon), safeJsonNum(r.cons.calcium));
    std::printf("  \"cell\": {\"elevM\": %.2f, \"seaLevelM\": %.2f, \"elevAslM\": %.2f, \"oceanWet\": %s, "
                "\"felsicKm\": %.3f, \"basaltKm\": %.3f, \"sedimentKm\": %.3f, \"basaltSedKm\": %.3f, "
                "\"magmaticKm\": %.3f, \"alteredKm\": %.3f, \"iceM\": %.2f, \"lidKm\": %.2f, "
                "\"speedCmYr\": %.3f, \"divPerYr\": %.3e, \"strainPerS\": %.3e, \"damage\": %.4f, "
                "\"arcSupplyKm\": %.3f, \"mantleTempK\": %.1f, \"dynamicTopoM\": %.2f, \"landformReliefM\": %.2f},\n",
                safeJsonNum(r.cellSample.elevationM), safeJsonNum(r.cellSample.seaLevelM), safeJsonNum(r.cellSample.elevAslM), r.cellSample.oceanWet ? "true" : "false",
                safeJsonNum(r.cellSample.felsicKm), safeJsonNum(r.cellSample.basaltKm), safeJsonNum(r.cellSample.sedimentKm), safeJsonNum(r.cellSample.basaltSedimentKm),
                safeJsonNum(r.cellSample.magmaticKm), safeJsonNum(r.cellSample.alteredKm), safeJsonNum(r.cellSample.iceM), safeJsonNum(r.cellSample.lidM * 1e-3),
                safeJsonNum(r.cellSample.speedCmYr), safeJsonNum(r.cellSample.divergencePerYr), safeJsonNum(r.cellSample.strainRatePerS), safeJsonNum(r.cellSample.damage),
                safeJsonNum(r.cellSample.arcSupply), safeJsonNum(r.cellSample.mantleTempK), safeJsonNum(r.cellSample.dynamicTopoM), safeJsonNum(r.cellSample.landformReliefM));
    std::printf("  \"terrainBreakdown\": {\"macroElevM\": %.2f, \"dominantCellElevM\": %.2f, \"compactedSedM\": %.2f, "
                "\"lfDFelsicM\": %.2f, \"lfDBasaltM\": %.2f, \"lfDCoverM\": %.2f, \"impactOffsetM\": %.2f, \"glacierIceM\": %.2f, "
                "\"volcanicOffsetM\": %.2f, \"riverDepthM\": %.2f, \"finalGroundM\": %.2f, \"sumErrM\": %.3e, "
                "\"cellAiryM\": %.2f, \"triAiryM\": %.2f, \"cellNonAiryResidualM\": %.2f, \"triNonAiryResidualM\": %.2f, "
                "\"basaltDensityKgM3\": %.1f, \"continental\": %s},\n",
                safeJsonNum(r.bd.macroElevationM), safeJsonNum(r.bd.dominantCellElevM), safeJsonNum(r.bd.compactedSedimentM),
                safeJsonNum(r.bd.landformDFelsicM), safeJsonNum(r.bd.landformDBasaltM), safeJsonNum(r.bd.landformDCoverM),
                safeJsonNum(r.bd.impactOffsetM), safeJsonNum(r.bd.glacierIceM), safeJsonNum(r.bd.volcanicDepositOffsetM),
                safeJsonNum(r.bd.riverDepthM), safeJsonNum(r.bd.finalGroundM), safeJsonNum(r.sumErrM),
                safeJsonNum(r.bd.columnLoadAiryM), safeJsonNum(r.bd.triAiryM), safeJsonNum(cellResidual), safeJsonNum(triResidual),
                safeJsonNum(r.bd.columnLoadBasaltDensityKgM3), r.bd.columnLoadContinental ? "true" : "false");
    std::printf("  \"ring1\": {\"count\": %d, \"minElevM\": %.2f, \"meanElevM\": %.2f, \"maxElevM\": %.2f, \"spikeDevM\": %.2f, \"nyquistFlips\": %d, \"maxFelsicKm\": %.2f, \"maxStrainPerS\": %.3e},\n",
                r.ring1.count, safeJsonNum(r.ring1.minElevM), safeJsonNum(r.ring1.meanElevM), safeJsonNum(r.ring1.maxElevM),
                safeJsonNum(r.ring1.spikeDevM), r.ring1.nyquistFlips, safeJsonNum(r.ring1.maxFelsicKm), safeJsonNum(r.ring1.maxStrainPerS));
    std::printf("  \"ring2\": {\"count\": %d, \"minElevM\": %.2f, \"meanElevM\": %.2f, \"maxElevM\": %.2f, \"spikeDevM\": %.2f, \"maxFelsicKm\": %.2f},\n",
                r.ring2.count, safeJsonNum(r.ring2.minElevM), safeJsonNum(r.ring2.meanElevM), safeJsonNum(r.ring2.maxElevM),
                safeJsonNum(r.ring2.spikeDevM), safeJsonNum(r.ring2.maxFelsicKm));
    std::printf("  \"radiusPatch\": {\"radiusKm\": %.1f, \"count\": %d, \"minElevM\": %.2f, \"meanElevM\": %.2f, \"maxElevM\": %.2f, \"maxFelsicKm\": %.2f},\n",
                safeJsonNum(r.radiusKm), r.radiusPatch.count, safeJsonNum(r.radiusPatch.minElevM), safeJsonNum(r.radiusPatch.meanElevM),
                safeJsonNum(r.radiusPatch.maxElevM), safeJsonNum(r.radiusPatch.maxFelsicKm));
    std::printf("  \"nearbyFaults\": %d,\n", r.nearbyFaults);
    if (hasFabric) {
        const auto& cf = r.planet.tectonics.fabric.cells[size_t(cell)];
        std::printf("  \"fabric\": {\"regime\": \"%s\", \"anisotropy\": %.4f, \"burialM\": %.1f, \"peakBurialM\": %.1f, \"peakTempK\": %.1f, \"exhumM\": %.1f},\n",
                    regimeName(cf.regime), safeJsonNum(cf.anisotropy), safeJsonNum(cf.currentBurialM),
                    safeJsonNum(cf.peakBurialM), safeJsonNum(cf.peakTempK), safeJsonNum(cf.cumulativeExhumationM));
    }
    std::printf("  \"strata\": [");
    for (uint8_t s = 0; s < r.col.strataCount; ++s) {
        const auto& u0 = r.col.strata[s];
        std::printf("%s{\"lithology\": \"%s\", \"thicknessM\": %.2f, \"ageGyr\": %.4f, \"dipDeg\": %.1f, \"competence\": %.3f}",
                    s > 0 ? ", " : "", lithologyName(u0.lithology), safeJsonNum(u0.thicknessM),
                    safeJsonNum(u0.depositionAgeYears * 1e-9), safeJsonNum(u0.beddingDipRad * kRadToDeg), safeJsonNum(u0.competence));
    }
    std::printf("]\n}\n");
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
