#include "magmatism/fn/HeatPipes.hpp"
#include "magmatism/fn/HeatPipesInternal.hpp"

#include "chronology/constant/Timeline.hpp"
#include "core/fn/Exact.hpp"
#include "geometry/constant/Sphere.hpp"
#include "grid/type/IcoGrid.hpp"
#include "petrology/constant/Crust.hpp"
#include "tectonics/fn/GeologicalMemory.hpp"
#include "tectonics/type/TectonicsState.hpp"

#include <algorithm>
#include <vector>

namespace derivean::magmatism {

void recordVolcanicEdificeFootprint(
    const HeatPipesContext& ctx,
    std::span<const std::vector<ActiveVolcanicCell>> blockActive) {
    auto& cells = ctx.tectonics.fabric.cells;
    if (cells.size() != std::size_t(ctx.grid.cells)) return;
    for (const auto& blockVec : blockActive) {
        for (const auto& cell : blockVec) {
            if (cell.cell < 0 || std::size_t(cell.cell) >= cells.size()) continue;
            const double volM3 = std::max(0.0, cell.plumeVolumeM3) + std::max(0.0, cell.silicicVolumeM3);
            const double area = ctx.grid.area[std::size_t(cell.cell)];
            if (volM3 > 0.0 && area > 0.0) {
                auto& cf = cells[std::size_t(cell.cell)];
                const double thickM = volM3 / area;
                cf.volcanicEdificeM += float(thickM);
                if (thickM >= 0.5) {
                    const bool silicicDom = cell.silicicVolumeM3 > cell.plumeVolumeM3;
                    const double contactTempK = silicicDom ? 1120.0 : 1380.0;
                    tectonics::applyHydrothermalIntrusivePulse(
                        cf, contactTempK, 0.25, ctx.ageYears, std::clamp(thickM * 2.0, 20.0, 400.0), false);
                    const uint32_t epochBucket = uint32_t(std::max(0.0, ctx.ageYears) / 25.0e6);
                    const auto lith = silicicDom ? tectonics::StratigraphicLithology::VolcanicFelsic
                                                 : tectonics::StratigraphicLithology::VolcanicBasalt;
                    tectonics::StratigraphicUnit cap{};
                    cap.unitId = 0x56000000u | ((epochBucket & 0xFFFFu) << 4) | uint32_t(lith);
                    cap.lithology = lith;
                    cap.grainClass = tectonics::StratigraphicGrainClass::Volcanic;
                    cap.depositionAgeYears = float(ctx.ageYears);
                    cap.thicknessM = float(thickM);
                    cap.provenanceFelsicShare = silicicDom ? 0.85f : 0.05f;
                    cap.porosity = silicicDom ? 0.18f : 0.12f;
                    cap.cementation = 0.85f;
                    cap.competence = tectonics::lithologyCompetence(lith, cap.cementation, float(contactTempK), 0.0f);
                    cap.peakTempK = float(contactTempK);
                    cap.intrusivePulseTempK = 0.0f; // extrusive cap cooled at surface; underlying rock baked above
                    cap.intrusivePulseAgeYears = float(ctx.ageYears);
                    tectonics::depositStratigraphicUnit(cf, cap);
                }
            }
        }
    }
}

std::vector<ProvinceEruptionPulse> clusterVolcanicProvinces(
    const HeatPipesContext& ctx, double dtYears,
    std::span<const std::vector<ActiveVolcanicCell>> blockActive) {
    std::vector<ProvinceEruptionPulse> eruptions;
    if (!ctx.magmaOceanClosed) return eruptions;

    // Authoritative spatial & physical continuity volcanic clustering (Bryan & Ernst 2008 §2 & Table 1;
    // Richards et al. 1989; Mason et al. 2004): integrate ACTUAL erupted volume, mass, and enthalpy
    // per independent volcanic province / plume conduit (zero pulse extrapolation, zero global cooldown),
    // allowing simultaneous independent LIPs or VEI-8 super-eruptions on opposite hemispheres while
    // merging consecutive steps of the same active province within its spatial radius & pulse window.
    constexpr double LipMinVolumeKm3 = 1.0e5;             // >= 1e5 km³ actual erupted LIP volume (Bryan & Ernst 2008 §2)
    constexpr double SuperEruptionMinVolumeKm3 = 1.0e3;   // >= 1e3 km³ actual VEI-8 silicic volume (Mason et al. 2004)
    constexpr double LipPulseWindowYr = 5.0 * chronology::Myr;      // 1–5 Myr main LIP pulse continuity (Bryan & Ernst 2008 §2)
    constexpr double SuperEruptionWindowYr = 2.0 * chronology::Myr; // caldera flare-up continuity window (Mason et al. 2004)
    constexpr double LipProvinceRadiusM = 1'500'000.0;    // flattened plume-head diameter (~1500 km, Campbell & Griffiths 1990)
    constexpr double SilicicClusterRadiusM = 500'000.0;   // volcanic arc / caldera complex scale
    const double cosLipSep = core::exact::cos(LipProvinceRadiusM / geometry::PlanetRadius);
    const double cosSilicicSep = core::exact::cos(SilicicClusterRadiusM / geometry::PlanetRadius);
    const double eventAge = ctx.ageYears + dtYears;
    const auto& grid = ctx.grid;

    struct ProvinceCluster {
        uint64_t plumeId{};
        geometry::Vec3 weightedDir{};
        double volumeM3{};
        double enthalpyJ{};
        geometry::Vec3 unitDir() const { return normalized(weightedDir); }
    };
    std::vector<ProvinceCluster> lipClusters;
    std::vector<ProvinceCluster> silicicClusters;

    for (const auto& blockVec : blockActive) {
        for (const auto& cell : blockVec) {
            const geometry::Vec3 pos = grid.centre[std::size_t(cell.cell)];
            if (cell.plumeVolumeM3 > 0.0) {
                ProvinceCluster* match = nullptr;
                if (cell.plumeId > 0) {
                    for (auto& c : lipClusters) {
                        if (c.plumeId == cell.plumeId) { match = &c; break; }
                    }
                } else {
                    for (auto& c : lipClusters) {
                        if (c.plumeId == 0 && dot(c.unitDir(), pos) >= cosLipSep) { match = &c; break; }
                    }
                }
                if (!match) {
                    lipClusters.push_back({cell.plumeId, pos * cell.plumeVolumeM3, cell.plumeVolumeM3, cell.plumeEnthalpyJ});
                } else {
                    match->weightedDir = match->weightedDir + pos * cell.plumeVolumeM3;
                    match->volumeM3 += cell.plumeVolumeM3;
                    match->enthalpyJ += cell.plumeEnthalpyJ;
                }
            }
            if (cell.silicicVolumeM3 > 0.0) {
                ProvinceCluster* match = nullptr;
                for (auto& c : silicicClusters) {
                    if (dot(c.unitDir(), pos) >= cosSilicicSep) { match = &c; break; }
                }
                if (!match) {
                    silicicClusters.push_back({0, pos * cell.silicicVolumeM3, cell.silicicVolumeM3, cell.silicicEnthalpyJ});
                } else {
                    match->weightedDir = match->weightedDir + pos * cell.silicicVolumeM3;
                    match->volumeM3 += cell.silicicVolumeM3;
                    match->enthalpyJ += cell.silicicEnthalpyJ;
                }
            }
        }
    }

    for (const auto& c : lipClusters) {
        if (!(c.volumeM3 > 0.0)) continue;
        eruptions.push_back({
            .eruption = {
                .kind = ProvinceEruptionKind::LargeIgneousProvince,
                .ageYears = eventAge,
                .unitDir = c.unitDir(),
                .thermalEnergyJ = std::max(0.0, c.enthalpyJ),
                .eruptedMassKg = c.volumeM3 * petrology::BasaltDensity,
                .eruptedKm3 = c.volumeM3 * 1.0e-9,
            },
            .minCosSeparation = cosLipSep,
            .maxTimeGapYears = LipPulseWindowYr,
            .minNewVolumeKm3 = LipMinVolumeKm3,
        });
    }
    for (const auto& c : silicicClusters) {
        if (!(c.volumeM3 > 0.0)) continue;
        eruptions.push_back({
            .eruption = {
                .kind = ProvinceEruptionKind::SuperEruption,
                .ageYears = eventAge,
                .unitDir = c.unitDir(),
                .thermalEnergyJ = std::max(0.0, c.enthalpyJ),
                .eruptedMassKg = c.volumeM3 * petrology::BasaltDensity,
                .eruptedKm3 = c.volumeM3 * 1.0e-9,
            },
            .minCosSeparation = cosSilicicSep,
            .maxTimeGapYears = SuperEruptionWindowYr,
            .minNewVolumeKm3 = SuperEruptionMinVolumeKm3,
        });
    }
    return eruptions;
}

} // namespace derivean::magmatism
