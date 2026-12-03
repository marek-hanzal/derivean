#include "magmatism/fn/HeatPipes.hpp"
#include "magmatism/fn/HeatPipesInternal.hpp"

#include "chronology/constant/Timeline.hpp"
#include "core/fn/Exact.hpp"
#include "geometry/constant/Sphere.hpp"
#include "petrology/constant/Crust.hpp"
#include "planet/type/Planet.hpp"

#include <algorithm>
#include <vector>

namespace derivean::magmatism {

std::vector<ProvinceEruption> clusterVolcanicProvinces(
    const planet::Planet& planet, double dtYears,
    std::span<const std::vector<ActiveVolcanicCell>> blockActive) {
    std::vector<ProvinceEruption> eruptions;
    if (!planet.state.magmaOceanClosed) return eruptions;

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
    const double eventAge = planet.time + dtYears;
    const auto& grid = *planet.grid;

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
            .kind = ProvinceEruptionKind::LargeIgneousProvince,
            .ageYears = eventAge,
            .unitDir = c.unitDir(),
            .energyJoules = std::max(0.0, c.enthalpyJ),
            .emittedMassKg = c.volumeM3 * petrology::BasaltDensity,
            .volumeKm3 = c.volumeM3 * 1.0e-9,
            .minCosSeparation = cosLipSep,
            .maxTimeGapYears = LipPulseWindowYr,
            .minNewVolumeKm3 = LipMinVolumeKm3,
        });
    }
    for (const auto& c : silicicClusters) {
        if (!(c.volumeM3 > 0.0)) continue;
        eruptions.push_back({
            .kind = ProvinceEruptionKind::SuperEruption,
            .ageYears = eventAge,
            .unitDir = c.unitDir(),
            .energyJoules = std::max(0.0, c.enthalpyJ),
            .emittedMassKg = c.volumeM3 * petrology::BasaltDensity,
            .volumeKm3 = c.volumeM3 * 1.0e-9,
            .minCosSeparation = cosSilicicSep,
            .maxTimeGapYears = SuperEruptionWindowYr,
            .minNewVolumeKm3 = SuperEruptionMinVolumeKm3,
        });
    }
    return eruptions;
}

void recordProvinceEruptions(planet::Planet& planet, std::span<const ProvinceEruption> eruptions) {
    for (const auto& e : eruptions) {
        const auto kind = e.kind == ProvinceEruptionKind::LargeIgneousProvince
            ? planet::PlanetaryEventKind::LargeIgneousProvince
            : planet::PlanetaryEventKind::SuperEruption;
        planet.events.recordOrMerge(kind, e.ageYears, e.unitDir, e.energyJoules, e.emittedMassKg,
                                    e.volumeKm3, e.minCosSeparation, e.maxTimeGapYears, e.minNewVolumeKm3);
    }
}

} // namespace derivean::magmatism
