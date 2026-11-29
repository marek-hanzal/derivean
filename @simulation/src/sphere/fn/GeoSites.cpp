#include "sphere/fn/GeoEvents.hpp"
#include "sphere/fn/MagmaComposition.hpp"

#include <algorithm>
#include <cmath>
#include <numbers>

namespace derivean::sim {
namespace {

constexpr double MinSiteCosSep = 0.9948; // ~5.8 degrees between distinct source sites
constexpr double YearSeconds = 365.2422 * 86400.0;

struct CandidateSite {
    int32_t cell{};
    double score{};
    bool submarine{};
    bool thrust{};
    bool silicic{};
    double supply{};
};

void pickSpacedSites(const IcoGrid& grid, std::vector<CandidateSite>& cands, GeoEventKind kind,
                     size_t maxCount, std::vector<GeoSite>& out) {
    if (cands.empty()) return;
    std::sort(cands.begin(), cands.end(), [](const CandidateSite& a, const CandidateSite& b) {
        return a.score != b.score ? (a.score > b.score) : (a.cell < b.cell);
    });
    const double maxScore = std::max(cands.front().score, 1e-18);
    std::vector<Vec3> picked;
    picked.reserve(maxCount);
    const size_t first = out.size();
    for (const GeoSite& site : out)
        if (site.kind == kind) picked.push_back(site.unitDir);
    for (const auto& c : cands) {
        if (out.size() - first >= maxCount) break;
        const Vec3 u = grid.centre[size_t(c.cell)];
        bool tooClose = false;
        for (const Vec3& p : picked) {
            if (dot(u, p) > MinSiteCosSep) {
                tooClose = true;
                break;
            }
        }
        if (tooClose) continue;
        picked.push_back(u);
        out.push_back(GeoSite{
            .unitDir = u,
            .cell = c.cell,
            .kind = kind,
            .submarine = c.submarine,
            .activity = std::clamp(0.25 + 0.75 * (c.score / maxScore), 0.15, 1.0),
            .thrust = c.thrust,
            .silicic = c.silicic,
            .magmaSupplyM3S = c.supply,
        });
    }
}

} // namespace

std::vector<GeoSite> extractGeoSites(const SpherePlanet& planet) {
    std::vector<GeoSite> sites;
    if (!planet.grid) return sites;
    const IcoGrid& grid = *planet.grid;
    const size_t n = size_t(grid.cells);
    if (planet.divergence.size() != n || planet.strainRate.size() != n || planet.basement.size() != n) return sites;

    std::vector<CandidateSite> quakeCands;
    std::vector<CandidateSite> arcCands, maficCands;
    for (int32_t c = 0; c < grid.cells; ++c) {
        const size_t i = size_t(c);
        const double div = double(planet.divergence[i]);
        const double strain = double(planet.strainRate[i]);
        const double magma = planet.magmaShare.size() == n ? double(planet.magmaShare[i]) : 0.0;
        const bool isArc = planet.basement[i] == Basement::Arc;
        const bool wet = planet.surfaceWater > 0.0 && planet.oceanWet.size() == n && planet.oceanWet[i] != 0;

        // Subduction megathrusts (-div) and high-strain transform/collisional faults require solid brittle lithosphere.
        const double quakeScore = std::max(0.0, -div) * 1.4 + strain * 0.65;
        if (planet.tectonics.nucleated && magma < 0.5 && quakeScore > 2.5e-10) {
            // On the resolved grid, compression comparable to total strain selects thrust
            // candidates. This gate excludes transform faults and dry sources (credits/planet.md).
            quakeCands.push_back({c, quakeScore, wet, -div >= std::max(2.5e-10, 0.5 * strain)});
        }

        if (!planet.volcanicVents.empty()) continue;
        // A conduit needs a melt source: active arcs, mantle upwelling or a spreading ridge.
        // Integrate horizontal crust throughput across the catchment of the volcanic system.
        const double divergence = std::max(0.0, div);
        const double relativeMelt = magma * 3.0 + (isArc ? 1.65 : 0.0) + divergence * 1.8e7;
        if (relativeMelt <= 0.35) continue;
        const double plateSpeed = std::min(0.16, grid.meanSpacing * (isArc ? std::max(std::abs(div), strain) : divergence));
        const double crustUpwelling = isArc ? 0.022 : 0.0;
        const double feedingWidthArea = 7e8; // active horizontal length × effective melt-bearing thickness
        const double input = planet.tectonics.nucleated
            ? std::max(plateSpeed, crustUpwelling + magma * 0.018) * feedingWidthArea / YearSeconds : 0.0;
        const bool silicic = isArc && planet.felsic.size() == n && planet.felsic[i] / grid.area[i] > 7000.0
                          && div < 1.0e-8;
        const double basaltThickness = planet.basalt.size() == n ? planet.basalt[i] / grid.area[i] : 0.0;
        const double thermalHead = planet.mantleTemp.size() == n ? double(planet.mantleTemp[i]) : 0.0;
        const double maficLid = std::clamp(0.20 + basaltThickness / 36'000.0 + thermalHead / 460.0, 0.10, 0.85);
        const double score = (relativeMelt + 0.4 * std::min(input, 2.0)) * (wet ? 0.08 : 1.0);
        (silicic ? arcCands : maficCands).push_back({c, score, wet, false, silicic, silicic ? input : input * maficLid});
    }

    pickSpacedSites(grid, quakeCands, GeoEventKind::Earthquake, 32, sites);
    if (planet.volcanicVents.empty()) {
        const size_t firstVent = sites.size();
        pickSpacedSites(grid, arcCands, GeoEventKind::Eruption, 14, sites);
        pickSpacedSites(grid, maficCands, GeoEventKind::Eruption, 10, sites);
        for (size_t k = firstVent; k < sites.size(); ++k) {
            GeoSite& site = sites[k];
            const size_t i = size_t(site.cell);
            // Province size and silica content set the geometry of the eruptible reservoir.
            const double crust = planet.felsic.size() == n ? planet.felsic[i] / grid.area[i] : 0.0;
            const double crustalSpace = std::clamp(crust / 25'000.0, 0.0, 1.0);
            const double basaltThickness = planet.basalt.size() == n ? planet.basalt[i] / grid.area[i] : 0.0;
            const double mantleAnomaly = planet.mantleTemp.size() == n ? double(planet.mantleTemp[i]) : 0.0;
            site.silicaMassFraction = chamberMeltSilica(planet.primitiveSilicaMassFraction, basaltThickness, crust,
                                                        mantleAnomaly, planet.basement[i] == Basement::Arc);
            const double maficSpace = std::min(1.0, std::sqrt(std::max(0.0, basaltThickness) / 19'000.0));
            const double radius = site.silicic ? 750.0 + 2400.0 * crustalSpace * crustalSpace : 300.0 + 610.0 * maficSpace;
            site.chamberM3 = 4.0 * std::numbers::pi / 3.0 * radius * radius * radius;
            site.chamberBirthSeconds = planet.crustAge.size() == n ? -double(planet.crustAge[i]) * YearSeconds : 0.0;
            site.ventElevationM = planet.elevation.size() == n ? planet.elevation[i] : 0.0;
        }
    } else {
        for (const VolcanicVent& vent : planet.volcanicVents) sites.push_back(vent.site);
    }
    return sites;
}

} // namespace derivean::sim
