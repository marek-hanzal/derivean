#include "seismology/fn/GeoEvents.hpp"

#include "astronomy/constant/Sky.hpp"
#include "mantle/fn/MantleMelting.hpp"
#include "petrology/fn/MagmaComposition.hpp"
#include "tectonics/fn/LidCooling.hpp"
#include "ocean/fn/Marine.hpp"

#include <algorithm>
#include <cmath>
#include <numbers>

namespace derivean::seismology {
namespace {

constexpr double MinSiteCosSep = 0.9948; // ~5.8 degrees between distinct source sites
constexpr double YearSeconds = astronomy::JulianYear;

struct CandidateSite {
    int32_t cell{};
    double score{};
    bool submarine{};
    bool thrust{};
    bool silicic{};
    double supply{};
    double silica{};
};

void pickSpacedSites(const grid::IcoGrid& grid, std::vector<CandidateSite>& cands, GeoEventKind kind,
                     size_t maxCount, std::vector<GeoSite>& out) {
    if (cands.empty()) return;
    std::sort(cands.begin(), cands.end(), [&](const CandidateSite& a, const CandidateSite& b) {
        if (kind == GeoEventKind::Eruption && a.submarine != b.submarine) return !a.submarine;
        return a.score != b.score ? (a.score > b.score) : (a.cell < b.cell);
    });
    double maxScore = 1e-18;
    for (const auto& c : cands) maxScore = std::max(maxScore, c.score);
    std::vector<geometry::Vec3> picked;
    picked.reserve(maxCount);
    const size_t first = out.size();
    for (const GeoSite& site : out)
        if (site.kind == kind) picked.push_back(site.unitDir);
    for (const auto& c : cands) {
        if (out.size() - first >= maxCount) break;
        const geometry::Vec3 u = grid.centre[size_t(c.cell)];
        bool tooClose = false;
        for (const geometry::Vec3& p : picked) {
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
            .silicaMassFraction = c.silica,
        });
    }
}

} // namespace

std::vector<GeoSite> extractGeoSites(const planet::Planet& planet) {
    std::vector<GeoSite> sites;
    if (!planet.grid) return sites;
    const grid::IcoGrid& grid = *planet.grid;
    const size_t n = size_t(grid.cells);
    if (planet.lid.divergence.size() != n || planet.lid.strainRate.size() != n || planet.crust.basement.size() != n) return sites;

    std::vector<CandidateSite> quakeCands;
    std::vector<CandidateSite> arcCands, maficCands;
    const bool selectVents = planet.tectonics.nucleated && planet.volcanism.vents.empty() && planet.volcanism.feed.size() == n;
    for (int32_t c = 0; c < grid.cells; ++c) {
        const size_t i = size_t(c);
        const double div = double(planet.lid.divergence[i]);
        const double strain = double(planet.lid.strainRate[i]);
        const double magma = planet.crust.magmaShare.size() == n ? double(planet.crust.magmaShare[i]) : 0.0;
        const bool wet = planet.ocean.surfaceWater > 0.0 && planet.ocean.oceanWet.size() == n && planet.ocean.oceanWet[i] != 0;

        // Subduction megathrusts (-div) and high-strain transform/collisional faults require solid brittle lithosphere.
        const double quakeScore = std::max(0.0, -div) * 1.4 + strain * 0.65;
        if (planet.tectonics.nucleated && magma < 0.5 && quakeScore > 2.5e-10) {
            // On the resolved grid, compression comparable to total strain selects thrust
            // candidates. This gate excludes transform faults and dry sources (credits/planet.md).
            quakeCands.push_back({c, quakeScore, wet, -div >= std::max(2.5e-10, 0.5 * strain)});
        }

        if (!selectVents || magma >= 1.0 || tectonics::lithosphereDepthAt(planet.lid, planet.state.lithosphereM, i) <= 0.0) continue;
        // A pressurized conduit requires a lid and replenishment by newly extracted melt.
        const auto& feed = planet.volcanism.feed[i];
        if (!(feed.extrusiveM3S > 0.0) || !std::isfinite(feed.extrusiveM3S)) continue;
        const double felsic = planet.crust.felsic.size() == n ? planet.crust.felsic[i] / grid.area[i] : 0.0;
        const double basalt = planet.crust.basalt.size() == n ? planet.crust.basalt[i] / grid.area[i] : 0.0;
        const double activeFelsicMelt = planet.crust.magmaticCrust.size() == n
            ? planet.crust.magmaticCrust[i].felsic.volume / grid.area[i] : 0.0;
        const double mantleAnomaly = planet.mantleTemp.size() == n ? double(planet.mantleTemp[i]) : 0.0;
        const double lidM = tectonics::lithosphereDepthAt(planet.lid, planet.state.lithosphereM, i);
        const auto meltCol = mantle::decompressionMelting(planet.state.mantlePotentialKelvin + mantleAnomaly,
                                                  std::max(7'000.0, 0.25 * lidM));
        const double solvedF = meltCol.sourceFluxDepthM > 0.0
            ? std::clamp(meltCol.meltColumnM / meltCol.sourceFluxDepthM, 0.03, 0.40) : -1.0;
        const double maficSilica = petrology::chamberMeltSilica(planet.primitiveSilicaMassFraction, basalt, felsic,
                                                     mantleAnomaly, false, solvedF, activeFelsicMelt);
        const double arcShare = feed.arcM3S / feed.extrusiveM3S;
        const double arcSilica = arcShare > 0.0
            ? petrology::chamberMeltSilica(planet.primitiveSilicaMassFraction, basalt, felsic,
                                mantleAnomaly, true, solvedF, activeFelsicMelt)
            : maficSilica;
        const double silica = std::lerp(maficSilica, arcSilica, arcShare);
        const material::Material rock = petrology::volcanicRock(silica);
        const bool silicic = rock == material::Material::Andesite || rock == material::Material::Dacite || rock == material::Material::Rhyolite;
        const bool arcProvince = arcShare > 0.0 && felsic > 7000.0 && div < 1.0e-8;
        const bool inundated = planet.topography.elevation.size() == n
            ? ocean::exposedSurfaceAt(planet.ocean, planet.topography.elevation, planet.hydrology.freshwaterLevel, i) > planet.topography.elevation[i] : wet;
        const double score = feed.extrusiveM3S * (inundated ? 0.08 : 1.0);
        (arcProvince ? arcCands : maficCands).push_back({c, score, inundated, false, silicic, feed.extrusiveM3S, silica});
    }

    pickSpacedSites(grid, quakeCands, GeoEventKind::Earthquake, 32, sites);
    if (selectVents) {
        const size_t firstVent = sites.size();
        pickSpacedSites(grid, arcCands, GeoEventKind::Eruption, 14, sites);
        pickSpacedSites(grid, maficCands, GeoEventKind::Eruption, 10, sites);
        for (size_t k = firstVent; k < sites.size(); ++k) {
            GeoSite& site = sites[k];
            const size_t i = size_t(site.cell);
            // Derive eruptible chamber volume from actual local crustal magma stocks when
            // present (Mastin et al. 2009; Huppert & Woods 2002), falling back to crustal
            // space geometry only when an active feeder has no stored magma body yet.
            double chamberM3 = 0.0;
            if (planet.crust.magmaticCrust.size() == n) {
                const auto& mc = planet.crust.magmaticCrust[i];
                const double localMeltM3 = site.silicic
                    ? mc.felsic.volume
                    : (mc.intrusion.volume + mc.lava.volume);
                if (localMeltM3 > 0.0)
                    chamberM3 = std::min(localMeltM3, std::clamp(0.05 * localMeltM3, 1.0e8, 2.0e11));
            }
            if (!(chamberM3 > 0.0)) {
                const double crust = planet.crust.felsic.size() == n ? planet.crust.felsic[i] / grid.area[i] : 0.0;
                const double crustalSpace = std::clamp(crust / 25'000.0, 0.0, 1.0);
                const double basaltThickness = planet.crust.basalt.size() == n ? planet.crust.basalt[i] / grid.area[i] : 0.0;
                const double maficSpace = std::min(1.0, std::sqrt(std::max(0.0, basaltThickness) / 19'000.0));
                const double radius = site.silicic ? 750.0 + 2400.0 * crustalSpace * crustalSpace : 300.0 + 610.0 * maficSpace;
                chamberM3 = 4.0 * std::numbers::pi / 3.0 * radius * radius * radius;
            }
            site.chamberM3 = chamberM3;
            site.chamberBirthSeconds = planet.crust.crustAge.size() == n ? -double(planet.crust.crustAge[i]) * YearSeconds : 0.0;
            site.ventElevationM = planet.topography.elevation.size() == n ? planet.topography.elevation[i] : 0.0;
        }
    } else if (planet.tectonics.nucleated) {
        for (const volcanism::VolcanicVent& vent : planet.volcanism.vents) sites.push_back(vent.site);
    }
    return sites;
}

} // namespace derivean::seismology
