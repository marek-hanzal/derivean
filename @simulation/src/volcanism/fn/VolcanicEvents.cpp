#include "volcanism/fn/VolcanicEvents.hpp"

#include "astronomy/constant/Sky.hpp"
#include "mantle/fn/MantleMelting.hpp"
#include "ocean/fn/Marine.hpp"
#include "petrology/fn/MagmaComposition.hpp"
#include "tectonics/fn/LidCooling.hpp"
#include "volcanism/fn/VolcanicSource.hpp"

#include <algorithm>
#include <cmath>
#include <limits>
#include <numbers>

namespace derivean::volcanism {
namespace {

constexpr double MinSiteCosSep = 0.9948; // ~5.8 degrees between distinct source sites
constexpr double YearSeconds = astronomy::JulianYear;

struct CandidateSite {
    int32_t cell{};
    double score{};
    bool submarine{};
    bool silicic{};
    double supply{};
    double silica{};
};

void pickSpacedVents(const grid::IcoGrid& grid, std::vector<CandidateSite>& cands,
                     size_t maxCount, std::vector<seismology::GeoSite>& out) {
    if (cands.empty()) return;
    std::sort(cands.begin(), cands.end(), [](const CandidateSite& a, const CandidateSite& b) {
        if (a.submarine != b.submarine) return !a.submarine;
        return a.score != b.score ? (a.score > b.score) : (a.cell < b.cell);
    });
    double maxScore = 1e-18;
    for (const auto& c : cands) maxScore = std::max(maxScore, c.score);
    std::vector<geometry::Vec3> picked;
    picked.reserve(maxCount);
    const size_t first = out.size();
    for (const seismology::GeoSite& site : out)
        if (site.kind == seismology::GeoEventKind::Eruption) picked.push_back(site.unitDir);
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
        out.push_back(seismology::GeoSite{
            .unitDir = u,
            .cell = c.cell,
            .kind = seismology::GeoEventKind::Eruption,
            .submarine = c.submarine,
            .activity = std::clamp(0.25 + 0.75 * (c.score / maxScore), 0.15, 1.0),
            .thrust = false,
            .silicic = c.silicic,
            .magmaSupplyM3S = c.supply,
            .silicaMassFraction = c.silica,
        });
    }
}

} // namespace

std::vector<seismology::GeoSite> extractVolcanicSites(const VolcanicSiteInput& input) {
    std::vector<seismology::GeoSite> sites;
    if (!input.grid || !input.nucleated) return sites;
    const grid::IcoGrid& grid = *input.grid;
    const size_t n = size_t(grid.cells);
    if (input.lid.divergence.size() != n || input.lid.strainRate.size() != n || input.crust.basement.size() != n) return sites;

    if (!input.volcanism.vents.empty()) {
        sites.reserve(input.volcanism.vents.size());
        for (const VolcanicVent& vent : input.volcanism.vents) sites.push_back(vent.site);
        return sites;
    }
    if (input.volcanism.feed.size() != n) return sites;

    std::vector<CandidateSite> arcCands, maficCands;
    for (int32_t c = 0; c < grid.cells; ++c) {
        const size_t i = size_t(c);
        const double div = double(input.lid.divergence[i]);
        const double magma = input.crust.magmaShare.size() == n ? double(input.crust.magmaShare[i]) : 0.0;
        const bool wet = input.ocean.surfaceWater > 0.0 && input.ocean.oceanWet.size() == n && input.ocean.oceanWet[i] != 0;
        if (magma >= 1.0 || tectonics::lithosphereDepthAt(input.lid, input.lithosphereM, i) <= 0.0) continue;

        // A pressurized conduit requires a lid and replenishment by newly extracted melt.
        const auto& feed = input.volcanism.feed[i];
        if (!(feed.extrusiveM3S > 0.0) || !std::isfinite(feed.extrusiveM3S)) continue;
        const double felsic = input.crust.felsic.size() == n ? input.crust.felsic[i] / grid.area[i] : 0.0;
        const double basalt = input.crust.basalt.size() == n ? input.crust.basalt[i] / grid.area[i] : 0.0;
        const double activeFelsicMelt = input.crust.magmaticCrust.size() == n
            ? input.crust.magmaticCrust[i].felsic.volume / grid.area[i] : 0.0;
        const double mantleAnomaly = input.mantleTemp.size() == n ? double(input.mantleTemp[i]) : 0.0;
        const double lidM = tectonics::lithosphereDepthAt(input.lid, input.lithosphereM, i);
        const auto meltCol = mantle::decompressionMelting(input.mantlePotentialKelvin + mantleAnomaly,
                                                  std::max(7'000.0, 0.25 * lidM));
        const double solvedF = meltCol.sourceFluxDepthM > 0.0
            ? std::clamp(meltCol.meltColumnM / meltCol.sourceFluxDepthM, 0.03, 0.40) : -1.0;
        const double maficSilica = petrology::chamberMeltSilica(input.primitiveSilicaMassFraction, basalt, felsic,
                                                     mantleAnomaly, false, solvedF, activeFelsicMelt);
        const double arcShare = feed.arcM3S / feed.extrusiveM3S;
        const double arcSilica = arcShare > 0.0
            ? petrology::chamberMeltSilica(input.primitiveSilicaMassFraction, basalt, felsic,
                                mantleAnomaly, true, solvedF, activeFelsicMelt)
            : maficSilica;
        const double silica = std::lerp(maficSilica, arcSilica, arcShare);
        const material::Material rock = petrology::volcanicRock(silica);
        const bool silicic = rock == material::Material::Andesite || rock == material::Material::Dacite || rock == material::Material::Rhyolite;
        const bool arcProvince = arcShare > 0.0 && felsic > 7000.0 && div < 1.0e-8;
        const bool inundated = input.topography.elevation.size() == n
            ? ocean::exposedSurfaceAt(input.ocean, input.topography.elevation, input.hydrology.freshwaterLevel, i) > input.topography.elevation[i] : wet;
        const double score = feed.extrusiveM3S * (inundated ? 0.08 : 1.0);
        (arcProvince ? arcCands : maficCands).push_back({c, score, inundated, silicic, feed.extrusiveM3S, silica});
    }

    pickSpacedVents(grid, arcCands, 14, sites);
    pickSpacedVents(grid, maficCands, 10, sites);
    for (seismology::GeoSite& site : sites) {
        const size_t i = size_t(site.cell);
        // Derive eruptible chamber volume from actual local crustal magma stocks when
        // present (Mastin et al. 2009; Huppert & Woods 2002), falling back to crustal
        // space geometry only when an active feeder has no stored magma body yet.
        double chamberM3 = 0.0;
        if (input.crust.magmaticCrust.size() == n) {
            const auto& mc = input.crust.magmaticCrust[i];
            const double localMeltM3 = site.silicic
                ? mc.felsic.volume
                : (mc.intrusion.volume + mc.lava.volume);
            if (localMeltM3 > 0.0)
                chamberM3 = std::min(localMeltM3, std::clamp(0.05 * localMeltM3, 1.0e8, 2.0e11));
        }
        if (!(chamberM3 > 0.0)) {
            const double crust = input.crust.felsic.size() == n ? input.crust.felsic[i] / grid.area[i] : 0.0;
            const double crustalSpace = std::clamp(crust / 25'000.0, 0.0, 1.0);
            const double basaltThickness = input.crust.basalt.size() == n ? input.crust.basalt[i] / grid.area[i] : 0.0;
            const double maficSpace = std::min(1.0, std::sqrt(std::max(0.0, basaltThickness) / 19'000.0));
            const double radius = site.silicic ? 750.0 + 2400.0 * crustalSpace * crustalSpace : 300.0 + 610.0 * maficSpace;
            chamberM3 = 4.0 * std::numbers::pi / 3.0 * radius * radius * radius;
        }
        site.chamberM3 = chamberM3;
        site.chamberBirthSeconds = input.crust.crustAge.size() == n ? -double(input.crust.crustAge[i]) * YearSeconds : 0.0;
        site.ventElevationM = input.topography.elevation.size() == n ? input.topography.elevation[i] : 0.0;
    }
    return sites;
}

std::vector<seismology::GeoEvent> activeVolcanicEruptions(std::span<const seismology::GeoSite> sites,
                                                          double calendarSeconds) {
    std::vector<seismology::GeoEvent> events;
    if (sites.empty() || !std::isfinite(calendarSeconds) || std::abs(calendarSeconds) > 1.0e15) return events;
    const double after = std::nextafter(calendarSeconds, std::numeric_limits<double>::infinity());
    appendEruptions(sites, calendarSeconds, after, events);
    return events;
}

} // namespace derivean::volcanism
