#include "seismology/fn/GeoEvents.hpp"

#include <algorithm>

namespace derivean::seismology {
namespace {

constexpr double MinSiteCosSep = 0.9948; // ~5.8 degrees between distinct source sites

struct CandidateSite {
    int32_t cell{};
    double score{};
    bool submarine{};
    bool thrust{};
};

void pickSpacedSites(const grid::IcoGrid& grid, std::vector<CandidateSite>& cands,
                     size_t maxCount, std::vector<GeoSite>& out) {
    if (cands.empty()) return;
    std::sort(cands.begin(), cands.end(), [](const CandidateSite& a, const CandidateSite& b) {
        return a.score != b.score ? (a.score > b.score) : (a.cell < b.cell);
    });
    double maxScore = 1e-18;
    for (const auto& c : cands) maxScore = std::max(maxScore, c.score);
    std::vector<geometry::Vec3> picked;
    picked.reserve(maxCount);
    const size_t first = out.size();
    for (const GeoSite& site : out)
        if (site.kind == GeoEventKind::Earthquake) picked.push_back(site.unitDir);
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
            .kind = GeoEventKind::Earthquake,
            .submarine = c.submarine,
            .activity = std::clamp(0.25 + 0.75 * (c.score / maxScore), 0.15, 1.0),
            .thrust = c.thrust,
        });
    }
}

} // namespace

std::vector<GeoSite> extractSeismicSites(const SeismicSiteInput& input) {
    std::vector<GeoSite> sites;
    if (!input.grid) return sites;
    const grid::IcoGrid& grid = *input.grid;
    const size_t n = size_t(grid.cells);
    if (input.lid.divergence.size() != n || input.lid.strainRate.size() != n || input.crust.basement.size() != n) return sites;

    std::vector<CandidateSite> quakeCands;
    for (int32_t c = 0; c < grid.cells; ++c) {
        const size_t i = size_t(c);
        const double div = double(input.lid.divergence[i]);
        const double strain = double(input.lid.strainRate[i]);
        const double magma = input.crust.magmaShare.size() == n ? double(input.crust.magmaShare[i]) : 0.0;
        const bool wet = input.ocean.surfaceWater > 0.0 && input.ocean.oceanWet.size() == n && input.ocean.oceanWet[i] != 0;

        // Subduction megathrusts (-div) and high-strain transform/collisional faults require solid brittle lithosphere.
        const double quakeScore = std::max(0.0, -div) * 1.4 + strain * 0.65;
        if (input.nucleated && magma < 0.5 && quakeScore > 2.5e-10) {
            // On the resolved grid, compression comparable to total strain selects thrust
            // candidates. This gate excludes transform faults and dry sources (credits/planet.md).
            quakeCands.push_back({c, quakeScore, wet, -div >= std::max(2.5e-10, 0.5 * strain)});
        }
    }

    pickSpacedSites(grid, quakeCands, 32, sites);
    return sites;
}

} // namespace derivean::seismology
