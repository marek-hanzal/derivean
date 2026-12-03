// Cohesive SpherePlanet hypsometry, Meybeck relief, Earth-gate and column diagnostic owner (267 lines).
#include "sphere/fn/SphereHypsometry.hpp"

#include "grid/fn/IcoGrid.hpp"
#include "sphere/fn/SphereColumnLoad.hpp"
#include "sphere/fn/SphereLid.hpp"
#include "planet/type/Planet.hpp"

#include "ocean/constant/SeaLevel.hpp"
#include "isostasy/fn/SurfaceCut.hpp"
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <utility>
#include <vector>

namespace derivean::sim {
namespace {

constexpr double ElevBands[6] = {200.0, 500.0, 1000.0, 2000.0, 3000.0, 4000.0};

double weightedQuantile(std::vector<std::pair<double, double>>& samples, double totalWeight, double q) {
    if (samples.empty() || !(totalWeight > 0.0)) return 0.0;
    const double target = std::clamp(q, 0.0, 1.0) * totalWeight;
    double acc = 0.0;
    for (const auto& [val, w] : samples) {
        acc += w;
        if (acc >= target) return val;
    }
    return samples.back().first;
}

// Steepest-descent connectivity to ocean cells on the sphere grid (Meybeck et al. 2001).
std::vector<uint8_t> endsInlandSphere(const planet::Planet& planet, bool hasOcean) {
    const grid::IcoGrid& grid = *planet.grid;
    const int n = grid.cells;
    std::vector<int32_t> next(size_t(n), -1);
    for (int i = 0; i < n; ++i) {
        if (hasOcean && planet.ocean.oceanWet[size_t(i)] != 0) continue;
        double lowest = double(planet.topography.elevation[size_t(i)]);
        int32_t best = -1;
        const uint8_t deg = grid.degree[size_t(i)];
        for (uint8_t k = 0; k < deg; ++k) {
            const int32_t nb = grid.neighbors[size_t(i)][k];
            const double z = double(planet.topography.elevation[size_t(nb)]);
            if (z < lowest) {
                lowest = z;
                best = nb;
            }
        }
        next[size_t(i)] = best;
    }
    std::vector<uint8_t> inland(size_t(n), 2);
    std::vector<int32_t> path;
    for (int32_t start = 0; start < n; ++start) {
        if (inland[size_t(start)] != 2) continue;
        path.clear();
        int32_t cur = start;
        while (inland[size_t(cur)] == 2 && next[size_t(cur)] >= 0) {
            path.push_back(cur);
            cur = next[size_t(cur)];
        }
        const uint8_t ans = inland[size_t(cur)] != 2
            ? inland[size_t(cur)]
            : uint8_t(!(hasOcean && planet.ocean.oceanWet[size_t(cur)] != 0));
        inland[size_t(cur)] = ans;
        for (int32_t c : path) inland[size_t(c)] = ans;
    }
    return inland;
}

} // namespace

SphereHypsometry measureSphereHypsometry(const planet::Planet& planet) {
    SphereHypsometry h{};
    if (!planet.grid || planet.topography.elevation.empty()) return h;
    const grid::IcoGrid& grid = *planet.grid;
    const int n = grid.cells;
    h.icoLevel = grid.level;
    h.hasOcean = planet.ocean.surfaceWater > 0.0 && planet.ocean.seaLevel > ocean::DryWaterLevel * 0.5 && planet.ocean.oceanWet.size() == size_t(n);
    h.surfaceWater1e18M3 = planet.ocean.surfaceWater / 1.0e18;

    const auto inland = endsInlandSphere(planet, h.hasOcean);
    double totalArea = 0.0, landArea = 0.0, oceanArea = 0.0, shelfArea = 0.0;
    double drySubZeroArea = 0.0, endorheicArea = 0.0;
    double landElevSum = 0.0, oceanElevSum = 0.0;
    double landFel = 0.0, landBas = 0.0, landSed = 0.0, landLid = 0.0, landKeel = 0.0;
    double shelfFel = 0.0, shelfBas = 0.0, shelfSed = 0.0;
    double ocnBas = 0.0, ocnLid = 0.0;

    std::vector<std::pair<double, double>> landSamples, oceanSamples;
    landSamples.reserve(size_t(n / 2));
    oceanSamples.reserve(size_t(n));

    const double spanKm = std::max(1.0, grid.meanSpacing / 1000.0);
    int maxLandIdx = -1;
    double maxLandRel = -1e30;
    for (int i = 0; i < n; ++i) {
        const size_t idx = size_t(i);
        const double a = grid.area[idx];
        totalArea += a;
        const bool isOcean = h.hasOcean && planet.ocean.oceanWet[idx] != 0;
        const double rel = h.hasOcean ? double(planet.topography.elevation[idx]) - planet.ocean.seaLevel : double(planet.topography.elevation[idx]);
        const double fKm = (!planet.crust.felsic.empty() ? planet.crust.felsic[idx] / a : 0.0) / 1000.0;
        const double bKm = (!planet.crust.basalt.empty() ? planet.crust.basalt[idx] / a : 0.0) / 1000.0;
        const double sKm = (!planet.crust.sediment.empty() ? isostasy::sedimentVolume(planet, idx) / a : 0.0) / 1000.0;
        const double lidKm = lithosphereDepthAt(planet, idx) / 1000.0;
        const double keel = cratonShareAt(planet, idx);

        if (isOcean) {
            oceanArea += a;
            oceanElevSum += a * rel;
            ocnBas += a * bKm;
            ocnLid += a * lidKm;
            oceanSamples.emplace_back(rel, a);
            if (rel >= -200.0) {
                shelfArea += a;
                shelfFel += a * fKm;
                shelfBas += a * bKm;
                shelfSed += a * sKm;
            }
        } else {
            landArea += a;
            landElevSum += a * rel;
            landFel += a * fKm;
            landBas += a * bKm;
            landSed += a * sKm;
            landLid += a * lidKm;
            landKeel += a * keel;
            landSamples.emplace_back(rel, a);
            if (rel > maxLandRel) {
                maxLandRel = rel;
                maxLandIdx = i;
            }
            if (h.hasOcean && rel < 0.0) drySubZeroArea += a;
            if (inland[idx]) endorheicArea += a;
            size_t band = 0;
            while (band < 6 && rel >= ElevBands[band]) ++band;
            h.bands[band] += a;

            // Meybeck et al. (2001) relief roughness: 1-ring elevation range divided by 1-ring half-diameter
            // (~meanSpacing, ~223 km on authoritative L5 vs Meybeck's 0.5 deg ~55 km regional window).
            double lo = double(planet.topography.elevation[idx]), hi = lo;
            const uint8_t deg = grid.degree[idx];
            for (uint8_t k = 0; k < deg; ++k) {
                const double nz = double(planet.topography.elevation[size_t(grid.neighbors[idx][k])]);
                lo = std::min(lo, nz);
                hi = std::max(hi, nz);
            }
            const double rr = (hi - lo) / spanKm;
            if (rr < 5.0) h.plains += a;
            else if (rel < 200.0) (rr < 20.0 ? h.lowlands : h.hills) += a;
            else if (rel < 500.0) h.hills += a;
            else if (rr > (rel > 2000.0 ? 40.0 : 20.0)) h.mountains += a;
            else h.plateaus += a;
        }
    }

    if (totalArea > 0.0) {
        h.landShare = landArea / totalArea;
        h.shelfShareOfPlanet = shelfArea / totalArea;
    }
    if (landArea > 0.0) {
        const double inv = 1.0 / landArea;
        h.drySubZeroShare = drySubZeroArea * inv;
        h.endorheicShare = endorheicArea * inv;
        h.meanLandM = landElevSum * inv;
        for (double& b : h.bands) b *= inv;
        h.plains *= inv;
        h.lowlands *= inv;
        h.hills *= inv;
        h.plateaus *= inv;
        h.mountains *= inv;
        h.landMeanFelsicKm = landFel * inv;
        h.landMeanBasaltKm = landBas * inv;
        h.landMeanSedKm = landSed * inv;
        h.landMeanLidKm = landLid * inv;
        h.landMeanCratonKeel = landKeel * inv;
        std::stable_sort(landSamples.begin(), landSamples.end(), [](const auto& x, const auto& y) { return x.first < y.first; });
        h.landQuartilesM[0] = weightedQuantile(landSamples, landArea, 0.25);
        h.landQuartilesM[1] = weightedQuantile(landSamples, landArea, 0.50);
        h.landQuartilesM[2] = weightedQuantile(landSamples, landArea, 0.75);
        h.landP95M = weightedQuantile(landSamples, landArea, 0.95);
        h.landMaxM = landSamples.back().first;
        if (maxLandIdx >= 0) {
            const size_t mi = size_t(maxLandIdx);
            const double ma = grid.area[mi];
            h.maxCellFelKm = (!planet.crust.felsic.empty() ? planet.crust.felsic[mi] / ma : 0.0) / 1000.0;
            h.maxCellBasKm = (!planet.crust.basalt.empty() ? planet.crust.basalt[mi] / ma : 0.0) / 1000.0;
            h.maxCellSedKm = (!planet.crust.sediment.empty() ? isostasy::sedimentVolume(planet, mi) / ma : 0.0) / 1000.0;
            h.maxCellMagmaKm = (!planet.crust.magmaticCrust.empty()
                ? (planet.crust.magmaticCrust[mi].lava.volume + planet.crust.magmaticCrust[mi].intrusion.volume
                   + planet.crust.magmaticCrust[mi].felsic.volume) / ma
                : 0.0) / 1000.0;
            h.maxCellLidKm = lithosphereDepthAt(planet, mi) / 1000.0;
        }
    }
    if (oceanArea > 0.0) {
        const double inv = 1.0 / oceanArea;
        h.meanOceanM = oceanElevSum * inv;
        h.shelfShareOfOcean = shelfArea * inv;
        h.oceanMeanBasaltKm = ocnBas * inv;
        h.oceanMeanLidKm = ocnLid * inv;
        std::stable_sort(oceanSamples.begin(), oceanSamples.end(), [](const auto& x, const auto& y) { return x.first < y.first; });
        h.oceanMinM = oceanSamples.front().first;
        h.oceanMedianM = weightedQuantile(oceanSamples, oceanArea, 0.50);
    }
    if (shelfArea > 0.0) {
        const double inv = 1.0 / shelfArea;
        h.shelfMeanFelsicKm = shelfFel * inv;
        h.shelfMeanBasaltKm = shelfBas * inv;
        h.shelfMeanSedKm = shelfSed * inv;
    }
    return h;
}

SphereHypsometryGate checkSphereHypsometry(const SphereHypsometry& h) {
    SphereHypsometryGate gate{true, {}};
    const auto require = [&](bool ok, const char* msg) {
        if (!ok) {
            gate.passed = false;
            gate.failures.emplace_back(msg);
        }
    };
    require(h.hasOcean, "planet must have a liquid ocean");
    require(h.landShare >= 0.18 && h.landShare <= 0.45, "land share outside Earth-like 18-45%");
    require(h.bands[0] >= 0.12, "lowlands <200 m below 12% of land (Earth ~29%)");
    require(h.bands[0] + h.bands[1] >= 0.32, "land <=500 m below 32% of land (Earth ~57%)");
    require(h.landQuartilesM[1] >= 180.0 && h.landQuartilesM[1] <= 900.0,
            "median land elevation outside 180-900 m (Earth ~408 m)");
    require(h.meanLandM >= 300.0 && h.meanLandM <= 1200.0,
            "mean land elevation outside 300-1200 m (Earth ~673 m)");
    require(h.landP95M >= 1200.0 && h.landP95M <= 5000.0,
            "land P95 elevation outside 1200-5000 m");
    require(h.landMaxM <= 12000.0,
            "peak land elevation exceeds 12000 m (runaway crustal or sediment spike)");
    require(h.shelfShareOfOcean >= 0.015, "continental shelf (0 to -200 m) below 1.5% of ocean (Earth ~7.5%)");
    require(h.plains + h.lowlands + h.hills >= 0.30, "plains/lowlands/hills share below 30% (Earth ~62%)");
    require(h.plateaus + h.mountains >= 0.12, "plateaus/mountains share below 12% of land (Earth ~38%)");
    return gate;
}

void printSphereHypsometry(const SphereHypsometry& h, const SphereHypsometryGate* gate) {
    std::printf("Hypsometry & Relief (vs Earth reference-landscapes.md):\n");
    std::printf("  land=%.1f%% (Earth 29%%) | shelf(0..-200m)=%.1f%% of ocean (Earth ~7.5%%, %.1f%% planet) | dry<0m=%.2f%% | endorheic=%.1f%% (Earth 13%%)\n",
        100.0 * h.landShare, 100.0 * h.shelfShareOfOcean, 100.0 * h.shelfShareOfPlanet,
        100.0 * h.drySubZeroShare, 100.0 * h.endorheicShare);
    std::printf("  land bands: <200m=%.1f%%(29) 200-500=%.1f%%(28) 500-1k=%.1f%%(24) 1-2k=%.1f%%(13) 2-3k=%.1f%%(3) 3-4k=%.1f%%(1) >4k=%.1f%%(2)\n",
        100.0 * h.bands[0], 100.0 * h.bands[1], 100.0 * h.bands[2], 100.0 * h.bands[3],
        100.0 * h.bands[4], 100.0 * h.bands[5], 100.0 * h.bands[6]);
    std::printf("  land elev: mean=%.0f m (673) | Q25/Q50/Q75=%.0f/%.0f/%.0f m (161/408/846) | P95=%.0f max=%.0f m | ocn mean=%.0f med=%.0f min=%.0f m\n",
        h.meanLandM, h.landQuartilesM[0], h.landQuartilesM[1], h.landQuartilesM[2],
        h.landP95M, h.landMaxM, h.meanOceanM, h.oceanMedianM, h.oceanMinM);
    std::printf("  Meybeck: plains=%.1f%%(25) lowlands=%.1f%%(14) hills=%.1f%%(23) plateaus=%.1f%%(13) mountains=%.1f%%(25)\n",
        100.0 * h.plains, 100.0 * h.lowlands, 100.0 * h.hills, 100.0 * h.plateaus, 100.0 * h.mountains);
    std::printf("  Columns: land(fel=%.1f bas=%.1f sed=%.2f lid=%.1f km keel=%.2f) | shelf(fel=%.1f bas=%.1f sed=%.2f km) | ocn(bas=%.1f lid=%.1f km) | surfH2O=%.3f e18 m3\n",
        h.landMeanFelsicKm, h.landMeanBasaltKm, h.landMeanSedKm, h.landMeanLidKm, h.landMeanCratonKeel,
        h.shelfMeanFelsicKm, h.shelfMeanBasaltKm, h.shelfMeanSedKm,
        h.oceanMeanBasaltKm, h.oceanMeanLidKm, h.surfaceWater1e18M3);
    std::printf("  MaxCell: elev=%.0f m (fel=%.1f bas=%.1f sed=%.2f magma=%.2f lid=%.1f km)\n",
        h.landMaxM, h.maxCellFelKm, h.maxCellBasKm, h.maxCellSedKm, h.maxCellMagmaKm, h.maxCellLidKm);
    if (gate) {
        std::printf("  Hypsometry gate: %s\n", gate->passed ? "PASS" : "FAIL");
        for (const auto& f : gate->failures) std::printf("    - %s\n", f.c_str());
    }
}

} // namespace derivean::sim
