#include "geomorphology/fn/Hypsometry.hpp"

#include <cstdio>

namespace derivean::geomorphology {

HypsometryGate checkHypsometry(const Hypsometry& h) {
    HypsometryGate gate{true, {}};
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

void printHypsometry(const Hypsometry& h, const HypsometryGate* gate) {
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

} // namespace derivean::geomorphology
