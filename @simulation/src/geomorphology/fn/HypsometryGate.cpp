#include "geomorphology/fn/Hypsometry.hpp"

#include "geomorphology/constant/EarthReference220km.hpp"

#include <cmath>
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
    // Envelopes anchored on NOAA ETOPO1 conservatively regridded onto the ~223.2 km reference filter
    // (EarthReference220kmBedrock / EarthReference220kmIceSurface in EarthReference220km.hpp, docs/credits/reference-data.md).
    constexpr double EarthRefSpacingKm = 223.162;
    require(std::abs(h.comparisonSpacingKm - EarthRefSpacingKm) <= 5.0,
            "ETOPO1 hypsometry gate requires elevation filtered to the ~223 km reference spatial scale");
    require(h.hasOcean, "planet must have a liquid ocean");
    require(h.landShare >= 0.12 && h.landShare <= 0.55,
            "land share outside Earth-like ~223 km 12-55% (ETOPO1 220 km reference ~28-29%)");
    require(h.bands[0] >= 0.10, "lowlands <200 m below 10% of land (ETOPO1 220 km reference ~29%)");
    require(h.bands[0] + h.bands[1] >= 0.28, "land <=500 m below 28% of land (ETOPO1 220 km reference ~61%)");
    require(h.landQuartilesM[1] >= 120.0 && h.landQuartilesM[1] <= 1000.0,
            "median land elevation outside 120-1000 m (ETOPO1 220 km reference ~375-417 m)");
    require(h.meanLandM >= 250.0 && h.meanLandM <= 1300.0,
            "mean land elevation outside 250-1300 m (ETOPO1 220 km reference ~612-760 m)");
    require(h.landP95M >= 1000.0 && h.landP95M <= 5500.0,
            "land P95 elevation outside 1000-5500 m (ETOPO1 220 km reference ~1891-2873 m)");
    require(h.landMaxM <= 12000.0,
            "peak land elevation exceeds 12000 m (runaway crustal or sediment spike)");
    require(h.shelfShareOfOcean >= 0.012,
            "continental shelf (0 to -200 m) below 1.2% of ocean (ETOPO1 220 km reference ~4.5-4.9%)");
    require(h.plains + h.lowlands + h.hills >= 0.45,
            "plains/lowlands/hills share below 45% (ETOPO1 220 km reference ~80-84%)");
    require(h.plateaus + h.mountains >= 0.05,
            "plateaus/mountains share below 5% of land (ETOPO1 220 km reference ~16-20%)");
    return gate;
}

void printHypsometry(const Hypsometry& h, const HypsometryGate* gate) {
    const auto& ref = EarthReference220kmBedrock;
    std::printf("Hypsometry & Relief (vs ETOPO1 conservatively regridded on ~223 km reference):\n");
    std::printf("  land=%.1f%% (220km ref %.1f%%) | shelf(0..-200m)=%.1f%% of ocean (220km ref %.1f%%, %.1f%% planet) | dry<0m=%.2f%% | endorheic=%.1f%% (220km ref %.1f%%)\n",
        100.0 * h.landShare, 100.0 * ref.landShare,
        100.0 * h.shelfShareOfOcean, 100.0 * ref.shelfShareOfOcean, 100.0 * h.shelfShareOfPlanet,
        100.0 * h.drySubZeroShare, 100.0 * h.endorheicShare, 100.0 * ref.endorheicShare);
    std::printf("  land bands: <200m=%.1f%%(%.0f) 200-500=%.1f%%(%.0f) 500-1k=%.1f%%(%.0f) 1-2k=%.1f%%(%.0f) 2-3k=%.1f%%(%.0f) 3-4k=%.1f%%(%.0f) >4k=%.1f%%(%.0f)\n",
        100.0 * h.bands[0], 100.0 * ref.bands[0],
        100.0 * h.bands[1], 100.0 * ref.bands[1],
        100.0 * h.bands[2], 100.0 * ref.bands[2],
        100.0 * h.bands[3], 100.0 * ref.bands[3],
        100.0 * h.bands[4], 100.0 * ref.bands[4],
        100.0 * h.bands[5], 100.0 * ref.bands[5],
        100.0 * h.bands[6], 100.0 * ref.bands[6]);
    std::printf("  land elev: mean=%.0f m (%.0f) | Q25/Q50/Q75=%.0f/%.0f/%.0f m (%.0f/%.0f/%.0f) | P95=%.0f(%.0f) max=%.0f(%.0f) m | ocn mean=%.0f(%.0f) med=%.0f min=%.0f(%.0f) m\n",
        h.meanLandM, ref.meanLandM,
        h.landQuartilesM[0], h.landQuartilesM[1], h.landQuartilesM[2],
        ref.landQuartilesM[0], ref.landQuartilesM[1], ref.landQuartilesM[2],
        h.landP95M, ref.landP95M, h.landMaxM, ref.landMaxM,
        h.meanOceanM, ref.meanOceanM, h.oceanMedianM, h.oceanMinM, ref.oceanMinM);
    std::printf("  Meybeck(~223 km): plains=%.1f%%(%.1f) lowlands=%.1f%%(%.1f) hills=%.1f%%(%.1f) plateaus=%.1f%%(%.1f) mountains=%.1f%%(%.1f)\n",
        100.0 * h.plains, 100.0 * ref.plains,
        100.0 * h.lowlands, 100.0 * ref.lowlands,
        100.0 * h.hills, 100.0 * ref.hills,
        100.0 * h.plateaus, 100.0 * ref.plateaus,
        100.0 * h.mountains, 100.0 * ref.mountains);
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
