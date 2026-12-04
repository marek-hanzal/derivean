#pragma once

#include "geomorphology/type/GeomorphologyContext.hpp"

#include <string>
#include <vector>

namespace derivean::geomorphology {

// Area-weighted global hypsometry, shelf/basin shares, Meybeck (2001) relief classes
// and continental column structure for a Planet (docs/reference-landscapes.md).
struct Hypsometry {
    bool hasOcean{false};
    int icoLevel{};
    double comparisonSpacingKm{223.162}; // spatial filter spacing (km) at which metrics were evaluated
    bool regriddedToReference{false};    // true when a finer grid was conservatively filtered to ETOPO1 reference scale
    double landShare{};            // area share of non-ocean cells
    double drySubZeroShare{};      // share of land area below sea level
    double bands[7]{};             // land area shares: <200, 200-500, 500-1000, 1000-2000, 2000-3000, 3000-4000, >4000 m
    double meanLandM{};            // area-weighted mean land elevation above sea level
    double landQuartilesM[3]{};    // area-weighted Q25, Q50, Q75 (m above sea level)
    double landP95M{};
    double landMaxM{};
    double meanOceanM{};
    double oceanMinM{};
    double oceanMedianM{};
    double shelfShareOfOcean{};    // ocean area between 0 and -200 m depth
    double shelfShareOfPlanet{};   // planet area between 0 and -200 m depth
    double endorheicShare{};       // share of land area draining to no ocean (steepest descent)
    // Meybeck et al. (2001) coarse land relief classes (RR = local elevation range / half-span, m/km).
    double plains{};
    double lowlands{};
    double hills{};
    double plateaus{};
    double mountains{};
    // Column diagnostics (area-weighted means).
    double landMeanFelsicKm{};
    double landMeanBasaltKm{};
    double landMeanSedKm{};
    double landMeanLidKm{};
    double landMeanCratonKeel{};
    double shelfMeanFelsicKm{};
    double shelfMeanBasaltKm{};
    double shelfMeanSedKm{};
    double oceanMeanBasaltKm{};
    double oceanMeanLidKm{};
    double surfaceWater1e18M3{};
    double maxCellFelKm{}, maxCellBasKm{}, maxCellSedKm{}, maxCellMagmaKm{}, maxCellLidKm{};
};

struct HypsometryGate {
    bool passed{false};
    std::vector<std::string> failures;
};

Hypsometry measureHypsometry(const HypsometryInput& input);
HypsometryGate checkHypsometry(const Hypsometry& h);
void printHypsometry(const Hypsometry& h, const HypsometryGate* gate = nullptr);

} // namespace derivean::geomorphology
