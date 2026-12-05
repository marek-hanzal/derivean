#pragma once

namespace derivean::geomorphology {

inline constexpr int EarthReferenceGridLevel = 5;

// Real Earth topographic & bathymetric reference metrics conservatively area-averaged from
// NOAA ETOPO1 (1 arc-minute, 21600 x 10800; Amante & Eakins 2009, doi:10.7289/V5C8276M)
// onto the ~223.2 km reference Voronoi grid (10,242 cells) with connected world-ocean
// flood-fill and evaluated by the identical measureHypsometry /
// measureOrogensAndBasins / measureMacroDiagnostics pipeline.
// See docs/credits/reference-data.md for provenance and dataset credits.
struct EarthReferenceMetrics {
    double landShare{};
    double shelfShareOfOcean{};
    double shelfShareOfPlanet{};
    double drySubZeroShare{};
    double endorheicShare{};
    double bands[7]{};            // <200, 200-500, 500-1000, 1000-2000, 2000-3000, 3000-4000, >4000 m
    double meanLandM{};
    double landQuartilesM[3]{};   // Q25, Q50, Q75
    double landP95M{};
    double landMaxM{};
    double meanOceanM{};
    double oceanMedianM{};
    double oceanMinM{};
    double oceanModeM{};
    double landModeM{};
    double bimodalPeakSeparationM{};
    // Meybeck et al. (2001) relief classes evaluated at ~223.2 km reference spacing.
    double plains{};
    double lowlands{};
    double hills{};
    double plateaus{};
    double mountains{};
    // Connected >= 1000 m orogen belts & multi-scale ~223 km reference relief.
    int orogenBeltCount{};
    double orogenCellShare{};
    double maxBeltLengthKm{};
    double meanBeltWidthKm{};
    double maxBeltAspectRatio{};
    double localReliefP50M{};
    double localReliefP95M{};
    double regionalReliefP50M{};
    double regionalReliefP95M{};
};

// NOAA ETOPO1 Bedrock (ice-free solid surface; raw 1-arcmin land=27.77%, shelfOfOcean=7.82%)
// conservatively area-averaged onto the ~223 km reference Voronoi grid (10,242 cells).
inline constexpr EarthReferenceMetrics EarthReference220kmBedrock{
    .landShare = 0.280864,
    .shelfShareOfOcean = 0.048814,
    .shelfShareOfPlanet = 0.035104,
    .drySubZeroShare = 0.013435,
    .endorheicShare = 0.476681,
    .bands = {0.291539, 0.319650, 0.208715, 0.135874, 0.019127, 0.010796, 0.014300},
    .meanLandM = 612.07,
    .landQuartilesM = {169.65, 375.08, 769.94},
    .landP95M = 1891.28,
    .landMaxM = 5300.26,
    .meanOceanM = -3633.21,
    .oceanMedianM = -4018.25,
    .oceanMinM = -6352.06,
    .oceanModeM = -4375.00,
    .landModeM = 125.00,
    .bimodalPeakSeparationM = 4500.00,
    .plains = 0.711795,
    .lowlands = 0.061688,
    .hills = 0.064050,
    .plateaus = 0.156877,
    .mountains = 0.005590,
    .orogenBeltCount = 25,
    .orogenCellShare = 0.180096,
    .maxBeltLengthKm = 6414.85,
    .meanBeltWidthKm = 1706.23,
    .maxBeltAspectRatio = 3.760,
    .localReliefP50M = 559.56,
    .localReliefP95M = 3399.47,
    .regionalReliefP50M = 1329.44,
    .regionalReliefP95M = 5229.92,
};

// NOAA ETOPO1 Ice Surface (Antarctica & Greenland ice included; raw 1-arcmin land=29.07%, shelfOfOcean=7.41%)
// conservatively area-averaged onto the ~223 km reference Voronoi grid (10,242 cells).
inline constexpr EarthReferenceMetrics EarthReference220kmIceSurface{
    .landShare = 0.293195,
    .shelfShareOfOcean = 0.045460,
    .shelfShareOfPlanet = 0.032132,
    .drySubZeroShare = 0.011285,
    .endorheicShare = 0.442201,
    .bands = {0.269039, 0.294068, 0.192280, 0.147395, 0.051068, 0.032452, 0.013698},
    .meanLandM = 760.32,
    .landQuartilesM = {184.98, 417.15, 976.67},
    .landP95M = 2872.86,
    .landMaxM = 5300.26,
    .meanOceanM = -3689.15,
    .oceanMedianM = -4047.57,
    .oceanMinM = -6352.06,
    .oceanModeM = -4375.00,
    .landModeM = 125.00,
    .bimodalPeakSeparationM = 4500.00,
    .plains = 0.683414,
    .lowlands = 0.057211,
    .hills = 0.063024,
    .plateaus = 0.189639,
    .mountains = 0.006713,
    .orogenBeltCount = 22,
    .orogenCellShare = 0.244613,
    .maxBeltLengthKm = 6414.85,
    .meanBeltWidthKm = 1706.23,
    .maxBeltAspectRatio = 3.760,
    .localReliefP50M = 603.23,
    .localReliefP95M = 3560.70,
    .regionalReliefP50M = 1443.60,
    .regionalReliefP95M = 5584.17,
};

} // namespace derivean::geomorphology
