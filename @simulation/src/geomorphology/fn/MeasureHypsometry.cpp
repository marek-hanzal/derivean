#include "geomorphology/fn/Hypsometry.hpp"

#include "grid/fn/IcoGrid.hpp"
#include "ocean/constant/SeaLevel.hpp"
#include "ocean/fn/Marine.hpp"
#include "tectonics/fn/ColumnLoad.hpp"
#include "tectonics/fn/LidCooling.hpp"
#include "tectonics/fn/CrustCut.hpp"

#include <algorithm>
#include <cmath>
#include <utility>
#include <vector>

namespace derivean::geomorphology {
namespace detail {
Hypsometry measureRegriddedHypsometry(const HypsometryInput& src, Hypsometry (*measureFn)(const HypsometryInput&));
} // namespace detail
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

bool isMarineFlooded(const HypsometryInput& input, size_t idx, bool hasOcean) {
    if (hasOcean && input.ocean.oceanWet[idx] != 0) return true;
    const double elev = double(input.topography.elevation[idx]);
    if (ocean::marineLevelAt(input.ocean, input.topography.elevation, idx) > elev) return true;
    if (idx < input.ocean.marineCellM3.size() && input.ocean.marineCellM3[idx] > 0.0) return true;
    return false;
}

bool isLakeFlooded(const HypsometryInput& input, size_t idx) {
    return idx < input.freshwaterLevel.size()
        && double(input.freshwaterLevel[idx]) > double(input.topography.elevation[idx]);
}

// Steepest-descent connectivity to ocean cells on the planet grid (Meybeck et al. 2001).
std::vector<uint8_t> endsInland(const HypsometryInput& input, bool hasOcean) {
    const grid::IcoGrid& grid = *input.grid;
    const int n = grid.cells;
    std::vector<int32_t> next(size_t(n), -1);
    for (int i = 0; i < n; ++i) {
        if (isMarineFlooded(input, size_t(i), hasOcean)) continue;
        double lowest = double(input.topography.elevation[size_t(i)]);
        int32_t best = -1;
        const uint8_t deg = grid.degree[size_t(i)];
        for (uint8_t k = 0; k < deg; ++k) {
            const int32_t nb = grid.neighbors[size_t(i)][k];
            const double z = double(input.topography.elevation[size_t(nb)]);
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
            : uint8_t(!isMarineFlooded(input, size_t(cur), hasOcean));
        inland[size_t(cur)] = ans;
        for (int32_t c : path) inland[size_t(c)] = ans;
    }
    return inland;
}

} // namespace

Hypsometry measureHypsometry(const HypsometryInput& input) {
    Hypsometry h{};
    if (!input.grid || input.topography.elevation.empty()) return h;
    // Conservatively restrict finer grids onto the ~223 km NOAA ETOPO1 comparison filter
    // so legacy and multi-resolution grids are measured under the exact same spatial filter.
    constexpr double EarthRefSpacingThresholdM = 160'000.0;
    if (input.grid->meanSpacing < EarthRefSpacingThresholdM) {
        return detail::measureRegriddedHypsometry(input, &measureHypsometry);
    }
    const grid::IcoGrid& grid = *input.grid;
    const int n = grid.cells;
    h.icoLevel = grid.level;
    h.comparisonSpacingKm = grid.meanSpacing / 1000.0;
    h.hasOcean = input.ocean.surfaceWater > 0.0 && input.ocean.seaLevel > ocean::DryWaterLevel * 0.5 && input.ocean.oceanWet.size() == size_t(n);
    h.surfaceWater1e18M3 = input.ocean.surfaceWater / 1.0e18;

    const auto inland = endsInland(input, h.hasOcean);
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
        const bool isMarine = isMarineFlooded(input, idx, h.hasOcean);
        const bool isLake = !isMarine && isLakeFlooded(input, idx);
        const double rel = h.hasOcean ? double(input.topography.elevation[idx]) - input.ocean.seaLevel : double(input.topography.elevation[idx]);
        const double fKm = (!input.crust.felsic.empty() ? input.crust.felsic[idx] / a : 0.0) / 1000.0;
        const double bKm = (!input.crust.basalt.empty() ? input.crust.basalt[idx] / a : 0.0) / 1000.0;
        const double sKm = (!input.crust.sediment.empty() ? tectonics::sedimentVolume(input.crust, idx) / a : 0.0) / 1000.0;
        const double lidKm = tectonics::lithosphereDepthAt(input.lid, input.lithosphereM, idx) / 1000.0;
        const double keel = tectonics::cratonShareAt(input.crust, idx);

        if (isMarine) {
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
        } else if (!isLake) {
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
            double lo = double(input.topography.elevation[idx]), hi = lo;
            const uint8_t deg = grid.degree[idx];
            for (uint8_t k = 0; k < deg; ++k) {
                const double nz = double(input.topography.elevation[size_t(grid.neighbors[idx][k])]);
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
            h.maxCellFelKm = (!input.crust.felsic.empty() ? input.crust.felsic[mi] / ma : 0.0) / 1000.0;
            h.maxCellBasKm = (!input.crust.basalt.empty() ? input.crust.basalt[mi] / ma : 0.0) / 1000.0;
            h.maxCellSedKm = (!input.crust.sediment.empty() ? tectonics::sedimentVolume(input.crust, mi) / ma : 0.0) / 1000.0;
            h.maxCellMagmaKm = (!input.crust.magmaticCrust.empty()
                ? (input.crust.magmaticCrust[mi].lava.volume + input.crust.magmaticCrust[mi].intrusion.volume
                   + input.crust.magmaticCrust[mi].felsic.volume) / ma
                : 0.0) / 1000.0;
            h.maxCellLidKm = tectonics::lithosphereDepthAt(input.lid, input.lithosphereM, mi) / 1000.0;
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

} // namespace derivean::geomorphology
