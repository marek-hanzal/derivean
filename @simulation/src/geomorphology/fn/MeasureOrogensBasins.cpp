#include "geomorphology/fn/MacroDiagnostics.hpp"

#include "core/fn/Exact.hpp"
#include "geometry/constant/Sphere.hpp"
#include "tectonics/type/StructuralFabric.hpp"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <vector>

namespace derivean::geomorphology {
namespace {

constexpr double OrogenThresholdM = 1000.0;

double percentileSorted(const std::vector<double>& sorted, double q) {
    if (sorted.empty()) return 0.0;
    const size_t idx = size_t(std::clamp(q, 0.0, 1.0) * double(sorted.size() - 1));
    return sorted[idx];
}

// Great-circle span (km) of a connected component using two-pass farthest-point sweep on S^2.
double beltGreatCircleSpanKm(const grid::IcoGrid& grid, const std::vector<int>& comp) {
    if (comp.size() < 2) return std::sqrt(grid.area[size_t(comp[0])]) / 1000.0;
    auto farthestFrom = [&](int seedCell) {
        const geometry::Vec3 u0 = grid.centre[size_t(seedCell)];
        int best = seedCell;
        double minDot = 2.0;
        for (int c : comp) {
            const double d = dot(u0, grid.centre[size_t(c)]);
            if (d < minDot) {
                minDot = d;
                best = c;
            }
        }
        return std::pair{best, std::clamp(minDot, -1.0, 1.0)};
    };
    const auto [endA, unusedDot] = farthestFrom(comp.front());
    const auto [endB, minDot] = farthestFrom(endA);
    (void)unusedDot;
    (void)endB;
    const double arcKm = core::exact::acos(minDot) * (geometry::PlanetRadius / 1000.0);
    return std::max(arcKm, grid.meanSpacing / 1000.0);
}

} // namespace

OrogenBasinDiag measureOrogensAndBasins(const MacroDiagInput& input, bool hasOcean) {
    OrogenBasinDiag out{};
    if (!input.grid) return out;
    const grid::IcoGrid& g = *input.grid;
    const int n = g.cells;
    if (input.topography.elevation.size() != size_t(n)) return out;
    const bool oceanReady = hasOcean && input.ocean.oceanWet.size() == size_t(n);

    std::vector<uint8_t> isOrogen(size_t(n), 0);
    std::vector<int8_t> spikeSign(size_t(n), 0);
    std::vector<double> localRel, regionalRel, spikes;
    localRel.reserve(size_t(n / 3));
    regionalRel.reserve(size_t(n / 3));
    spikes.reserve(size_t(n / 3));

    const bool hasFabric = input.tectonics.fabric.cells.size() == size_t(n);
    double landArea = 0.0, orogenArea = 0.0;
    double forelandA = 0.0, riftA = 0.0, pullApartA = 0.0;
    double sutureA = 0.0, arcA = 0.0, stableA = 0.0;

    for (int i = 0; i < n; ++i) {
        const size_t idx = size_t(i);
        const bool isOcean = oceanReady && input.ocean.oceanWet[idx] != 0;
        if (isOcean) continue;
        const double a = g.area[idx];
        landArea += a;
        const double zi = double(input.topography.elevation[idx]);
        const double rel = oceanReady ? zi - input.ocean.seaLevel : zi;
        if (rel >= OrogenThresholdM) {
            isOrogen[idx] = 1;
            orogenArea += a;
        }
        if (hasFabric) {
            const auto& cf = input.tectonics.fabric.cells[idx];
            if (cf.regime == tectonics::TectonicRegime::ActiveRift || cf.boundary == tectonics::BoundaryClass::Rift)
                riftA += a;
            if (cf.boundary == tectonics::BoundaryClass::PullApart)
                pullApartA += a;
            if (cf.boundary == tectonics::BoundaryClass::Suture)
                sutureA += a;
            if (cf.regime == tectonics::TectonicRegime::VolcanicArc)
                arcA += a;
            if (cf.regime == tectonics::TectonicRegime::StableInterior)
                stableA += a;
            if (cf.facies.forelandFlyschMolasse >= 0.25f)
                forelandA += a;
        }

        // 1-ring local relief (~223 km on L5), 2-ring regional relief (~446 km), and spike/Nyquist sensors.
        double lo1 = zi, hi1 = zi, lo2 = zi, hi2 = zi;
        double nbMean = 0.0;
        int landNb = 0;
        const uint8_t deg = g.degree[idx];
        for (uint8_t k = 0; k < deg; ++k) {
            const size_t nb = size_t(g.neighbors[idx][k]);
            const double zn = double(input.topography.elevation[nb]);
            lo1 = std::min(lo1, zn);
            hi1 = std::max(hi1, zn);
            lo2 = std::min(lo2, zn);
            hi2 = std::max(hi2, zn);
            if (!(oceanReady && input.ocean.oceanWet[nb] != 0)) {
                nbMean += zn;
                ++landNb;
            }
            const uint8_t deg2 = g.degree[nb];
            for (uint8_t j = 0; j < deg2; ++j) {
                const double z2 = double(input.topography.elevation[size_t(g.neighbors[nb][j])]);
                lo2 = std::min(lo2, z2);
                hi2 = std::max(hi2, z2);
            }
        }
        localRel.push_back(hi1 - lo1);
        regionalRel.push_back(hi2 - lo2);
        if (landNb > 0) {
            const double dev = zi - nbMean / double(landNb);
            if (dev > 0.0 && landNb >= int(deg) - 1) {
                out.max1CellSpikeM = std::max(out.max1CellSpikeM, dev);
                spikes.push_back(dev);
            }
            if (dev > 250.0) spikeSign[idx] = 1;
            else if (dev < -250.0) spikeSign[idx] = -1;
        }
    }

    if (landArea > 0.0) {
        const double inv = 1.0 / landArea;
        out.orogenCellShare = orogenArea * inv;
        out.forelandShare = forelandA * inv;
        out.riftShare = riftA * inv;
        out.pullApartShare = pullApartA * inv;
        out.sutureShare = sutureA * inv;
        out.volcanicArcShare = arcA * inv;
        out.stableInteriorShare = stableA * inv;
    }

    std::sort(localRel.begin(), localRel.end());
    std::sort(regionalRel.begin(), regionalRel.end());
    std::sort(spikes.begin(), spikes.end());
    out.localReliefP50M = percentileSorted(localRel, 0.50);
    out.localReliefP95M = percentileSorted(localRel, 0.95);
    out.regionalReliefP50M = percentileSorted(regionalRel, 0.50);
    out.regionalReliefP95M = percentileSorted(regionalRel, 0.95);
    out.p95SpikeM = percentileSorted(spikes, 0.95);

    int landEdges = 0, flipEdges = 0;
    for (const auto& e : g.edges) {
        if (oceanReady && (input.ocean.oceanWet[size_t(e.left)] != 0 || input.ocean.oceanWet[size_t(e.right)] != 0))
            continue;
        ++landEdges;
        const int8_t sa = spikeSign[size_t(e.left)];
        const int8_t sb = spikeSign[size_t(e.right)];
        if (sa != 0 && sb != 0 && sa == -sb) ++flipEdges;
    }
    out.nyquist2CellPct = landEdges > 0 ? 100.0 * double(flipEdges) / double(landEdges) : 0.0;

    // Connected component analysis of >= 1000 m mountain belts.
    std::vector<uint8_t> visited(size_t(n), 0);
    std::vector<int> stack, comp;
    double bestAreaKm2 = 0.0;
    for (int i = 0; i < n; ++i) {
        if (!isOrogen[size_t(i)] || visited[size_t(i)]) continue;
        comp.clear();
        stack.clear();
        stack.push_back(i);
        visited[size_t(i)] = 1;
        double areaKm2 = 0.0;
        double peakM = -1.0e9;
        while (!stack.empty()) {
            const int cur = stack.back();
            stack.pop_back();
            comp.push_back(cur);
            areaKm2 += g.area[size_t(cur)] / 1.0e6;
            const double rel = hasOcean
                ? double(input.topography.elevation[size_t(cur)]) - input.ocean.seaLevel
                : double(input.topography.elevation[size_t(cur)]);
            peakM = std::max(peakM, rel);
            const uint8_t deg = g.degree[size_t(cur)];
            for (uint8_t k = 0; k < deg; ++k) {
                const int nb = g.neighbors[size_t(cur)][k];
                if (isOrogen[size_t(nb)] && !visited[size_t(nb)]) {
                    visited[size_t(nb)] = 1;
                    stack.push_back(nb);
                }
            }
        }
        ++out.orogenBeltCount;
        out.maxBeltPeakM = std::max(out.maxBeltPeakM, peakM);
        const double lengthKm = beltGreatCircleSpanKm(g, comp);
        const double widthKm = std::max(1.0, areaKm2 / std::max(1.0, lengthKm));
        if (areaKm2 > bestAreaKm2) {
            bestAreaKm2 = areaKm2;
            out.maxBeltLengthKm = lengthKm;
            out.meanBeltWidthKm = widthKm;
            out.maxBeltAspectRatio = lengthKm / widthKm;
        }
    }
    return out;
}

} // namespace derivean::geomorphology
