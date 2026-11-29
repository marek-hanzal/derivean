#include "ui/fn/GlobeGeologySummary.hpp"

#include "sphere/fn/IcoGrid.hpp"
#include "sphere/fn/SphereQuery.hpp"
#include "sphere/fn/SphereVolumetrics.hpp"

#include <algorithm>
#include <cmath>
#include <cstdio>

namespace derivean::app {

GlobalGeologyDigest analyzeGlobalGeology(const derivean::sim::SpherePlanet& planet) {
    GlobalGeologyDigest out{};
    out.seed = planet.seed;
    out.ageMa = planet.time * 1e-6;
    if (!planet.grid || planet.elevation.empty()) return out;

    const derivean::sim::IcoGrid& grid = *planet.grid;
    const int n = grid.cells;
    const bool hasOcean = planet.surfaceWater > 0.0;
    const bool hasLakes = planet.freshwaterLevel.size() == size_t(n);
    const bool hasRivers = planet.riverDischarge.size() == size_t(n);
    const bool hasOceanMask = planet.oceanMask.size() == size_t(n);

    double oceanArea = 0.0, totalArea = 0.0;
    int32_t bestPeak = -1; double bestPeakScore = -1e18;
    int32_t bestVolc = -1; double bestVolcScore = -1e18;
    int32_t bestRift = -1; double bestRiftScore = -1e18;
    int32_t bestRiver = -1; double bestRiverScore = -1e18;
    int32_t bestLake = -1; double bestLakeScore = -1e18;
    int32_t bestCoast = -1; double bestCoastScore = -1e18;

    float maxElev = -1e9f, minElev = 1e9f;

    for (int32_t i = 0; i < n; ++i) {
        const size_t idx = size_t(i);
        const double elev = double(planet.elevation[idx]);
        const double relSea = hasOcean ? (elev - planet.seaLevel) : elev;
        const double area = grid.area[idx];
        totalArea += area;

        const bool isOcean = hasOcean && relSea <= 0.0 && (!hasOceanMask || planet.oceanMask[idx] > 0.5f);
        if (isOcean) oceanArea += area;

        maxElev = std::max(maxElev, float(relSea));
        minElev = std::min(minElev, float(relSea));

        const double magma = idx < planet.magmaShare.size() ? double(planet.magmaShare[idx]) : 0.0;
        const double div = idx < planet.divergence.size() ? double(planet.divergence[idx]) : 0.0;
        const derivean::sim::Basement base = planet.basement[idx];
        if (magma > 0.15) ++out.volcanicCells;

        const bool emergent = !isOcean;
        if (emergent && relSea > bestPeakScore) {
            bestPeakScore = relSea;
            bestPeak = i;
        }

        if (emergent && (magma > 0.04 || base == derivean::sim::Basement::Arc)) {
            const double vScore = magma * 2000.0 + (base == derivean::sim::Basement::Arc ? 450.0 : 0.0)
                                + std::clamp(relSea * 0.12, 0.0, 500.0);
            if (vScore > bestVolcScore) {
                bestVolcScore = vScore;
                bestVolc = i;
            }
        }

        if (emergent) {
            // Favor active continental rifts or dry sub-sea endorheic basins.
            const double drySubSea = (hasOcean && relSea < -10.0) ? (-relSea * 1.4) : 0.0;
            const double riftDrive = std::max(0.0, div * 1e9) * 350.0;
            const double rScore = drySubSea + riftDrive;
            if (rScore > 25.0 && rScore > bestRiftScore) {
                bestRiftScore = rScore;
                bestRift = i;
            }
        }

        if (emergent && hasRivers && planet.riverDischarge[idx] > 5e9 && relSea > 40.0) {
            const double rScore = std::log10(double(planet.riverDischarge[idx])) * 120.0
                                + std::min(relSea, 2500.0) * 0.15;
            if (rScore > bestRiverScore) {
                bestRiverScore = rScore;
                bestRiver = i;
            }
        }

        if (emergent && hasLakes && planet.freshwaterLevel[idx] > float(elev) + 0.5f) {
            ++out.lakeCells;
            const double depth = double(planet.freshwaterLevel[idx]) - elev;
            const double lScore = std::max(0.0, relSea) * 0.45 + depth * 18.0;
            if (lScore > bestLakeScore) {
                bestLakeScore = lScore;
                bestLake = i;
            }
        }

        if (emergent && hasOcean && relSea > 25.0 && relSea < 260.0) {
            bool touchesSea = false;
            const uint8_t deg = grid.degree[idx];
            for (uint8_t k = 0; k < deg; ++k) {
                const int32_t nb = grid.neighbors[idx][k];
                if (double(planet.elevation[size_t(nb)]) <= planet.seaLevel) {
                    touchesSea = true;
                    break;
                }
            }
            if (touchesSea) {
                const double cScore = relSea + (base == derivean::sim::Basement::Craton ? 80.0 : 0.0);
                if (cScore > bestCoastScore) {
                    bestCoastScore = cScore;
                    bestCoast = i;
                }
            }
        }
    }

    out.oceanPct = totalArea > 0.0 ? float(100.0 * oceanArea / totalArea) : 0.0f;
    out.peakElevM = maxElev > -1e8f ? maxElev : 0.0f;
    out.deepestM = minElev < 1e8f ? minElev : 0.0f;

    auto addCellLandmark = [&](int32_t cell, GeologyLandmarkKind kind, const char* badge, const char* label, const char* detail) {
        if (cell < 0) return;
        out.landmarks.push_back({kind, grid.centre[size_t(cell)], badge, label, detail});
    };

    char buf[96];
    if (bestPeak >= 0) {
        std::snprintf(buf, sizeof(buf), "Summit %+.0f m", bestPeakScore);
        addCellLandmark(bestPeak, GeologyLandmarkKind::Peak, "PEAK", "PEAK", buf);
    }
    if (bestVolc >= 0) {
        const size_t vIdx = size_t(bestVolc);
        const double magma = vIdx < planet.magmaShare.size() ? double(planet.magmaShare[vIdx]) * 100.0 : 0.0;
        std::snprintf(buf, sizeof(buf), "Volcanic %.0f%% melt", magma);
        addCellLandmark(bestVolc, GeologyLandmarkKind::Volcano, "VOLC", "VOLC", buf);
    }
    if (bestRift >= 0) {
        const double rel = double(planet.elevation[size_t(bestRift)]) - (hasOcean ? planet.seaLevel : 0.0);
        std::snprintf(buf, sizeof(buf), "Rift / Basin %+.0f m", rel);
        addCellLandmark(bestRift, GeologyLandmarkKind::Rift, "RIFT", "RIFT", buf);
    }
    if (bestRiver >= 0) {
        const double qM3s = double(planet.riverDischarge[size_t(bestRiver)]) / 31557600.0;
        std::snprintf(buf, sizeof(buf), "Canyon %.0f m3/s", qM3s);
        addCellLandmark(bestRiver, GeologyLandmarkKind::River, "RIVR", "RIVER", buf);
    }
    if (bestLake >= 0) {
        const double rel = double(planet.freshwaterLevel[size_t(bestLake)]) - (hasOcean ? planet.seaLevel : 0.0);
        std::snprintf(buf, sizeof(buf), "Lake %+.0f m ASL", rel);
        addCellLandmark(bestLake, GeologyLandmarkKind::Lake, "LAKE", "LAKE", buf);
    }

    // Locate a real deterministic sandstone arch on emergent craton terrain (bounded zero-alloc probe budget).
    bool foundArch = false;
    if (planet.time >= 400.0e6) {
        const int stride = std::max(1, n / 160);
        for (int32_t i = 0; i < n && !foundArch; i += stride) {
            const size_t idx = size_t(i);
            if (planet.basement[idx] != derivean::sim::Basement::Craton) continue;
            const double rel = hasOcean ? (double(planet.elevation[idx]) - planet.seaLevel) : double(planet.elevation[idx]);
            if (rel < 20.0) continue;
            if (const auto arch = derivean::sim::findNearestSphereArch(planet, grid.centre[idx], 1200.0)) {
                std::snprintf(buf, sizeof(buf), "Arch %.0fm span", arch->spanM);
                out.landmarks.push_back({GeologyLandmarkKind::Arch, arch->centerDir, "ARCH", "ARCH", buf});
                foundArch = true;
            }
        }
    }
    if (!foundArch && bestCoast >= 0) {
        const double rel = double(planet.elevation[size_t(bestCoast)]) - planet.seaLevel;
        std::snprintf(buf, sizeof(buf), "Sea Cliffs +%.0f m", rel);
        addCellLandmark(bestCoast, GeologyLandmarkKind::Coast, "CLIF", "CLIFF", buf);
    }

    return out;
}

const char* geologyLandmarkBadgeClass(GeologyLandmarkKind kind) {
    switch (kind) {
        case GeologyLandmarkKind::Peak:    return "geo-b-peak";
        case GeologyLandmarkKind::Volcano: return "geo-b-volc";
        case GeologyLandmarkKind::Rift:    return "geo-b-rift";
        case GeologyLandmarkKind::River:   return "geo-b-river";
        case GeologyLandmarkKind::Lake:    return "geo-b-lake";
        case GeologyLandmarkKind::Arch:    return "geo-b-arch";
        case GeologyLandmarkKind::Coast:   return "geo-b-coast";
    }
    return "geo-b-peak";
}

const char* geologyLandmarkPinClass(GeologyLandmarkKind kind) {
    switch (kind) {
        case GeologyLandmarkKind::Peak:    return "pin-geo-peak";
        case GeologyLandmarkKind::Volcano: return "pin-geo-volc";
        case GeologyLandmarkKind::Rift:    return "pin-geo-rift";
        case GeologyLandmarkKind::River:   return "pin-geo-river";
        case GeologyLandmarkKind::Lake:    return "pin-geo-lake";
        case GeologyLandmarkKind::Arch:    return "pin-geo-arch";
        case GeologyLandmarkKind::Coast:   return "pin-geo-coast";
    }
    return "pin-geo-peak";
}

} // namespace derivean::app
