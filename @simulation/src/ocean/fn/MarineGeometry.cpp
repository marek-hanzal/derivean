#include "ocean/fn/Marine.hpp"

#include "geometry/constant/Sphere.hpp"
#include "grid/type/IcoGrid.hpp"
#include "ocean/constant/SeaLevel.hpp"
#include "ocean/fn/MarineInternal.hpp"
#include "ocean/fn/WaterBasins.hpp"
#include "sphere/type/SphereRiverWater.hpp"

#include <algorithm>
#include <cmath>
#include <span>
#include <stdexcept>

namespace derivean::ocean {
namespace {

void selectReferenceOcean(planet::Planet& planet, std::span<const double> head, MarineWorkspace& ws) {
    const grid::IcoGrid& grid = *planet.grid;
    const int32_t n = grid.cells;
    ws.label.assign(size_t(n), -1);
    double largest = 0.0;
    int32_t first = -1;
    for (int32_t cell = 0; cell < n; ++cell) {
        if (head[size_t(cell)] == DryWaterLevel || ws.label[size_t(cell)] >= 0) continue;
        ws.basin.assign(1, cell);
        ws.label[size_t(cell)] = cell;
        double volume = 0.0;
        for (size_t k = 0; k < ws.basin.size(); ++k) {
            const int32_t at = ws.basin[k];
            const double atHead = head[size_t(at)];
            volume += planet.ocean.marineCellM3[size_t(at)];
            const uint8_t deg = grid.degree[size_t(at)];
            const auto& nbrs = grid.neighbors[size_t(at)];
            for (int s = 0; s < deg; ++s) {
                const int32_t next = nbrs[s];
                if (ws.label[size_t(next)] >= 0 || head[size_t(next)] != atHead) continue;
                ws.label[size_t(next)] = cell;
                ws.basin.push_back(next);
            }
        }
        if (volume > largest) {
            largest = volume;
            first = cell;
        }
    }
    // The one-head tide model uses the largest connected volume. Its choice
    // labels an existing body and never participates in moving water.
    planet.ocean.seaLevel = first < 0 ? DryWaterLevel : head[size_t(first)];
    planet.ocean.marineSourceCell = first;
    for (int32_t cell = 0; cell < n; ++cell) {
        const int32_t lbl = ws.label[size_t(cell)];
        if (lbl < 0) continue;
        if (lbl == first) planet.ocean.oceanWet[size_t(cell)] = 1;
        else planet.ocean.marinePoolLevel[size_t(cell)] = head[size_t(cell)];
    }
}

} // namespace

void settleStandingWater(planet::Planet& planet, bool calculateTides, bool publishGeometry,
                         core::Workers* workers) {
    const grid::IcoGrid& grid = *planet.grid;
    const auto n = size_t(grid.cells);
    planet.ocean.oceanWet.assign(n, 0);
    planet.ocean.marinePoolLevel.assign(n, DryWaterLevel);
    planet.ocean.seaLevel = DryWaterLevel;
    if (planet.hydrology.freshwaterCellM3.empty()) {
        planet.hydrology.freshwaterCellM3.resize(n);
        if (planet.hydrology.freshwaterLevel.size() == n)
            for (size_t c = 0; c < n; ++c)
                planet.hydrology.freshwaterCellM3[c] = std::max(0.0, planet.hydrology.freshwaterLevel[c] - planet.topography.elevation[c]) * grid.area[c];
    }
    planet.hydrology.freshwaterLevel.assign(n, DryWaterLevel);
    planet.hydrology.freshwaterVolume = 0.0;
    if (planet.ocean.surfaceWater <= 0.0 || n == 0) {
        planet.ocean.marineSourceCell = -1;
        std::fill(planet.ocean.marineCellM3.begin(), planet.ocean.marineCellM3.end(), 0.0);
        std::fill(planet.hydrology.freshwaterCellM3.begin(), planet.hydrology.freshwaterCellM3.end(), 0.0);
        std::fill(planet.hydrology.freshwaterLevel.begin(), planet.hydrology.freshwaterLevel.end(), DryWaterLevel);
        if (publishGeometry || calculateTides) publishMarineGeometry(planet, calculateTides);
        return;
    }

    if (trySettleGlobalOceanFast(planet, calculateTides, publishGeometry)) return;

    auto& ws = marineWorkspace();
    ws.head.resize(n);
    settleWaterBasins(grid, std::span<const float>(planet.topography.elevation),
                      planet.ocean.marineCellM3, planet.hydrology.freshwaterCellM3, ws.head, workers);

    double freshSum = 0.0, freshRem = 0.0;
    double marineSum = 0.0, marineRem = 0.0;
    for (size_t c = 0; c < n; ++c) {
        const double f = planet.hydrology.freshwaterCellM3[c];
        const double m = planet.ocean.marineCellM3[c];
        const bool fresh = f > 0.0;
        planet.hydrology.freshwaterLevel[c] = fresh ? ws.head[c] : DryWaterLevel;
        if (fresh) ws.head[c] = DryWaterLevel;
        const double fn = freshSum + (f - freshRem);
        freshRem = (fn - freshSum) - (f - freshRem);
        freshSum = fn;
        const double mn = marineSum + (m - marineRem);
        marineRem = (mn - marineSum) - (m - marineRem);
        marineSum = mn;
    }
    planet.hydrology.freshwaterVolume = freshSum;
    const double running = planet.riverWater ? planet.riverWater->volumeM3 : 0.0;
    const double stored = marineSum + freshSum + running;
    const double allowance = 1.0e-12 * std::max({planet.ledger.waterInventory, stored, planet.ocean.surfaceWater});
    if (std::abs(stored - planet.ocean.surfaceWater) > allowance)
        throw std::logic_error("standing and running water do not match the condensed inventory");
    // All physical transfers already happened at their source or sink. Close
    // the scalar phase reservoir against the spatial stock within roundoff.
    planet.ocean.surfaceWater = stored;
    selectReferenceOcean(planet, ws.head, ws);
    if (publishGeometry || calculateTides) publishMarineGeometry(planet, calculateTides);
}

void publishMarineGeometry(planet::Planet& planet, bool calculateTides) {
    const grid::IcoGrid& grid = *planet.grid;
    planet.ocean.oceanMask.assign(size_t(grid.cells), 0.0f);
    astronomy::WetTideMoments moments{};
    if (planet.ocean.seaLevel != DryWaterLevel) moments.radius = geometry::PlanetRadius + planet.ocean.seaLevel;
    for (int32_t cell = 0; cell < grid.cells; ++cell) {
        if (planet.ocean.oceanWet[cell]) {
            planet.ocean.oceanMask[cell] = 1.0f;
            if (!calculateTides) continue;
            const double area = grid.area[cell];
            const geometry::Vec3 u = grid.centre[cell];
            const double axes[]{u.x, u.y, u.z};
            moments.wetArea += area;
            for (int p = 0; p < 3; ++p) {
                moments.m1[p] += area * axes[p];
                for (int q = 0; q < 3; ++q) {
                    const double weight = area * axes[p] * axes[q];
                    moments.m2[p][q] += weight;
                    for (int r = 0; r < 3; ++r) moments.m3[p][q][r] += weight * axes[r];
                }
            }
        }
    }
    if (moments.wetArea > 0.0) {
        const double inverseArea = 1.0 / moments.wetArea;
        for (int p = 0; p < 3; ++p) {
            moments.m1[p] *= inverseArea;
            for (int q = 0; q < 3; ++q) {
                moments.m2[p][q] *= inverseArea;
                for (int r = 0; r < 3; ++r) moments.m3[p][q][r] *= inverseArea;
            }
        }
    }
    planet.ocean.tideMoments = moments;
}

} // namespace derivean::ocean
