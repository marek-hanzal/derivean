// Cohesive marine drawdown fast-path, global-ocean fast-path, standing-water settling and wet-tide geometry (320 lines).
#include "sphere/fn/SphereMarine.hpp"

#include "geometry/constant/Sphere.hpp"
#include "sphere/fn/SphereWaterBasins.hpp"
#include "sphere/type/SphereRiverWater.hpp"

#include "ocean/constant/SeaLevel.hpp"
#include <algorithm>
#include <cmath>
#include <limits>
#include <stdexcept>
#include <vector>

namespace derivean::sim {
namespace {

struct MarineWorkspace {
    std::vector<double> head;
    std::vector<double> nextMarine;
    std::vector<int32_t> label;
    std::vector<int32_t> basin;
};

MarineWorkspace& marineWorkspace() {
    static thread_local MarineWorkspace ws;
    return ws;
}

void selectReferenceOcean(planet::Planet& planet, std::span<const double> head, MarineWorkspace& ws) {
    const grid::IcoGrid& grid = *planet.grid;
    const int32_t n = grid.cells;
    ws.label.assign(size_t(n), -1);
    double largest = 0.0;
    int32_t first = -1;
    for (int32_t cell = 0; cell < n; ++cell) {
        if (head[size_t(cell)] == ocean::DryWaterLevel || ws.label[size_t(cell)] >= 0) continue;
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
    planet.ocean.seaLevel = first < 0 ? ocean::DryWaterLevel : head[size_t(first)];
    planet.ocean.marineSourceCell = first;
    for (int32_t cell = 0; cell < n; ++cell) {
        const int32_t lbl = ws.label[size_t(cell)];
        if (lbl < 0) continue;
        if (lbl == first) planet.ocean.oceanWet[size_t(cell)] = 1;
        else planet.ocean.marinePoolLevel[size_t(cell)] = head[size_t(cell)];
    }
}

} // namespace

bool settleMarineDrawdownFast(planet::Planet& planet, bool publishGeometry) {
    if (planet.ocean.marineCellM3.empty() || planet.ocean.surfaceWater <= 0.0 || planet.ocean.seaLevel == ocean::DryWaterLevel) return false;
    const grid::IcoGrid& grid = *planet.grid;
    const size_t n = size_t(grid.cells);
    if (planet.ocean.oceanWet.size() != n || planet.ocean.marinePoolLevel.size() != n) return false;

    // Verify no detached marine pool lost water and accumulate ocean totals in one pass.
    double oceanVol = 0.0, oceanVolRem = 0.0;
    double poolVol = 0.0, poolVolRem = 0.0;
    double oceanArea = 0.0, bedWeighted = 0.0;
    double maxOceanBed = -std::numeric_limits<double>::infinity();
    double minOceanBed = std::numeric_limits<double>::infinity();
    size_t lowestCell = n;

    for (size_t i = 0; i < n; ++i) {
        const double m = planet.ocean.marineCellM3[i];
        if (!std::isfinite(m) || m < 0.0) return false;
        if (planet.ocean.oceanWet[i]) {
            const double next = oceanVol + (m - oceanVolRem);
            oceanVolRem = (next - oceanVol) - (m - oceanVolRem);
            oceanVol = next;
            const double bed = double(planet.topography.elevation[i]);
            if (!std::isfinite(bed)) return false;
            const double a = grid.area[i];
            oceanArea += a;
            bedWeighted += a * bed;
            if (bed > maxOceanBed) maxOceanBed = bed;
            if (bed < minOceanBed) { minOceanBed = bed; lowestCell = i; }
        } else {
            const double poolHead = planet.ocean.marinePoolLevel[i];
            if (poolHead != ocean::DryWaterLevel) {
                const double expected = std::max(0.0, poolHead - double(planet.topography.elevation[i])) * grid.area[i];
                if (std::abs(m - expected) > 1.0e-12 * std::max(expected, 1.0)) return false;
                const double next = poolVol + (m - poolVolRem);
                poolVolRem = (next - poolVol) - (m - poolVolRem);
                poolVol = next;
            } else if (m > 0.0) {
                return false;
            }
        }
    }
    if (!(oceanArea > 0.0) || lowestCell >= n || oceanVol < poolVol) return false;

    const double newSeaLevel = (oceanVol + bedWeighted) / oceanArea;
    // If every currently wet ocean cell remains strictly submerged and sea level did
    // not rise over any shoreline sill, basin topology is mathematically invariant.
    if (!std::isfinite(newSeaLevel) || !(newSeaLevel > maxOceanBed) || newSeaLevel > planet.ocean.seaLevel
        || !((newSeaLevel - maxOceanBed) * oceanArea > 1.0e-9 * oceanVol)) return false;

    const double running = planet.riverWater ? planet.riverWater->volumeM3 : 0.0;
    const double preStored = oceanVol + poolVol + planet.hydrology.freshwaterVolume + running;
    const double preAllowance = 1.0e-12 * std::max({planet.ledger.waterInventory, preStored, planet.ocean.surfaceWater});
    if (std::abs(preStored - planet.ocean.surfaceWater) > preAllowance) return false;

    // Validate complete volume conservation on a staged copy before mutating planet.marineCellM3.
    auto& nextMarine = marineWorkspace().nextMarine;
    nextMarine.assign(planet.ocean.marineCellM3.begin(), planet.ocean.marineCellM3.end());
    double remaining = oceanVol;
    double storedMarine = poolVol, storedRem = 0.0;
    for (size_t i = 0; i < n; ++i) {
        if (!planet.ocean.oceanWet[i]) continue;
        const double placed = std::min(remaining, (newSeaLevel - double(planet.topography.elevation[i])) * grid.area[i]);
        nextMarine[i] = placed;
        remaining -= placed;
    }
    if (remaining > 0.0) nextMarine[lowestCell] += remaining;
    for (size_t i = 0; i < n; ++i) {
        if (!planet.ocean.oceanWet[i]) continue;
        const double v = nextMarine[i];
        const double next = storedMarine + (v - storedRem);
        storedRem = (next - storedMarine) - (v - storedRem);
        storedMarine = next;
    }
    const double stored = storedMarine + planet.hydrology.freshwaterVolume + running;
    if (std::abs(stored - planet.ocean.surfaceWater) > preAllowance) return false;
    planet.ocean.marineCellM3.swap(nextMarine);
    planet.ocean.seaLevel = newSeaLevel;
    planet.ocean.surfaceWater = stored;
    if (publishGeometry) publishSphereMarineGeometry(planet, false);
    return true;
}

void settleSphereStandingWater(planet::Planet& planet, bool calculateTides, bool publishGeometry,
                               core::Workers* workers) {
    const grid::IcoGrid& grid = *planet.grid;
    const auto n = size_t(grid.cells);
    planet.ocean.oceanWet.assign(n, 0);
    planet.ocean.marinePoolLevel.assign(n, ocean::DryWaterLevel);
    planet.ocean.seaLevel = ocean::DryWaterLevel;
    if (planet.hydrology.freshwaterCellM3.empty()) {
        planet.hydrology.freshwaterCellM3.resize(n);
        if (planet.hydrology.freshwaterLevel.size() == n)
            for (size_t c = 0; c < n; ++c)
                planet.hydrology.freshwaterCellM3[c] = std::max(0.0, planet.hydrology.freshwaterLevel[c] - planet.topography.elevation[c]) * grid.area[c];
    }
    planet.hydrology.freshwaterLevel.assign(n, ocean::DryWaterLevel);
    planet.hydrology.freshwaterVolume = 0.0;
    if (planet.ocean.surfaceWater <= 0.0 || n == 0) {
        planet.ocean.marineSourceCell = -1;
        std::fill(planet.ocean.marineCellM3.begin(), planet.ocean.marineCellM3.end(), 0.0);
        std::fill(planet.hydrology.freshwaterCellM3.begin(), planet.hydrology.freshwaterCellM3.end(), 0.0);
        std::fill(planet.hydrology.freshwaterLevel.begin(), planet.hydrology.freshwaterLevel.end(), ocean::DryWaterLevel);
        if (publishGeometry || calculateTides) publishSphereMarineGeometry(planet, calculateTides);
        return;
    }

    // O(N) fast-path for a fully submerged global ocean (zero freshwater, sea level strictly
    // above highest topography): mathematically identical to single-basin Fill-Spill-Merge.
    if (planet.ocean.marineCellM3.size() == n && planet.hydrology.freshwaterCellM3.size() == n && planet.topography.elevation.size() == n) {
        double marineSum = 0.0, marineRem = 0.0;
        double totalArea = 0.0, areaRem = 0.0;
        double bedWeighted = 0.0, bedRem = 0.0;
        double maxBed = -std::numeric_limits<double>::infinity();
        double minBed = std::numeric_limits<double>::infinity();
        size_t lowestCell = 0;
        bool validFast = true;
        for (size_t c = 0; c < n; ++c) {
            const double f = planet.hydrology.freshwaterCellM3[c];
            const double m = planet.ocean.marineCellM3[c];
            const double bed = double(planet.topography.elevation[c]);
            if (!std::isfinite(f) || f != 0.0 || !std::isfinite(m) || m < 0.0 || !std::isfinite(bed)) {
                validFast = false;
                break;
            }
            const double mn = marineSum + (m - marineRem);
            marineRem = (mn - marineSum) - (m - marineRem);
            marineSum = mn;
            const double a = grid.area[c];
            const double an = totalArea + (a - areaRem);
            areaRem = (an - totalArea) - (a - areaRem);
            totalArea = an;
            const double ab = a * bed;
            const double bn = bedWeighted + (ab - bedRem);
            bedRem = (bn - bedWeighted) - (ab - bedRem);
            bedWeighted = bn;
            if (bed > maxBed) maxBed = bed;
            if (bed < minBed) { minBed = bed; lowestCell = c; }
        }
        if (validFast && marineSum > 0.0 && totalArea > 0.0) {
            const double newSeaLevel = (marineSum + bedWeighted) / totalArea;
            const double running = planet.riverWater ? planet.riverWater->volumeM3 : 0.0;
            const double preStored = marineSum + running;
            const double allowance = 1.0e-12 * std::max({planet.ledger.waterInventory, preStored, planet.ocean.surfaceWater});
            if (std::isfinite(newSeaLevel) && newSeaLevel > maxBed
                && (newSeaLevel - maxBed) * totalArea > 1.0e-9 * marineSum
                && std::abs(preStored - planet.ocean.surfaceWater) <= allowance) {
                double remaining = marineSum;
                double storedMarine = 0.0, storedRem = 0.0;
                for (size_t c = 0; c < n; ++c) {
                    const double placed = std::min(remaining, (newSeaLevel - double(planet.topography.elevation[c])) * grid.area[c]);
                    planet.ocean.marineCellM3[c] = placed;
                    planet.ocean.oceanWet[c] = placed > 0.0 ? 1 : 0;
                    remaining -= placed;
                }
                if (remaining > 0.0) {
                    planet.ocean.marineCellM3[lowestCell] += remaining;
                    planet.ocean.oceanWet[lowestCell] = 1;
                }
                for (size_t c = 0; c < n; ++c) {
                    const double v = planet.ocean.marineCellM3[c];
                    const double next = storedMarine + (v - storedRem);
                    storedRem = (next - storedMarine) - (v - storedRem);
                    storedMarine = next;
                }
                planet.ocean.seaLevel = newSeaLevel;
                planet.ocean.marineSourceCell = int32_t(lowestCell);
                planet.ocean.surfaceWater = storedMarine + running;
                if (publishGeometry || calculateTides) publishSphereMarineGeometry(planet, calculateTides);
                return;
            }
        }
    }

    auto& ws = marineWorkspace();
    ws.head.resize(n);
    settleSphereWaterBasins(grid, std::span<const float>(planet.topography.elevation),
                            planet.ocean.marineCellM3, planet.hydrology.freshwaterCellM3, ws.head, workers);

    double freshSum = 0.0, freshRem = 0.0;
    double marineSum = 0.0, marineRem = 0.0;
    for (size_t c = 0; c < n; ++c) {
        const double f = planet.hydrology.freshwaterCellM3[c];
        const double m = planet.ocean.marineCellM3[c];
        const bool fresh = f > 0.0;
        planet.hydrology.freshwaterLevel[c] = fresh ? ws.head[c] : ocean::DryWaterLevel;
        if (fresh) ws.head[c] = ocean::DryWaterLevel;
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
    if (publishGeometry || calculateTides) publishSphereMarineGeometry(planet, calculateTides);
}

void publishSphereMarineGeometry(planet::Planet& planet, bool calculateTides) {
    const grid::IcoGrid& grid = *planet.grid;
    planet.ocean.oceanMask.assign(size_t(grid.cells), 0.0f);
    astronomy::WetTideMoments moments{};
    if (planet.ocean.seaLevel != ocean::DryWaterLevel) moments.radius = geometry::PlanetRadius + planet.ocean.seaLevel;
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

} // namespace derivean::sim
