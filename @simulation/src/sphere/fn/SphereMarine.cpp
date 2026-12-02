// Cohesive marine drawdown fast-path, global-ocean fast-path, standing-water settling and wet-tide geometry (320 lines).
#include "sphere/fn/SphereMarine.hpp"

#include "geometry/constant/Sphere.hpp"
#include "sphere/fn/SphereWaterBasins.hpp"
#include "sphere/type/SphereRiverWater.hpp"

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

void selectReferenceOcean(SpherePlanet& planet, std::span<const double> head, MarineWorkspace& ws) {
    const IcoGrid& grid = *planet.grid;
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
            volume += planet.marineCellM3[size_t(at)];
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
    planet.seaLevel = first < 0 ? DryWaterLevel : head[size_t(first)];
    planet.marineSourceCell = first;
    for (int32_t cell = 0; cell < n; ++cell) {
        const int32_t lbl = ws.label[size_t(cell)];
        if (lbl < 0) continue;
        if (lbl == first) planet.oceanWet[size_t(cell)] = 1;
        else planet.marinePoolLevel[size_t(cell)] = head[size_t(cell)];
    }
}

} // namespace

bool settleMarineDrawdownFast(SpherePlanet& planet, bool publishGeometry) {
    if (planet.marineCellM3.empty() || planet.surfaceWater <= 0.0 || planet.seaLevel == DryWaterLevel) return false;
    const IcoGrid& grid = *planet.grid;
    const size_t n = size_t(grid.cells);
    if (planet.oceanWet.size() != n || planet.marinePoolLevel.size() != n) return false;

    // Verify no detached marine pool lost water and accumulate ocean totals in one pass.
    double oceanVol = 0.0, oceanVolRem = 0.0;
    double poolVol = 0.0, poolVolRem = 0.0;
    double oceanArea = 0.0, bedWeighted = 0.0;
    double maxOceanBed = -std::numeric_limits<double>::infinity();
    double minOceanBed = std::numeric_limits<double>::infinity();
    size_t lowestCell = n;

    for (size_t i = 0; i < n; ++i) {
        const double m = planet.marineCellM3[i];
        if (!std::isfinite(m) || m < 0.0) return false;
        if (planet.oceanWet[i]) {
            const double next = oceanVol + (m - oceanVolRem);
            oceanVolRem = (next - oceanVol) - (m - oceanVolRem);
            oceanVol = next;
            const double bed = double(planet.elevation[i]);
            if (!std::isfinite(bed)) return false;
            const double a = grid.area[i];
            oceanArea += a;
            bedWeighted += a * bed;
            if (bed > maxOceanBed) maxOceanBed = bed;
            if (bed < minOceanBed) { minOceanBed = bed; lowestCell = i; }
        } else {
            const double poolHead = planet.marinePoolLevel[i];
            if (poolHead != DryWaterLevel) {
                const double expected = std::max(0.0, poolHead - double(planet.elevation[i])) * grid.area[i];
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
    if (!std::isfinite(newSeaLevel) || !(newSeaLevel > maxOceanBed) || newSeaLevel > planet.seaLevel
        || !((newSeaLevel - maxOceanBed) * oceanArea > 1.0e-9 * oceanVol)) return false;

    const double running = planet.riverWater ? planet.riverWater->volumeM3 : 0.0;
    const double preStored = oceanVol + poolVol + planet.freshwaterVolume + running;
    const double preAllowance = 1.0e-12 * std::max({planet.ledger.waterInventory, preStored, planet.surfaceWater});
    if (std::abs(preStored - planet.surfaceWater) > preAllowance) return false;

    // Validate complete volume conservation on a staged copy before mutating planet.marineCellM3.
    auto& nextMarine = marineWorkspace().nextMarine;
    nextMarine.assign(planet.marineCellM3.begin(), planet.marineCellM3.end());
    double remaining = oceanVol;
    double storedMarine = poolVol, storedRem = 0.0;
    for (size_t i = 0; i < n; ++i) {
        if (!planet.oceanWet[i]) continue;
        const double placed = std::min(remaining, (newSeaLevel - double(planet.elevation[i])) * grid.area[i]);
        nextMarine[i] = placed;
        remaining -= placed;
    }
    if (remaining > 0.0) nextMarine[lowestCell] += remaining;
    for (size_t i = 0; i < n; ++i) {
        if (!planet.oceanWet[i]) continue;
        const double v = nextMarine[i];
        const double next = storedMarine + (v - storedRem);
        storedRem = (next - storedMarine) - (v - storedRem);
        storedMarine = next;
    }
    const double stored = storedMarine + planet.freshwaterVolume + running;
    if (std::abs(stored - planet.surfaceWater) > preAllowance) return false;
    planet.marineCellM3.swap(nextMarine);
    planet.seaLevel = newSeaLevel;
    planet.surfaceWater = stored;
    if (publishGeometry) publishSphereMarineGeometry(planet, false);
    return true;
}

void settleSphereStandingWater(SpherePlanet& planet, bool calculateTides, bool publishGeometry,
                               Workers* workers) {
    const IcoGrid& grid = *planet.grid;
    const auto n = size_t(grid.cells);
    planet.oceanWet.assign(n, 0);
    planet.marinePoolLevel.assign(n, DryWaterLevel);
    planet.seaLevel = DryWaterLevel;
    if (planet.freshwaterCellM3.empty()) {
        planet.freshwaterCellM3.resize(n);
        if (planet.freshwaterLevel.size() == n)
            for (size_t c = 0; c < n; ++c)
                planet.freshwaterCellM3[c] = std::max(0.0, planet.freshwaterLevel[c] - planet.elevation[c]) * grid.area[c];
    }
    planet.freshwaterLevel.assign(n, DryWaterLevel);
    planet.freshwaterVolume = 0.0;
    if (planet.surfaceWater <= 0.0 || n == 0) {
        planet.marineSourceCell = -1;
        std::fill(planet.marineCellM3.begin(), planet.marineCellM3.end(), 0.0);
        std::fill(planet.freshwaterCellM3.begin(), planet.freshwaterCellM3.end(), 0.0);
        std::fill(planet.freshwaterLevel.begin(), planet.freshwaterLevel.end(), DryWaterLevel);
        if (publishGeometry || calculateTides) publishSphereMarineGeometry(planet, calculateTides);
        return;
    }

    // O(N) fast-path for a fully submerged global ocean (zero freshwater, sea level strictly
    // above highest topography): mathematically identical to single-basin Fill-Spill-Merge.
    if (planet.marineCellM3.size() == n && planet.freshwaterCellM3.size() == n && planet.elevation.size() == n) {
        double marineSum = 0.0, marineRem = 0.0;
        double totalArea = 0.0, areaRem = 0.0;
        double bedWeighted = 0.0, bedRem = 0.0;
        double maxBed = -std::numeric_limits<double>::infinity();
        double minBed = std::numeric_limits<double>::infinity();
        size_t lowestCell = 0;
        bool validFast = true;
        for (size_t c = 0; c < n; ++c) {
            const double f = planet.freshwaterCellM3[c];
            const double m = planet.marineCellM3[c];
            const double bed = double(planet.elevation[c]);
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
            const double allowance = 1.0e-12 * std::max({planet.ledger.waterInventory, preStored, planet.surfaceWater});
            if (std::isfinite(newSeaLevel) && newSeaLevel > maxBed
                && (newSeaLevel - maxBed) * totalArea > 1.0e-9 * marineSum
                && std::abs(preStored - planet.surfaceWater) <= allowance) {
                double remaining = marineSum;
                double storedMarine = 0.0, storedRem = 0.0;
                for (size_t c = 0; c < n; ++c) {
                    const double placed = std::min(remaining, (newSeaLevel - double(planet.elevation[c])) * grid.area[c]);
                    planet.marineCellM3[c] = placed;
                    planet.oceanWet[c] = placed > 0.0 ? 1 : 0;
                    remaining -= placed;
                }
                if (remaining > 0.0) {
                    planet.marineCellM3[lowestCell] += remaining;
                    planet.oceanWet[lowestCell] = 1;
                }
                for (size_t c = 0; c < n; ++c) {
                    const double v = planet.marineCellM3[c];
                    const double next = storedMarine + (v - storedRem);
                    storedRem = (next - storedMarine) - (v - storedRem);
                    storedMarine = next;
                }
                planet.seaLevel = newSeaLevel;
                planet.marineSourceCell = int32_t(lowestCell);
                planet.surfaceWater = storedMarine + running;
                if (publishGeometry || calculateTides) publishSphereMarineGeometry(planet, calculateTides);
                return;
            }
        }
    }

    auto& ws = marineWorkspace();
    ws.head.resize(n);
    settleSphereWaterBasins(grid, std::span<const float>(planet.elevation),
                            planet.marineCellM3, planet.freshwaterCellM3, ws.head, workers);

    double freshSum = 0.0, freshRem = 0.0;
    double marineSum = 0.0, marineRem = 0.0;
    for (size_t c = 0; c < n; ++c) {
        const double f = planet.freshwaterCellM3[c];
        const double m = planet.marineCellM3[c];
        const bool fresh = f > 0.0;
        planet.freshwaterLevel[c] = fresh ? ws.head[c] : DryWaterLevel;
        if (fresh) ws.head[c] = DryWaterLevel;
        const double fn = freshSum + (f - freshRem);
        freshRem = (fn - freshSum) - (f - freshRem);
        freshSum = fn;
        const double mn = marineSum + (m - marineRem);
        marineRem = (mn - marineSum) - (m - marineRem);
        marineSum = mn;
    }
    planet.freshwaterVolume = freshSum;
    const double running = planet.riverWater ? planet.riverWater->volumeM3 : 0.0;
    const double stored = marineSum + freshSum + running;
    const double allowance = 1.0e-12 * std::max({planet.ledger.waterInventory, stored, planet.surfaceWater});
    if (std::abs(stored - planet.surfaceWater) > allowance)
        throw std::logic_error("standing and running water do not match the condensed inventory");
    // All physical transfers already happened at their source or sink. Close
    // the scalar phase reservoir against the spatial stock within roundoff.
    planet.surfaceWater = stored;
    selectReferenceOcean(planet, ws.head, ws);
    if (publishGeometry || calculateTides) publishSphereMarineGeometry(planet, calculateTides);
}

void publishSphereMarineGeometry(SpherePlanet& planet, bool calculateTides) {
    const IcoGrid& grid = *planet.grid;
    planet.oceanMask.assign(size_t(grid.cells), 0.0f);
    WetTideMoments moments{};
    if (planet.seaLevel != DryWaterLevel) moments.radius = PlanetRadius + planet.seaLevel;
    for (int32_t cell = 0; cell < grid.cells; ++cell) {
        if (planet.oceanWet[cell]) {
            planet.oceanMask[cell] = 1.0f;
            if (!calculateTides) continue;
            const double area = grid.area[cell];
            const Vec3 u = grid.centre[cell];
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
        } else if (planet.marinePoolLevel[cell] == DryWaterLevel && planet.elevation[cell] <= planet.seaLevel + 180.0) {
            for (int k = 0; k < grid.degree[cell]; ++k) {
                if (!planet.oceanWet[grid.neighbors[cell][k]]) continue;
                planet.oceanMask[cell] = 1.0f;
                break;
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
    planet.tideMoments = moments;
}

} // namespace derivean::sim
