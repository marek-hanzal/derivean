#include "ocean/fn/Marine.hpp"

#include "grid/type/IcoGrid.hpp"
#include "ocean/constant/SeaLevel.hpp"
#include "ocean/fn/MarineInternal.hpp"

#include <algorithm>
#include <cmath>
#include <limits>
#include <stdexcept>
#include <vector>

namespace derivean::ocean {

MarineWorkspace& marineWorkspace() {
    static thread_local MarineWorkspace ws;
    return ws;
}

double withdrawLiquid(std::span<double> stock, std::span<const double> weights, double requestedM3) {
    if (stock.size() != weights.size()) throw std::invalid_argument("liquid weights do not match the stocks");
    if (!(requestedM3 > 0.0)) return 0.0;
    const auto eligible = [&](size_t i) { return stock[i] > 0.0 && weights[i] > 0.0; };
    double capacity = 0.0, weight = 0.0;
    double firstEmpty = std::numeric_limits<double>::infinity();
    for (size_t i = 0; i < stock.size(); ++i) {
        if (!eligible(i)) continue;
        capacity += stock[i];
        weight += weights[i];
        firstEmpty = std::min(firstEmpty, stock[i] / weights[i]);
    }
    if (capacity <= 0.0) return 0.0;
    if (requestedM3 >= capacity) {
        for (size_t i = 0; i < stock.size(); ++i)
            if (eligible(i)) stock[i] = 0.0;
        return capacity;
    }

    double scale = requestedM3 / weight;
    if (scale > firstEmpty) {
        struct Breakpoint {
            size_t cell;
            double emptyScale;
            double remainingWeight{};
        };
        // Find the waterline at which the requested withdrawal is reached.
        // Sorting is only needed when at least one column will empty.
        std::vector<Breakpoint> ordered;
        ordered.reserve(stock.size());
        for (size_t i = 0; i < stock.size(); ++i)
            if (eligible(i)) ordered.push_back({i, stock[i] / weights[i]});
        std::sort(ordered.begin(), ordered.end(), [](const Breakpoint& a, const Breakpoint& b) {
            if (a.emptyScale != b.emptyScale) return a.emptyScale < b.emptyScale;
            return a.cell < b.cell;
        });
        double suffix = 0.0;
        for (auto item = ordered.rbegin(); item != ordered.rend(); ++item) {
            suffix += weights[item->cell];
            item->remainingWeight = suffix;
        }
        double remainingM3 = requestedM3;
        for (const auto& item : ordered) {
            scale = remainingM3 / item.remainingWeight;
            if (scale <= item.emptyScale) break;
            remainingM3 -= stock[item.cell];
        }
    }

    double removed = 0.0;
    for (size_t i = 0; i < stock.size() && removed < requestedM3; ++i) {
        if (!eligible(i)) continue;
        const double before = stock[i];
        stock[i] -= std::min({stock[i], scale * weights[i], requestedM3 - removed});
        removed += before - stock[i];
    }
    return removed;
}

bool settleMarineDrawdownFast(const StandingWaterInput& input, bool publishGeometry) {
    auto& ocean = input.ocean;
    if (ocean.marineCellM3.empty() || ocean.surfaceWater <= 0.0 || ocean.seaLevel == DryWaterLevel) return false;
    const grid::IcoGrid& grid = input.grid;
    const size_t n = size_t(grid.cells);
    if (ocean.oceanWet.size() != n || ocean.marinePoolLevel.size() != n) return false;

    // Verify no detached marine pool lost water and accumulate ocean totals in one pass.
    double oceanVol = 0.0, oceanVolRem = 0.0;
    double poolVol = 0.0, poolVolRem = 0.0;
    double oceanArea = 0.0, bedWeighted = 0.0;
    double maxOceanBed = -std::numeric_limits<double>::infinity();
    double minOceanBed = std::numeric_limits<double>::infinity();
    size_t lowestCell = n;

    for (size_t i = 0; i < n; ++i) {
        const double m = ocean.marineCellM3[i];
        if (!std::isfinite(m) || m < 0.0) return false;
        if (ocean.oceanWet[i]) {
            const double next = oceanVol + (m - oceanVolRem);
            oceanVolRem = (next - oceanVol) - (m - oceanVolRem);
            oceanVol = next;
            const double bed = double(input.elevation[i]);
            if (!std::isfinite(bed)) return false;
            const double a = grid.area[i];
            oceanArea += a;
            bedWeighted += a * bed;
            if (bed > maxOceanBed) maxOceanBed = bed;
            if (bed < minOceanBed) { minOceanBed = bed; lowestCell = i; }
        } else {
            const double poolHead = ocean.marinePoolLevel[i];
            if (poolHead != DryWaterLevel) {
                const double expected = std::max(0.0, poolHead - double(input.elevation[i])) * grid.area[i];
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
    if (!std::isfinite(newSeaLevel) || !(newSeaLevel > maxOceanBed) || newSeaLevel > ocean.seaLevel
        || !((newSeaLevel - maxOceanBed) * oceanArea > 1.0e-9 * oceanVol)) return false;

    const double running = input.runningWaterM3;
    const double preStored = oceanVol + poolVol + input.freshwater.volume + running;
    const double preAllowance = 1.0e-12 * std::max({input.waterInventoryM3, preStored, ocean.surfaceWater});
    if (std::abs(preStored - ocean.surfaceWater) > preAllowance) return false;

    // Validate complete volume conservation on a staged copy before mutating marineCellM3.
    auto& nextMarine = marineWorkspace().nextMarine;
    nextMarine.assign(ocean.marineCellM3.begin(), ocean.marineCellM3.end());
    double remaining = oceanVol;
    double storedMarine = poolVol, storedRem = 0.0;
    for (size_t i = 0; i < n; ++i) {
        if (!ocean.oceanWet[i]) continue;
        const double placed = std::min(remaining, (newSeaLevel - double(input.elevation[i])) * grid.area[i]);
        nextMarine[i] = placed;
        remaining -= placed;
    }
    if (remaining > 0.0) nextMarine[lowestCell] += remaining;
    for (size_t i = 0; i < n; ++i) {
        if (!ocean.oceanWet[i]) continue;
        const double v = nextMarine[i];
        const double next = storedMarine + (v - storedRem);
        storedRem = (next - storedMarine) - (v - storedRem);
        storedMarine = next;
    }
    const double stored = storedMarine + input.freshwater.volume + running;
    if (std::abs(stored - ocean.surfaceWater) > preAllowance) return false;
    ocean.marineCellM3.swap(nextMarine);
    ocean.seaLevel = newSeaLevel;
    ocean.surfaceWater = stored;
    if (publishGeometry) publishMarineGeometry(grid, ocean, false);
    return true;
}

// O(N) fast-path for a fully submerged global ocean (zero freshwater, sea level strictly
// above highest topography): mathematically identical to single-basin Fill-Spill-Merge.
bool trySettleGlobalOceanFast(const StandingWaterInput& input, bool calculateTides, bool publishGeometry) {
    const grid::IcoGrid& grid = input.grid;
    auto& ocean = input.ocean;
    const size_t n = size_t(grid.cells);
    if (ocean.marineCellM3.size() != n || input.freshwater.cellM3.size() != n
        || input.elevation.size() != n) return false;

    double marineSum = 0.0, marineRem = 0.0;
    double totalArea = 0.0, areaRem = 0.0;
    double bedWeighted = 0.0, bedRem = 0.0;
    double maxBed = -std::numeric_limits<double>::infinity();
    double minBed = std::numeric_limits<double>::infinity();
    size_t lowestCell = 0;
    for (size_t c = 0; c < n; ++c) {
        const double f = input.freshwater.cellM3[c];
        const double m = ocean.marineCellM3[c];
        const double bed = double(input.elevation[c]);
        if (!std::isfinite(f) || f != 0.0 || !std::isfinite(m) || m < 0.0 || !std::isfinite(bed)) return false;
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
    if (!(marineSum > 0.0) || !(totalArea > 0.0)) return false;

    const double newSeaLevel = (marineSum + bedWeighted) / totalArea;
    const double running = input.runningWaterM3;
    const double preStored = marineSum + running;
    const double allowance = 1.0e-12 * std::max({input.waterInventoryM3, preStored, ocean.surfaceWater});
    if (!std::isfinite(newSeaLevel) || !(newSeaLevel > maxBed)
        || !((newSeaLevel - maxBed) * totalArea > 1.0e-9 * marineSum)
        || std::abs(preStored - ocean.surfaceWater) > allowance) return false;

    double remaining = marineSum;
    double storedMarine = 0.0, storedRem = 0.0;
    for (size_t c = 0; c < n; ++c) {
        const double placed = std::min(remaining, (newSeaLevel - double(input.elevation[c])) * grid.area[c]);
        ocean.marineCellM3[c] = placed;
        ocean.oceanWet[c] = placed > 0.0 ? 1 : 0;
        remaining -= placed;
    }
    if (remaining > 0.0) {
        ocean.marineCellM3[lowestCell] += remaining;
        ocean.oceanWet[lowestCell] = 1;
    }
    for (size_t c = 0; c < n; ++c) {
        const double v = ocean.marineCellM3[c];
        const double next = storedMarine + (v - storedRem);
        storedRem = (next - storedMarine) - (v - storedRem);
        storedMarine = next;
    }
    ocean.seaLevel = newSeaLevel;
    ocean.marineSourceCell = int32_t(lowestCell);
    ocean.surfaceWater = storedMarine + running;
    if (publishGeometry || calculateTides) publishMarineGeometry(grid, ocean, calculateTides);
    return true;
}

} // namespace derivean::ocean
