#include "ocean/fn/Marine.hpp"

#include "grid/type/IcoGrid.hpp"
#include "ocean/constant/SeaLevel.hpp"
#include "ocean/fn/MarineInternal.hpp"
#include "sphere/type/SphereRiverWater.hpp"

#include <algorithm>
#include <cmath>
#include <limits>

namespace derivean::ocean {

MarineWorkspace& marineWorkspace() {
    static thread_local MarineWorkspace ws;
    return ws;
}

bool settleMarineDrawdownFast(planet::Planet& planet, bool publishGeometry) {
    if (planet.ocean.marineCellM3.empty() || planet.ocean.surfaceWater <= 0.0 || planet.ocean.seaLevel == DryWaterLevel) return false;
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
            if (poolHead != DryWaterLevel) {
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
    if (publishGeometry) publishMarineGeometry(planet, false);
    return true;
}

// O(N) fast-path for a fully submerged global ocean (zero freshwater, sea level strictly
// above highest topography): mathematically identical to single-basin Fill-Spill-Merge.
bool trySettleGlobalOceanFast(planet::Planet& planet, bool calculateTides, bool publishGeometry) {
    const grid::IcoGrid& grid = *planet.grid;
    const size_t n = size_t(grid.cells);
    if (planet.ocean.marineCellM3.size() != n || planet.hydrology.freshwaterCellM3.size() != n
        || planet.topography.elevation.size() != n) return false;

    double marineSum = 0.0, marineRem = 0.0;
    double totalArea = 0.0, areaRem = 0.0;
    double bedWeighted = 0.0, bedRem = 0.0;
    double maxBed = -std::numeric_limits<double>::infinity();
    double minBed = std::numeric_limits<double>::infinity();
    size_t lowestCell = 0;
    for (size_t c = 0; c < n; ++c) {
        const double f = planet.hydrology.freshwaterCellM3[c];
        const double m = planet.ocean.marineCellM3[c];
        const double bed = double(planet.topography.elevation[c]);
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
    const double running = planet.riverWater ? planet.riverWater->volumeM3 : 0.0;
    const double preStored = marineSum + running;
    const double allowance = 1.0e-12 * std::max({planet.ledger.waterInventory, preStored, planet.ocean.surfaceWater});
    if (!std::isfinite(newSeaLevel) || !(newSeaLevel > maxBed)
        || !((newSeaLevel - maxBed) * totalArea > 1.0e-9 * marineSum)
        || std::abs(preStored - planet.ocean.surfaceWater) > allowance) return false;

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
    if (publishGeometry || calculateTides) publishMarineGeometry(planet, calculateTides);
    return true;
}

} // namespace derivean::ocean
