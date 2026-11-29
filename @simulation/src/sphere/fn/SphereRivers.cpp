// Cohesive drainage, equilibrium lake storage and sediment sweeps over the same river graph (~253 lines).
// Cohesive Priority-Flood fluvial drainage, lake equilibrium and lithology-coupled stream-power erosion (~263 lines).
#include "sphere/fn/SphereSurface.hpp"
#include "core/fn/Exact.hpp"

#include "geometry/constant/Sphere.hpp"
#include "landscape/fn/Forcing.hpp"
#include "planet/constant/Scale.hpp"

#include <algorithm>
#include <cmath>
#include <limits>
#include <queue>

namespace derivean::sim {
namespace {

struct RiverNetwork {
    std::vector<int32_t> downstream, order;
    std::vector<double> discharge;
    std::vector<uint8_t> lakeOutlet;
};

struct Lake {
    std::vector<int32_t> floor;
    double spill{};
    double received{};
};

bool seaCell(const SpherePlanet& planet, size_t i) {
    return planet.oceanWet.empty() ? planet.elevation[i] < planet.seaLevel : planet.oceanWet[i] != 0;
}

bool marinePool(const SpherePlanet& planet, size_t i) {
    return !planet.marinePoolLevel.empty() && planet.marinePoolLevel[i] > planet.elevation[i];
}

double demand(const SpherePlanet& planet, size_t i) {
    const float temperature = planet.temperature.empty() ? 15.0f : planet.temperature[i] - 273.15f;
    return evaporativeDemand(temperature);
}

// Expose enough flooded area to evaporate the inflow, up to the spill. The cell floors are
// terraces: reaching the next floor exposes its area without adding depth there. The local
// runoff already included part of that cell's rain, so only the remainder offsets evaporation.
double balanceLake(SpherePlanet& planet, Lake& lake, const std::vector<double>& own) {
    const IcoGrid& grid = *planet.grid;
    std::sort(lake.floor.begin(), lake.floor.end(), [&](int32_t a, int32_t b) {
        if (planet.elevation[a] != planet.elevation[b]) return planet.elevation[a] < planet.elevation[b];
        return a < b;
    });
    double available = lake.received;
    double level = lake.spill;
    for (int32_t c : lake.floor) {
        const size_t i = size_t(c);
        const double loss = std::max(0.0, (demand(planet, i) - planet.precipitation[i]) * grid.area[i] + own[i]);
        if (available < loss) {
            level = planet.elevation[i];
            available = 0.0;
            break;
        }
        available -= loss;
    }
    if (lake.received <= 0.0) return 0.0;

    // A basin cannot occupy more of the condensed stock than is still available. Use its
    // hypsometry to lower the head if this limit binds. The upstream-first allocation is fixed.
    const double budget = std::max(0.0, planet.surfaceWater - planet.freshwaterVolume);
    double area = 0.0, volume = 0.0, bottom = planet.elevation[lake.floor.front()];
    for (int32_t c : lake.floor) {
        const double next = planet.elevation[c];
        const double top = std::min(next, level);
        volume += (top - bottom) * area;
        if (volume > budget) {
            level = top - (volume - budget) / area;
            break;
        }
        bottom = top;
        if (next >= level) break;
        area += grid.area[c];
    }
    if (volume <= budget && area > 0.0)
        level = std::min(level, bottom + (budget - volume) / area);
    if (level < lake.spill) available = 0.0;
    // Round the common published stage down so the float body never borrows volume.
    float published = float(level);
    if (published > level) published = std::nextafter(published, -std::numeric_limits<float>::infinity());
    for (int32_t c : lake.floor) {
        if (planet.elevation[c] >= published) break;
        planet.freshwaterLevel[c] = published;
        planet.freshwaterVolume += (double(published) - planet.elevation[c]) * grid.area[c];
    }
    return available;
}

RiverNetwork routeWater(SpherePlanet& planet) {
    const IcoGrid& grid = *planet.grid;
    const size_t n = size_t(grid.cells);
    RiverNetwork flow;
    flow.downstream.assign(n, -1);
    flow.order.reserve(n);
    flow.discharge.assign(n, 0.0);
    flow.lakeOutlet.assign(n, 0);
    planet.riverDischarge.assign(n, 0.0f);
    planet.freshwaterLevel.assign(n, float(DryWaterLevel));
    planet.riverLevel.assign(n, float(DryWaterLevel));
    planet.freshwaterVolume = 0.0;
    if (planet.surfaceWater <= 0.0) return flow;

    using Entry = std::pair<double, int32_t>;
    std::priority_queue<Entry, std::vector<Entry>, std::greater<Entry>> queue;
    std::vector<uint8_t> visited(n, 0);
    std::vector<double> filled(n);
    std::vector<double> own(n);
    for (int32_t c = 0; c < grid.cells; ++c) {
        const size_t i = size_t(c);
        if (seaCell(planet, i) || marinePool(planet, i)) {
            visited[i] = 1;
            const double stage = seaCell(planet, i) ? planet.seaLevel : planet.marinePoolLevel[i];
            queue.push({stage, c});
        } else {
            const float temp = planet.temperature.empty() ? 15.0f : planet.temperature[i] - 273.15f;
            own[i] = double(runoffOf(planet.precipitation[i], temp)) * grid.area[i];
        }
    }

    // The flood produces a downstream-first DAG, including land below sea level behind divides.
    while (!queue.empty()) {
        const auto [height, cell] = queue.top();
        queue.pop();
        flow.order.push_back(cell);
        filled[cell] = height;
        for (int k = 0; k < grid.degree[cell]; ++k) {
            const int32_t other = grid.neighbors[cell][k];
            if (visited[other]) continue;
            visited[other] = 1;
            flow.downstream[other] = cell;
            queue.push({std::max(height, double(planet.elevation[other])), other});
        }
    }

    std::vector<int32_t> lakeOf(n, -1);
    std::vector<Lake> lakes;
    for (int32_t cell : flow.order) {
        const int32_t below = flow.downstream[cell];
        if (below < 0 || filled[cell] - planet.elevation[cell] <= 0.5) continue;
        int32_t lake = lakeOf[below];
        if (lake < 0 || filled[below] != filled[cell]) {
            lake = int32_t(lakes.size());
            lakes.push_back({{}, filled[cell], 0.0});
        }
        lakeOf[cell] = lake;
        lakes[lake].floor.push_back(cell);
    }

    flow.discharge = own;
    for (auto it = flow.order.rbegin(); it != flow.order.rend(); ++it) {
        const int32_t cell = *it;
        const int32_t below = flow.downstream[cell];
        double& water = flow.discharge[cell];
        const int32_t lakeIndex = lakeOf[cell];
        if (lakeIndex >= 0) {
            Lake& lake = lakes[lakeIndex];
            lake.received += water;
            if (lake.floor.front() == cell) {
                flow.lakeOutlet[cell] = 1;
                water = balanceLake(planet, lake, own);
            } else {
                continue;
            }
        }
        if (below >= 0) flow.discharge[below] += water;
        // Channel depth is a gameplay-scale rating curve. Standing water has its own level.
        if (below >= 0 && lakeIndex < 0 && water > 5e9) {
            const double stage = std::clamp(0.4 + 1.8 * exact::pow(water / 1e11, 0.35), 0.4, 8.0);
            planet.riverLevel[cell] = float(planet.elevation[cell] + stage);
        }
    }
    for (size_t i = 0; i < n; ++i) planet.riverDischarge[i] = float(flow.discharge[i]);
    return flow;
}

struct Load {
    double felsic{}, basalt{};
};

} // namespace

void erodeSphereSurface(SpherePlanet& planet, double dtYears) {
    const RiverNetwork flow = routeWater(planet);
    if (dtYears <= 0.0 || flow.order.empty()) return;
    const IcoGrid& grid = *planet.grid;
    const size_t n = size_t(grid.cells);
    std::vector<Load> load(n);
    if (planet.basaltSediment.empty()) planet.basaltSediment.assign(n, 0.0);
    const double dtMyr = dtYears / Myr;
    for (auto it = flow.order.rbegin(); it != flow.order.rend(); ++it) {
        const size_t i = size_t(*it);
        const int32_t below = flow.downstream[i];
        const double area = grid.area[i];
        Load carried = load[i];
        double pass = 0.0;
        if (below >= 0) {
            const size_t j = size_t(below);
            const bool submerged = planet.freshwaterLevel[i] > planet.elevation[i];
            const double base = seaCell(planet, j) ? planet.seaLevel : marinePool(planet, j)
                ? planet.marinePoolLevel[j] : std::max(double(planet.elevation[j]), double(planet.freshwaterLevel[j]));
            const double drop = submerged ? 0.0 : std::max(0.0, double(planet.elevation[i]) - base);
            const double dist = std::max(1e3, length(grid.centre[j] - grid.centre[i]) * PlanetRadius);
            const double slope = drop / dist;
            const double qNorm = exact::pow(flow.discharge[i] / 1e11, 0.45);
            const double cover = sedimentVolume(planet, i);
            const double hAvail = (planet.felsic[i] + planet.basalt[i] + cover) / area;
            // Lithology-dependent stream-power erodibility (Whipple & Tucker 1999): unconsolidated sediment cover
            // incises faster while hard crystalline craton/orogen bedrock resists incision.
            const Basement bm = i < planet.basement.size() ? planet.basement[i] : Basement::Oceanic;
            const double rockK = bm == Basement::Craton ? 0.84
                               : bm == Basement::Orogen ? 0.90
                               : bm == Basement::Arc ? 1.04
                               : 1.0;
            const double coverShare = std::clamp(cover / (area * 25.0), 0.0, 1.0);
            const double erodibility = rockK * (1.0 - coverShare) + 1.22 * coverShare;
            // Whipple & Tucker (docs/credits/landscape.md), with the game tuning documented in
            // docs/simulation/sphere-surface.md. Every cut is limited by physical rock/cover volume.
            const double depth = std::min({(11000.0 * erodibility * qNorm * slope + 0.0045 * drop) * dtMyr, drop * 0.35, hAvail * 0.14});
            double take = depth * area;
            if (cover > 0.0) {
                const double fraction = std::min(1.0, take / cover);
                const double felsic = planet.sediment[i] * fraction;
                const double basalt = planet.basaltSediment[i] * fraction;
                planet.sediment[i] -= felsic;
                planet.basaltSediment[i] -= basalt;
                carried.felsic += felsic;
                carried.basalt += basalt;
                take = std::max(0.0, take - cover);
            }
            const double felsic = std::min(planet.felsic[i], take);
            const double basalt = std::min(planet.basalt[i], take - felsic);
            planet.felsic[i] -= felsic;
            planet.basalt[i] -= basalt;
            carried.felsic += felsic;
            carried.basalt += basalt;
            planet.ledger.eroded += depth * area;

            // With zero outflow a standing basin traps the load it receives. Otherwise the
            // fraction that survives a reach follows its length, with the L6 tuning as reference.
            pass = flow.lakeOutlet[i] && flow.discharge[i] <= 0.0 ? 0.0 : sedimentPassage(slope, dist);
            load[j].felsic += carried.felsic * pass;
            load[j].basalt += carried.basalt * pass;
        }
        const double laidFelsic = carried.felsic * (1.0 - pass);
        const double laidBasalt = carried.basalt * (1.0 - pass);
        planet.sediment[i] += laidFelsic;
        planet.basaltSediment[i] += laidBasalt;
        planet.ledger.deposited += sedimentVolume(laidFelsic, laidBasalt);
    }
}

double sedimentPassage(double slope, double distance) {
    constexpr double ReferenceReach = 110000.0;
    return exact::pow(std::clamp(slope * 450.0, 0.15, 0.92), distance / ReferenceReach);
}

} // namespace derivean::sim
