// Cohesive Priority-Flood routing, lake settlement and sediment sweeps sharing one graph (535 lines).
#include "sphere/fn/SphereSurface.hpp"
#include "core/fn/Exact.hpp"

#include "landscape/fn/Forcing.hpp"
#include "planet/constant/Scale.hpp"
#include "sphere/constant/Fluvial.hpp"
#include "sphere/fn/SphereCrustWater.hpp"
#include "sphere/fn/SphereLake.hpp"
#include "sphere/fn/SphereMarine.hpp"
#include "sphere/fn/SphereSurfacePhase.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <limits>
#include <numeric>
#include <queue>
#include <stdexcept>

namespace derivean::sim {
namespace {

struct RiverNetwork {
    std::vector<int32_t> downstream, order;
    std::vector<double> discharge;
};

void exchangeLakeWater(SpherePlanet& planet, std::span<double> evaporation,
                       std::span<double> riverAllowance, double netToLand) {
    auto& marine = planet.marineCellM3;
    if (netToLand > 0.0) {
        const auto before = riverAllowance.empty() ? std::vector<double>{} : marine;
        const double taken = withdrawSphereLiquid(marine, evaporation, netToLand);
        for (size_t i = 0; i < before.size(); ++i)
            riverAllowance[i] = std::max(0.0, riverAllowance[i] - (before[i] - marine[i]));
        if (netToLand - taken > 1.0e-12 * planet.surfaceWater)
            throw std::logic_error("lake growth exceeds available marine evaporation");
        return;
    }
    if (netToLand == 0.0) return;

    // The annual climatology closes the hydrological cycle over the open
    // marine surface. In a wholly freshwater world the net loss stays in air.
    const auto& area = planet.grid->area;
    double receivingArea = 0.0;
    size_t last = marine.size();
    for (size_t i = 0; i < marine.size(); ++i) {
        if (marine[i] <= 0.0) continue;
        receivingArea += area[i];
        last = i;
    }
    if (last == marine.size()) {
        planet.surfaceWater += netToLand;
        return;
    }
    double remaining = -netToLand;
    for (size_t i = 0; i < last; ++i) {
        if (marine[i] <= 0.0) continue;
        const double received = std::min(remaining, -netToLand * (area[i] / receivingArea));
        marine[i] += received;
        remaining -= received;
    }
    marine[last] += remaining;
}

RiverNetwork routeWater(SpherePlanet& planet, double dtYears, bool settling = false,
                        SphereRiverFunding* riverFunding = nullptr) {
    const IcoGrid& grid = *planet.grid;
    const size_t n = size_t(grid.cells);
    RiverNetwork flow;
    flow.downstream.assign(n, -1);
    flow.order.reserve(n);
    flow.discharge.assign(n, 0.0);
    if (!settling) {
        planet.riverDischarge.assign(n, 0.0f);
        planet.riverLevel.assign(n, float(DryWaterLevel));
    }
    if (planet.freshwaterLevel.empty()) planet.freshwaterLevel.assign(n, DryWaterLevel);
    if (planet.surfaceWater <= 0.0 || n == 0) return flow;

    // Committed stocks move over the new bed. A head alone is accepted for
    // older worlds and fixtures with no stored freshwater field.
    std::vector<double> carried = planet.freshwaterCellM3;
    if (carried.empty()) {
        carried.resize(n);
        for (size_t i = 0; i < n; ++i)
            carried[i] = std::max(0.0, planet.freshwaterLevel[i] - planet.elevation[i]) * grid.area[i];
    }
    const double priorFresh = std::accumulate(carried.begin(), carried.end(), 0.0);
    using Entry = std::pair<double, int32_t>;
    std::vector<Entry> heap;
    heap.reserve(n / 2);
    const auto heapGreater = [](const Entry& a, const Entry& b) { return a > b; };
    std::vector<uint8_t> visited(n, 0);
    std::vector<double> filled(n, DryWaterLevel);
    std::vector<double> own(n);
    const auto temperatureAt = [&](size_t cell) {
        return planet.temperature.empty() ? 288.15f : planet.temperature[cell];
    };
    const bool hasMarineStock = !planet.marineCellM3.empty();
    std::vector<double> evaporation(hasMarineStock && dtYears > 0.0 ? n : 0);
    const double fundingYears = dtYears > 0.0 ? dtYears : 1.0;
    if (riverFunding) riverFunding->marineAllowanceM3.assign(hasMarineStock ? n : 0, 0.0);
    double marineEvaporation = 0.0;
    double exposedEvaporation = 0.0;
    double fundingExposedEvap = 0.0;
    bool exposedFreshwater = false;
    bool hasAnyMarine = false;
    std::vector<double> marineHead(n, DryWaterLevel);
    for (int32_t c = 0; c < grid.cells; ++c) {
        const size_t i = size_t(c);
        const double head = marineLevelAt(planet, i);
        const float kelvin = temperatureAt(i);
        if (head != DryWaterLevel) {
            hasAnyMarine = true;
            visited[i] = 1;
            marineHead[i] = head;
            filled[i] = head;
            // Open seawater supplies moisture even if a fresh layer lies below it.
            if (!settling && head > planet.freshwaterLevel[i] && kelvin > 271.35f) {
                const double demand = double(evaporativeDemand(kelvin - 273.15f)) * grid.area[i];
                marineEvaporation += demand;
                if (hasMarineStock && demand > 0.0) {
                    const double cap = std::min(planet.marineCellM3[i], demand * fundingYears);
                    if (!evaporation.empty()) {
                        evaporation[i] = demand;
                        exposedEvaporation += cap;
                    }
                    if (riverFunding) {
                        riverFunding->marineAllowanceM3[i] = cap;
                        fundingExposedEvap += cap;
                    }
                }
            }
        } else if (!settling && kelvin > 273.15f) {
            own[i] = double(runoffOf(planet.precipitation[i], kelvin - 273.15f)) * grid.area[i];
            exposedFreshwater = exposedFreshwater || carried[i] > 0.0;
        }
    }
    if (hasAnyMarine) {
        for (int32_t c = 0; c < grid.cells; ++c) {
            const size_t i = size_t(c);
            if (!visited[i]) continue;
            bool needSeed = carried[i] > 0.0;
            if (!needSeed) {
                const uint8_t deg = grid.degree[i];
                for (uint8_t k = 0; k < deg; ++k) {
                    if (!visited[size_t(grid.neighbors[i][k])]) {
                        needSeed = true;
                        break;
                    }
                }
            }
            if (needSeed) heap.push_back({marineHead[i], c});
        }
        std::make_heap(heap.begin(), heap.end(), heapGreater);
    }
    const bool rains = marineEvaporation > 0.0 || exposedFreshwater;
    if (!rains) std::fill(own.begin(), own.end(), 0.0);
    const auto rainRunoff = rains ? std::span<const double>(own) : std::span<const double>{};
    int32_t dryOutlet = -1;
    if (!hasAnyMarine) {
        // Closed freshwater storage can evaporate or drain before the next
        // marine fill, so its dry receiving basin still anchors the graph.
        const auto deepest = std::min_element(planet.elevation.begin(), planet.elevation.end());
        dryOutlet = planet.marineSourceCell >= 0 ? planet.marineSourceCell : int32_t(deepest - planet.elevation.begin());
        visited[dryOutlet] = 1;
        // With no receiving sea this is a terminal freshwater basin. The
        // entire stock concentrated in its source cell bounds its possible
        // stage. The local saddle solve still governs all actual flooding.
        double ceiling = planet.elevation[dryOutlet];
        if (priorFresh > 0.0) {
            constexpr double outside = std::numeric_limits<double>::infinity();
            const double depth = std::nextafter(priorFresh / grid.area[dryOutlet], outside);
            ceiling = std::nextafter(ceiling + depth, outside);
        }
        heap.push_back({ceiling, dryOutlet});
    }
    const bool storing = settling || dtYears > 0.0;
    if (storing) {
        planet.freshwaterLevel.assign(n, DryWaterLevel);
        planet.freshwaterCellM3.assign(n, 0.0);
        // Retained marine overflow can cap an existing freshwater layer.
        if (!hasMarineStock && !planet.marinePoolLevel.empty()) {
            for (size_t i = 0; i < n; ++i) {
                if (carried[i] <= 0.0 || planet.marinePoolLevel[i] <= planet.elevation[i]) continue;
                planet.freshwaterCellM3[i] = carried[i];
                planet.freshwaterLevel[i] = planet.elevation[i] + carried[i] / grid.area[i];
                carried[i] = 0.0;
            }
        }
    }
    // Seawater can cycle through the atmosphere many times. Bound the net
    // accumulation in lakes by available marine stock and exposed evaporation.
    const double evaporationSupply = hasMarineStock ? exposedEvaporation : marineEvaporation * std::max(0.0, dtYears);
    double marineTransferM3 = std::min(std::max(0.0, planet.surfaceWater - priorFresh), evaporationSupply);

    // The flood produces a downstream-first DAG, including land below sea level behind divides.
    while (!heap.empty()) {
        std::pop_heap(heap.begin(), heap.end(), heapGreater);
        const auto [height, cell] = heap.back();
        heap.pop_back();
        flow.order.push_back(cell);
        filled[cell] = height;
        const uint8_t deg = grid.degree[cell];
        const auto& nbrs = grid.neighbors[cell];
        for (int k = 0; k < deg; ++k) {
            const int32_t other = nbrs[k];
            if (visited[other]) continue;
            visited[other] = 1;
            flow.downstream[other] = cell;
            heap.push_back({std::max(height, double(planet.elevation[other])), other});
            std::push_heap(heap.begin(), heap.end(), heapGreater);
        }
    }

    std::vector<int32_t> lakeOf(n, -1);
    std::vector<LakeBasin> lakes;
    const auto hasStorage = [&](int32_t cell) {
        return (flow.downstream[cell] >= 0 || cell == dryOutlet) && filled[cell] > planet.elevation[cell];
    };
    for (int32_t cell : flow.order) {
        if (lakeOf[cell] >= 0 || !hasStorage(cell)) continue;
        const int32_t lake = int32_t(lakes.size());
        lakes.push_back({{cell}, filled[cell]});
        auto& floor = lakes.back().floor;
        lakeOf[cell] = lake;
        // The first member supplies the downstream outlet. Other members can
        // receive a different flood-tree parent at the same physical sill.
        for (size_t k = 0; k < floor.size(); ++k) {
            const int32_t member = floor[k];
            for (int d = 0; d < grid.degree[member]; ++d) {
                const int32_t neighbor = grid.neighbors[member][d];
                if (lakeOf[neighbor] >= 0 || filled[neighbor] != filled[cell] || !hasStorage(neighbor)) continue;
                lakeOf[neighbor] = lake;
                floor.push_back(neighbor);
            }
        }
    }

    flow.discharge = own;
    std::vector<int32_t> pondOf(n, -1);
    const LakeWater lakeWater{rainRunoff, flow.discharge, carried, lakeOf, pondOf};
    double toMarine = 0.0;
    for (auto it = flow.order.rbegin(); it != flow.order.rend(); ++it) {
        const int32_t cell = *it;
        const int32_t below = flow.downstream[cell];
        double& water = flow.discharge[cell];
        double stock = carried[cell];
        const int32_t lakeIndex = lakeOf[cell];
        if (lakeIndex >= 0) {
            auto& lake = lakes[lakeIndex];
            lake.inflow += water;
            lake.retained += stock;
            if (lake.floor.front() != cell) {
                // Keep member runoff for the lake balance and settle its load
                // at this receiving floor. Only the outlet sends overflow.
                flow.downstream[cell] = -1;
                continue;
            }
            const auto release = advanceSphereLake(planet, lake, lakeWater, dtYears, marineTransferM3, settling);
            // Only this outlet carries the solved outer-basin overflow. Loads
            // intercepted on other floors stay there at this resolution.
            water = release.overflow;
            stock = release.drainage;
        }
        if (below >= 0) {
            flow.discharge[below] += water;
            carried[below] += stock;
        } else if (storing && hasMarineStock && cell != dryOutlet && stock > 0.0) {
            planet.marineCellM3[cell] += stock;
            toMarine += stock;
        }
        // Channel depth is a gameplay-scale rating curve. Standing water has its own level.
        if (!settling && below >= 0 && lakeIndex < 0 && water > 5e9) {
            const double stage = std::clamp(0.4 + 1.8 * exact::pow(water / 1e11, 0.35), 0.4, 8.0);
            planet.riverLevel[cell] = float(planet.elevation[cell] + stage);
        }
    }
    if (storing) {
        planet.freshwaterVolume = std::accumulate(planet.freshwaterCellM3.begin(), planet.freshwaterCellM3.end(), 0.0);
        if (hasMarineStock && dtYears > 0.0)
            exchangeLakeWater(planet, evaporation,
                              riverFunding ? std::span(riverFunding->marineAllowanceM3) : std::span<double>{},
                              toMarine + (planet.freshwaterVolume - priorFresh));
    }
    if (!settling)
        for (size_t i = 0; i < n; ++i) planet.riverDischarge[i] = float(flow.discharge[i]);
    if (riverFunding && hasMarineStock) {
        if (!evaporation.empty()) {
            riverFunding->availableM3 = marineTransferM3;
        } else {
            const double annualRunoff = std::accumulate(own.begin(), own.end(), 0.0);
            riverFunding->availableM3 = std::min(fundingExposedEvap, annualRunoff);
        }
    }
    return flow;
}

struct Load {
    double felsic{}, basalt{};
};

constexpr double ReferenceDischarge = 1.0e11; // m³/yr
constexpr double ReferenceReach = 110000.0;   // m, effective L6 reach length and width
// Bedrock stream-power scale calibrated to post-orogenic e-folding ~60-120 Myr
// (Stock & Montgomery 1999; Baldwin et al. 2003, credits/landscape.md).
constexpr double ErosionScale = 2800.0;       // m/Myr per unit slope at reference unit discharge

SurfaceCut entrainRiverBed(SpherePlanet& planet, size_t cell, double drop, double reach,
                          double discharge, double dtMyr, SphereRiverExchange* exchange) {
    const double area = planet.grid->area[cell];
    const double cover = sedimentVolume(planet, cell);
    const double coverSolid = planet.sediment[cell] + planet.basaltSediment[cell];
    const double coverExpansion = coverSolid > 0.0 ? cover / coverSolid : 1.0;
    const Basement basement = planet.basement.empty() ? Basement::Oceanic : planet.basement[cell];
    const double rockK = basement == Basement::Craton ? 0.84
                       : basement == Basement::Orogen ? 0.90
                       : basement == Basement::Arc ? 1.04
                       : 1.0;
    // SPACE (Shobe et al. 2017, Eqs. 7–8): cover shelters rock and supplies
    // entrainable solids. Convert solid sediment removal to geometric bed lowering.
    const double exposure = exact::exp(-cover / (area * FluvialCoverShieldingM));
    const double rockWeight = rockK * exposure;
    const double coverWeight = 1.22 * (1.0 - exposure) * coverExpansion;
    const double weight = rockWeight + coverWeight;
    // The unresolved fluvial bed occupies the effective L6 footprint. Freeze
    // the receiver grade and these coefficients over this geological interval.
    const double unitDischarge = discharge * reach / area;
    const double power = ErosionScale * exact::pow(unitDischarge / (ReferenceDischarge / ReferenceReach), 0.45);
    const double removed = area * drop * -exact::expm1(-weight * power * dtMyr / reach);
    const auto stocks = [&] {
        return std::array{planet.felsic[cell], planet.basalt[cell], planet.sediment[cell], planet.basaltSediment[cell]};
    };
    const auto prior = exchange ? stocks() : std::array<double, 4>{};
    const auto coverCut = cutSphereCover(planet, cell, removed * (coverWeight / weight));
    const auto rockCut = cutSphereBedrock(planet, cell, removed * (rockWeight / weight));
    if (exchange) {
        const auto after = stocks();
        for (size_t part = 0; part < prior.size(); ++part) exchange->removedM3[part] += prior[part] - after[part];
    }
    return {coverCut.felsic + rockCut.felsic, coverCut.basalt + rockCut.basalt, rockCut.water,
            coverCut.volume + rockCut.volume};
}

} // namespace

void settleSphereLakes(SpherePlanet& planet) {
    if (planet.freshwaterVolume <= 0.0) return;
    if (planet.marineCellM3.empty()) routeWater(planet, 0.0, true);
    else settleSphereStandingWater(planet, false);
}

void erodeSphereSurface(SpherePlanet& planet, double dtYears, std::span<SphereRiverExchange> exchange,
                        SphereRiverFunding* riverFunding) {
    const IcoGrid& grid = *planet.grid;
    const size_t n = size_t(grid.cells);
    if (dtYears > 0.0 && !exchange.empty() && exchange.size() != n)
        throw std::invalid_argument("river exchanges must have one entry per cell");
    const RiverNetwork flow = routeWater(planet, dtYears, false, riverFunding);
    if (dtYears <= 0.0 || flow.order.empty()) return;
    std::vector<Load> load(n);
    std::vector<double> marineMouthQ(n, 0.0);
    std::vector<Load> marineMouthLoad(n);
    if (planet.basaltSediment.empty()) planet.basaltSediment.assign(n, 0.0);
    const double dtMyr = dtYears / Myr;
    double releasedWater = 0.0;
    for (auto it = flow.order.rbegin(); it != flow.order.rend(); ++it) {
        const size_t i = size_t(*it);
        const int32_t below = flow.downstream[i];
        auto* transfers = exchange.empty() ? nullptr : &exchange[i];
        const Load incoming = load[i];
        SurfaceCut entrained;
        Load outgoing;
        if (below >= 0 && flow.discharge[i] > 0.0) {
            const size_t j = size_t(below);
            const bool submerged = std::max(planet.freshwaterLevel[i], marineLevelAt(planet, i)) > planet.elevation[i];
            const double base = std::max({double(planet.elevation[j]), planet.freshwaterLevel[j], marineLevelAt(planet, j)});
            const double drop = submerged ? 0.0 : std::max(0.0, double(planet.elevation[i]) - base);
            if (drop > 0.0) {
                const auto& neighbors = grid.neighbors[i];
                const size_t side = size_t(std::find(neighbors.begin(), neighbors.end(), below) - neighbors.begin());
                const double reach = grid.edges[grid.cellEdges[i][side]].distance;
                entrained = entrainRiverBed(planet, i, drop, reach, flow.discharge[i], dtMyr, transfers);
                releasedWater += entrained.water;
                placeSphereSurfaceWater(planet, i, entrained.water);
                planet.ledger.eroded += entrained.volume;
            }

            const auto passage = sphereSedimentPassage(flow.discharge[i], grid.area[i]);
            outgoing.felsic = passage.incoming * incoming.felsic + passage.local * entrained.felsic;
            outgoing.basalt = passage.incoming * incoming.basalt + passage.local * entrained.basalt;
            if (!submerged && marineLevelAt(planet, j) > planet.elevation[j] && (outgoing.felsic + outgoing.basalt) > 0.0) {
                marineMouthQ[j] += flow.discharge[i];
                marineMouthLoad[j].felsic += outgoing.felsic;
                marineMouthLoad[j].basalt += outgoing.basalt;
            } else {
                load[j].felsic += outgoing.felsic;
                load[j].basalt += outgoing.basalt;
            }
        }
        const double laidFelsic = (incoming.felsic + entrained.felsic) - outgoing.felsic;
        const double laidBasalt = (incoming.basalt + entrained.basalt) - outgoing.basalt;
        const double priorFelsic = planet.sediment[i], priorBasalt = planet.basaltSediment[i];
        planet.sediment[i] = priorFelsic + laidFelsic;
        planet.basaltSediment[i] = priorBasalt + laidBasalt;
        if (transfers) {
            transfers->depositedM3[0] += planet.sediment[i] - priorFelsic;
            transfers->depositedM3[1] += planet.basaltSediment[i] - priorBasalt;
        }
        planet.ledger.deposited += sedimentVolume(laidFelsic, laidBasalt);
    }

    // River-fed hyperpycnal turbidity currents plunge and incise submarine canyons
    // only when flood-peak suspended sediment concentration (~35-42 kg/m^3 critical
    // concentration at modern salinity) overcomes the freshwater-to-seawater density
    // deficit (~26-27 kg/m^3; Mulder & Syvitski 1995; Mulder et al. 2003; Harris &
    // Whiteway 2011, credits/coasts.md). Hypopycnal plumes settle passively at the mouth.
    constexpr double FreshWaterDensity = 1000.0;
    constexpr double FloodPeakConcentrationFactor = 10.0; // Mulder & Syvitski (1995) flood/mean ratio
    constexpr double ReferenceExcessDensityKgM3 = 40.0;
    const double seawaterDeficitKgM3 = std::max(1.0, 0.76 * std::max(0.0, planet.salinity));
    for (size_t mouth = 0; mouth < n; ++mouth) {
        Load carried = marineMouthLoad[mouth];
        const double carriedVol = carried.felsic + carried.basalt;
        if (carriedVol <= 0.0) continue;
        const double sedMassKg = carried.felsic * FelsicDensity + carried.basalt * BasaltDensity;
        const double sedDensity = sedMassKg / carriedVol;
        const double concKgM3 = (dtYears > 0.0 && marineMouthQ[mouth] > 0.0)
            ? FloodPeakConcentrationFactor * (sedMassKg / dtYears) / marineMouthQ[mouth] : 0.0;
        const double excessDensity = concKgM3 * (1.0 - FreshWaterDensity / sedDensity) - seawaterDeficitKgM3;
        if (excessDensity <= 0.0) {
            // Hypopycnal plume: buoyant river water spreads over denser seawater and
            // deposits its sediment load passively at the mouth cell.
            const double priorF = planet.sediment[mouth], priorB = planet.basaltSediment[mouth];
            planet.sediment[mouth] = priorF + carried.felsic;
            planet.basaltSediment[mouth] = priorB + carried.basalt;
            if (!exchange.empty()) {
                exchange[mouth].depositedM3[0] += planet.sediment[mouth] - priorF;
                exchange[mouth].depositedM3[1] += planet.basaltSediment[mouth] - priorB;
            }
            planet.ledger.deposited += sedimentVolume(carried.felsic, carried.basalt);
            continue;
        }
        const double hyperScale = std::clamp(excessDensity / ReferenceExcessDensityKgM3, 0.0, 4.0);
        const double qRatio = std::clamp(marineMouthQ[mouth] / ReferenceDischarge, 0.05, 8.0);
        size_t cur = mouth;
        for (int hop = 0; hop < 12; ++hop) {
            const double curElev = planet.elevation[cur];
            const double curSea = marineLevelAt(planet, cur);
            int32_t steepest = -1;
            double bestSlope = 0.0;
            double bestDrop = 0.0;
            if (curSea > curElev) {
                const uint8_t deg = grid.degree[cur];
                for (uint8_t k = 0; k < deg; ++k) {
                    const int32_t nb = grid.neighbors[cur][k];
                    if (marineLevelAt(planet, size_t(nb)) <= planet.elevation[size_t(nb)]) continue;
                    const double drop = curElev - double(planet.elevation[size_t(nb)]);
                    if (drop <= 0.0) continue;
                    const double reach = grid.edges[size_t(grid.cellEdges[cur][k])].distance;
                    const double slope = drop / std::max(reach, 1.0);
                    if (slope > bestSlope || (slope == bestSlope && (steepest < 0 || nb < steepest))) {
                        bestSlope = slope;
                        bestDrop = drop;
                        steepest = nb;
                    }
                }
            }
            if (steepest < 0 || hop == 11) {
                const double priorF = planet.sediment[cur], priorB = planet.basaltSediment[cur];
                planet.sediment[cur] = priorF + carried.felsic;
                planet.basaltSediment[cur] = priorB + carried.basalt;
                if (!exchange.empty()) {
                    exchange[cur].depositedM3[0] += planet.sediment[cur] - priorF;
                    exchange[cur].depositedM3[1] += planet.basaltSediment[cur] - priorB;
                }
                planet.ledger.deposited += sedimentVolume(carried.felsic, carried.basalt);
                break;
            }
            // Active turbidity incision on continental slopes (>0.25% macro gradient), scaled
            // continuously by hyperpycnal excess density so weak plumes never jump to full incision.
            if (bestSlope > 0.0025 && (planet.magmaShare.empty() || planet.magmaShare[cur] < 0.35f)) {
                const double area = grid.area[cur];
                const double fluxScale = std::sqrt(qRatio) * hyperScale * (bestSlope / 0.015);
                const double maxCut = 0.14 * area * bestDrop;
                const double wanted = std::min(maxCut, area * bestDrop * -exact::expm1(-0.08 * fluxScale * dtMyr));
                if (wanted > 0.0) {
                    const auto priorStocks = std::array{planet.felsic[cur], planet.basalt[cur],
                                                        planet.sediment[cur], planet.basaltSediment[cur]};
                    const auto cut = cutSphereSurface(planet, cur, wanted);
                    if (!exchange.empty()) {
                        const auto afterStocks = std::array{planet.felsic[cur], planet.basalt[cur],
                                                            planet.sediment[cur], planet.basaltSediment[cur]};
                        for (size_t part = 0; part < 4; ++part)
                            exchange[cur].removedM3[part] += priorStocks[part] - afterStocks[part];
                    }
                    carried.felsic += cut.felsic;
                    carried.basalt += cut.basalt;
                    releasedWater += cut.water;
                    placeSphereSurfaceWater(planet, cur, cut.water);
                    planet.ledger.eroded += cut.volume;
                }
            }
            // Bypass steep canyon walls; progressively settle onto lower-slope turbidite fans.
            const double settleShare = std::clamp(exact::exp(-bestSlope / 0.004), 0.05, 0.90);
            const double depF = carried.felsic * settleShare;
            const double depB = carried.basalt * settleShare;
            carried.felsic -= depF;
            carried.basalt -= depB;
            const double priorF = planet.sediment[cur], priorB = planet.basaltSediment[cur];
            planet.sediment[cur] = priorF + depF;
            planet.basaltSediment[cur] = priorB + depB;
            if (!exchange.empty()) {
                exchange[cur].depositedM3[0] += planet.sediment[cur] - priorF;
                exchange[cur].depositedM3[1] += planet.basaltSediment[cur] - priorB;
            }
            planet.ledger.deposited += sedimentVolume(depF, depB);
            cur = size_t(steepest);
        }
    }
    releaseBoundWater(planet, releasedWater, CrustWaterDestination::Surface);
}

SphereSedimentPassage sphereSedimentPassage(double dischargeM3Yr, double bedAreaM2) {
    if (dischargeM3Yr <= 0.0) return {};
    // Integrate SPACE Eqs. 3 and 11 with constant discharge and uniform
    // entrainment over the reach. Local load travels only its remaining length.
    const double settling = FluvialSettlingMPerYear * (bedAreaM2 / dischargeM3Yr);
    if (settling <= 0.0) return {1.0, 1.0};
    return {exact::exp(-settling), -exact::expm1(-settling) / settling};
}

} // namespace derivean::sim
