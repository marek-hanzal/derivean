// Cohesive Priority-Flood routing, lake settlement, fluvial/glacial/hillslope erosion and sediment sweeps sharing one graph (1345 lines).
#include "petrology/constant/Crust.hpp"
#include "hydrology/constant/Fluvial.hpp"
#include "hydrology/fn/Evaporation.hpp"
#include "mantle/constant/Mantle.hpp"
#include "physics/constant/Codata.hpp"
#include "physics/constant/Earth.hpp"
#include "physics/constant/Water.hpp"
#include "sphere/fn/SphereSurface.hpp"
#include "radiation/fn/WaterPhase.hpp"
#include "core/fn/Approx.hpp"
#include "core/fn/Exact.hpp"

#include "astronomy/constant/Sky.hpp"
#include "sphere/constant/Fluvial.hpp"
#include "sphere/fn/SphereCrustWater.hpp"
#include "sphere/fn/SphereLake.hpp"
#include "ocean/fn/Marine.hpp"
#include "sphere/fn/SphereSurfacePhase.hpp"

#include "ocean/constant/SeaLevel.hpp"
#include "isostasy/fn/SurfaceCut.hpp"
#include <algorithm>
#include <array>
#include <cmath>
#include <limits>
#include <numbers>
#include <numeric>
#include <queue>
#include <stdexcept>

namespace derivean::sim {
namespace {

struct Load {
    double felsic{}, basalt{};
};

struct RiverNetwork {
    std::vector<int32_t> downstream, downstreamEdge, order;
    std::vector<double> discharge;
    std::vector<double> lakeVolumeM3;
    bool rains{};
};

struct RiverWorkspace {
    RiverNetwork flow;
    std::vector<double> carried, filled, own, evaporation, marineHead, iceFlux;
    std::vector<std::pair<double, int32_t>> heap;
    std::vector<uint8_t> visited;
    std::vector<int32_t> lakeOf, pondOf;
    std::vector<LakeBasin> lakes;
    std::vector<Load> load, marineMouthLoad, sinkRingSpill, hillDep;
    std::vector<double> marineMouthQ;
    std::vector<uint32_t> dirtySpillCells, activeMouths;
};

RiverWorkspace& riverWorkspace() {
    static thread_local RiverWorkspace tlsWs;
    return tlsWs;
}

void exchangeLakeWater(planet::Planet& planet, std::span<double> evaporation,
                       std::span<double> riverAllowance, double netToLand) {
    auto& marine = planet.ocean.marineCellM3;
    if (netToLand > 0.0) {
        const auto before = riverAllowance.empty() ? std::vector<double>{} : marine;
        const double taken = withdrawSphereLiquid(marine, evaporation, netToLand);
        for (size_t i = 0; i < before.size(); ++i)
            riverAllowance[i] = std::max(0.0, riverAllowance[i] - (before[i] - marine[i]));
        if (netToLand - taken > 1.0e-12 * planet.ocean.surfaceWater)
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
        planet.ocean.surfaceWater += netToLand;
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

RiverNetwork& routeWater(planet::Planet& planet, double dtYears, bool settling = false,
                         SphereRiverFunding* riverFunding = nullptr) {
    const grid::IcoGrid& grid = *planet.grid;
    const size_t n = size_t(grid.cells);
    RiverWorkspace& ws = riverWorkspace();
    RiverNetwork& flow = ws.flow;
    flow.downstream.assign(n, -1);
    flow.downstreamEdge.assign(n, -1);
    flow.order.clear();
    if (flow.order.capacity() < n) flow.order.reserve(n);
    flow.discharge.assign(n, 0.0);
    flow.lakeVolumeM3.assign(n, 0.0);
    flow.rains = false;
    if (!settling) {
        planet.hydrology.riverDischarge.assign(n, 0.0f);
        planet.hydrology.riverLevel.assign(n, float(ocean::DryWaterLevel));
    }
    if (planet.hydrology.freshwaterLevel.empty()) planet.hydrology.freshwaterLevel.assign(n, ocean::DryWaterLevel);
    if (planet.ocean.surfaceWater <= 0.0 || n == 0) return flow;

    // Committed stocks move over the new bed. A head alone is accepted for
    // older worlds and fixtures with no stored freshwater field.
    auto& carried = ws.carried;
    if (!planet.hydrology.freshwaterCellM3.empty()) {
        carried.assign(planet.hydrology.freshwaterCellM3.begin(), planet.hydrology.freshwaterCellM3.end());
    } else {
        carried.resize(n);
        for (size_t i = 0; i < n; ++i)
            carried[i] = std::max(0.0, planet.hydrology.freshwaterLevel[i] - planet.topography.elevation[i]) * grid.area[i];
    }
    const double priorFresh = std::accumulate(carried.begin(), carried.end(), 0.0);
    using Entry = std::pair<double, int32_t>;
    auto& heap = ws.heap;
    heap.clear();
    if (heap.capacity() < n / 2) heap.reserve(n / 2);
    // 4-ary min-heap with identical (height, cell) total order as std::push_heap/pop_heap
    // (halves tree depth and cache misses while preserving bit-identical pop sequence).
    const auto heapPush = [&](Entry item) {
        size_t i = heap.size();
        heap.push_back(item);
        while (i > 0) {
            const size_t p = (i - 1) >> 2;
            if (!(item < heap[p])) break;
            heap[i] = heap[p];
            i = p;
        }
        heap[i] = item;
    };
    const auto heapPop = [&]() -> Entry {
        const Entry top = heap[0];
        const Entry last = heap.back();
        heap.pop_back();
        const size_t sz = heap.size();
        if (sz > 0) {
            size_t i = 0;
            for (;;) {
                const size_t c0 = (i << 2) + 1;
                if (c0 >= sz) break;
                size_t best = c0;
                const size_t cEnd = std::min(sz, c0 + 4);
                for (size_t c = c0 + 1; c < cEnd; ++c)
                    if (heap[c] < heap[best]) best = c;
                if (!(heap[best] < last)) break;
                heap[i] = heap[best];
                i = best;
            }
            heap[i] = last;
        }
        return top;
    };
    const auto heapBuild = [&]() {
        const size_t sz = heap.size();
        if (sz <= 1) return;
        for (size_t start = ((sz - 2) >> 2) + 1; start-- > 0;) {
            const Entry item = heap[start];
            size_t i = start;
            for (;;) {
                const size_t c0 = (i << 2) + 1;
                if (c0 >= sz) break;
                size_t best = c0;
                const size_t cEnd = std::min(sz, c0 + 4);
                for (size_t c = c0 + 1; c < cEnd; ++c)
                    if (heap[c] < heap[best]) best = c;
                if (!(heap[best] < item)) break;
                heap[i] = heap[best];
                i = best;
            }
            heap[i] = item;
        }
    };
    auto& visited = ws.visited;
    auto& filled = ws.filled;
    auto& own = ws.own;
    visited.assign(n, 0);
    filled.assign(n, ocean::DryWaterLevel);
    own.assign(n, 0.0);
    const auto temperatureAt = [&](size_t cell) {
        return planet.climate.temperature.empty() ? 288.15f : planet.climate.temperature[cell];
    };
    const bool hasMarineStock = !planet.ocean.marineCellM3.empty();
    auto& evaporation = ws.evaporation;
    evaporation.assign(hasMarineStock && dtYears > 0.0 ? n : 0, 0.0);
    const double fundingYears = dtYears > 0.0 ? dtYears : 1.0;
    if (riverFunding) riverFunding->marineAllowanceM3.assign(hasMarineStock ? n : 0, 0.0);
    double marineEvaporation = 0.0;
    double exposedEvaporation = 0.0;
    double fundingExposedEvap = 0.0;
    bool exposedFreshwater = false;
    bool hasAnyMarine = false;
    auto& marineHead = ws.marineHead;
    marineHead.assign(n, ocean::DryWaterLevel);
    for (int32_t c = 0; c < grid.cells; ++c) {
        const size_t i = size_t(c);
        const double head = ocean::marineLevelAt(planet, i);
        const float kelvin = temperatureAt(i);
        if (head != ocean::DryWaterLevel) {
            hasAnyMarine = true;
            visited[i] = 1;
            marineHead[i] = head;
            filled[i] = head;
            // Open seawater supplies moisture even if a fresh layer lies below it.
            if (!settling && head > planet.hydrology.freshwaterLevel[i] && kelvin > float(radiation::seawaterFreezeKelvin(planet.ocean.salinity))) {
                const double demand = double(hydrology::evaporativeDemand(kelvin - 273.15f)) * grid.area[i];
                marineEvaporation += demand;
                if (hasMarineStock && demand > 0.0) {
                    const double cap = std::min(planet.ocean.marineCellM3[i], demand * fundingYears);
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
            own[i] = double(hydrology::runoffOf(planet.climate.precipitation[i], kelvin - 273.15f)) * grid.area[i];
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
        heapBuild();
    }
    const bool rains = marineEvaporation > 0.0 || exposedFreshwater;
    flow.rains = rains;
    if (!rains) std::fill(own.begin(), own.end(), 0.0);
    const auto rainRunoff = rains ? std::span<const double>(own) : std::span<const double>{};
    int32_t dryOutlet = -1;
    if (!hasAnyMarine) {
        // Closed freshwater storage can evaporate or drain before the next
        // marine fill, so its dry receiving basin still anchors the graph.
        const auto deepest = std::min_element(planet.topography.elevation.begin(), planet.topography.elevation.end());
        dryOutlet = planet.ocean.marineSourceCell >= 0 ? planet.ocean.marineSourceCell : int32_t(deepest - planet.topography.elevation.begin());
        visited[dryOutlet] = 1;
        // With no receiving sea this is a terminal freshwater basin. The
        // entire stock concentrated in its source cell bounds its possible
        // stage. The local saddle solve still governs all actual flooding.
        double ceiling = planet.topography.elevation[dryOutlet];
        if (priorFresh > 0.0) {
            constexpr double outside = std::numeric_limits<double>::infinity();
            const double depth = std::nextafter(priorFresh / grid.area[dryOutlet], outside);
            ceiling = std::nextafter(ceiling + depth, outside);
        }
        heap.push_back({ceiling, dryOutlet});
    }
    const bool storing = settling || dtYears > 0.0;
    if (storing) {
        planet.hydrology.freshwaterLevel.assign(n, ocean::DryWaterLevel);
        planet.hydrology.freshwaterCellM3.assign(n, 0.0);
        // Retained marine overflow can cap an existing freshwater layer.
        if (!hasMarineStock && !planet.ocean.marinePoolLevel.empty()) {
            for (size_t i = 0; i < n; ++i) {
                if (carried[i] <= 0.0 || planet.ocean.marinePoolLevel[i] <= planet.topography.elevation[i]) continue;
                planet.hydrology.freshwaterCellM3[i] = carried[i];
                planet.hydrology.freshwaterLevel[i] = planet.topography.elevation[i] + carried[i] / grid.area[i];
                carried[i] = 0.0;
            }
        }
    }
    // Seawater can cycle through the atmosphere many times. Bound the net
    // accumulation in lakes by available marine stock and exposed evaporation.
    const double evaporationSupply = hasMarineStock ? exposedEvaporation : marineEvaporation * std::max(0.0, dtYears);
    double marineTransferM3 = std::min(std::max(0.0, planet.ocean.surfaceWater - priorFresh), evaporationSupply);

    // The flood produces a downstream-first DAG, including land below sea level behind divides.
    const bool hasCellEdges = grid.cellEdges.size() == n;
    while (!heap.empty()) {
        const auto [height, cell] = heapPop();
        flow.order.push_back(cell);
        filled[cell] = height;
        const uint8_t deg = grid.degree[cell];
        const auto& nbrs = grid.neighbors[cell];
        for (int k = 0; k < deg; ++k) {
            const int32_t other = nbrs[k];
            if (visited[other]) continue;
            visited[other] = 1;
            flow.downstream[other] = cell;
            if (hasCellEdges) flow.downstreamEdge[other] = grid.cellEdges[cell][k];
            heapPush({std::max(height, double(planet.topography.elevation[other])), other});
        }
    }

    auto& lakeOf = ws.lakeOf;
    auto& lakes = ws.lakes;
    lakeOf.assign(n, -1);
    lakes.clear();
    const auto hasStorage = [&](int32_t cell) {
        return (flow.downstream[cell] >= 0 || cell == dryOutlet) && filled[cell] > planet.topography.elevation[cell];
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

    flow.discharge.assign(own.begin(), own.end());
    auto& pondOf = ws.pondOf;
    pondOf.assign(n, -1);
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
            double basinVol = 0.0;
            for (int32_t member : lake.floor) {
                const size_t mi = size_t(member);
                basinVol += std::max(0.0, planet.hydrology.freshwaterLevel[mi] - double(planet.topography.elevation[mi])) * grid.area[mi];
            }
            flow.lakeVolumeM3[size_t(cell)] = basinVol;
            // Only this outlet carries the solved outer-basin overflow. Loads
            // intercepted on other floors stay there at this resolution.
            water = release.overflow;
            stock = release.drainage;
        }
        if (below >= 0) {
            flow.discharge[below] += water;
            carried[below] += stock;
        } else if (storing && hasMarineStock && cell != dryOutlet && stock > 0.0) {
            planet.ocean.marineCellM3[cell] += stock;
            toMarine += stock;
        }
        // Channel depth follows Leopold & Maddock (1953) hydraulic width W_c = 4 sqrt(Q_s)
        // and Manning's equation h = (n Q_s / (W_c sqrt(S)))^(3/5) (credits/landscape.md).
        if (!settling && below >= 0 && lakeIndex < 0 && water > 5e9) {
            const int32_t edgeIdx = flow.downstreamEdge[size_t(cell)];
            const double reach = edgeIdx >= 0 ? grid.edges[size_t(edgeIdx)].distance : grid.meanSpacing;
            const double slope = std::max(1.0e-5,
                (double(planet.topography.elevation[size_t(cell)]) - double(planet.topography.elevation[size_t(below)])) / std::max(reach, 1.0));
            const double qS = water / astronomy::JulianYear;
            const double widthM = std::max(1.0, FluvialChannelWidthCoeff * std::sqrt(qS));
            const double stage = std::clamp(core::approx::pow(hydrology::BedRoughness * qS / (widthM * std::sqrt(slope)), 0.6), 0.3, 18.0);
            planet.hydrology.riverLevel[size_t(cell)] = float(planet.topography.elevation[size_t(cell)] + stage);
        }
    }
    if (storing) {
        planet.hydrology.freshwaterVolume = std::accumulate(planet.hydrology.freshwaterCellM3.begin(), planet.hydrology.freshwaterCellM3.end(), 0.0);
        if (hasMarineStock && dtYears > 0.0)
            exchangeLakeWater(planet, evaporation,
                              riverFunding ? std::span(riverFunding->marineAllowanceM3) : std::span<double>{},
                              toMarine + (planet.hydrology.freshwaterVolume - priorFresh));
    }
    if (!settling)
        for (size_t i = 0; i < n; ++i) planet.hydrology.riverDischarge[i] = float(flow.discharge[i]);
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

// Leopold & Maddock (1953) hydraulic channel width W_c = 4 * sqrt(Q_s) (m).
// Keeps unit discharge q_ch = Q / W_c and channel bed area W_c * reach strictly
// mesh-independent across L4/L5/L6/L7 (credits/landscape.md).
double riverChannelWidthM(double dischargeM3Yr, double maxWidthM) {
    if (!(dischargeM3Yr > 0.0)) return 0.0;
    const double width = FluvialChannelWidthCoeff * std::sqrt(dischargeM3Yr / astronomy::JulianYear);
    return maxWidthM > 0.0 ? std::min(width, maxWidthM) : width;
}

// Ferguson & Church (2004) Eq. 4 & Table 2 universal grain settling velocity (m/s)
// for natural mineral grains (C_1 = 18, C_2 = 1.0, water kinematic viscosity nu = 1.004e-6 m²/s
// at 20 °C; credits/coasts.md, credits/landscape.md). Uses IEEE-754 exact std::sqrt only.
double fergusonChurchSettlingMs(double grainDiameterM, double grainDensityKgM3, double fluidDensityKgM3) {
    constexpr double C1 = 18.0;
    constexpr double C2 = 1.0;
    constexpr double WaterKinematicViscosityM2s = 1.004e-6;
    if (!(grainDiameterM > 0.0) || !(grainDensityKgM3 > fluidDensityKgM3) || !(fluidDensityKgM3 > 0.0)) return 0.0;
    const double rSub = (grainDensityKgM3 - fluidDensityKgM3) / fluidDensityKgM3;
    const double d2 = grainDiameterM * grainDiameterM;
    const double d3 = d2 * grainDiameterM;
    return (rSub * physics::Gravity * d2) / (C1 * WaterKinematicViscosityM2s + std::sqrt(0.75 * C2 * rSub * physics::Gravity * d3));
}

// Sklar & Dietrich (2001) Table 1 & Eq. 1 rock abrasion erodibility scaling K ~ sigma_T^(-2)
// relative to reference basaltic bedrock (sigma_T = 9.0 MPa; granite craton 10.0 MPa,
// metamorphic orogen 9.5 MPa, volcanic arc tuff/andesite 8.5 MPa, sedimentary cover 5.5 MPa,
// weak marine mudstone 2.0 MPa; credits/landscape.md).
constexpr double BasaltTensileMpa = 9.0;
constexpr double CratonGraniteTensileMpa = 10.0;
constexpr double OrogenMetamorphicTensileMpa = 9.5;
constexpr double ArcVolcanicTensileMpa = 8.5;
constexpr double SedimentCoverTensileMpa = 5.5;
constexpr double MarineMudTensileMpa = 2.0;

constexpr double CoverRelativeErodibility =
    (BasaltTensileMpa / SedimentCoverTensileMpa) * (BasaltTensileMpa / SedimentCoverTensileMpa);
constexpr double MarineMudOverRockErodibility =
    (BasaltTensileMpa / MarineMudTensileMpa) * (BasaltTensileMpa / MarineMudTensileMpa);

double rockErodibilityRelative(petrology::Basement basement) {
    const double sigmaT = basement == petrology::Basement::Craton ? CratonGraniteTensileMpa
                        : basement == petrology::Basement::Orogen ? OrogenMetamorphicTensileMpa
                        : basement == petrology::Basement::Arc ? ArcVolcanicTensileMpa
                        : BasaltTensileMpa;
    const double ratio = BasaltTensileMpa / sigmaT;
    return ratio * ratio;
}

// Whipple & Tucker (1999) / Howard (1994) / Stock & Montgomery (1999, Table 2) stream-power
// bedrock incision law E = K * A^m * S^n (m = 0.45, n = 1.0, K_basalt = 0.70e-6 m^(0.1)/yr,
// ice-free mean continental runoff r_bar = 0.30 m/yr, Trenberth et al. 2007; credits/landscape.md).
constexpr double StreamPowerAreaExp = 0.45;
constexpr double StockMontgomeryBasaltK = 0.70e-6; // m^(1 - 2m)/yr at m = 0.45, n = 1
constexpr double MeanContinentalRunoffMYr = 0.30; // Trenberth et al. (2007) Fig. 1 ice-free land runoff

// Mesh-independent stream-power bedrock incision coefficient K * A_eff^0.45 (m/yr per unit slope)
// using hydraulic unit discharge q_ch = Q / W_c(Q) so W_c = 4 sqrt(Q_s) reduces A_eff to Q / r_bar
// on unconstrained channels and scales consistently when channel width is cell-bounded.
double streamPowerRateMYr(double dischargeM3Yr, double maxWidthM) {
    if (!(dischargeM3Yr > 0.0)) return 0.0;
    const double widthM = riverChannelWidthM(dischargeM3Yr, maxWidthM);
    if (!(widthM > 0.0)) return 0.0;
    const double unitDischarge = dischargeM3Yr / widthM;
    const double equivQ = (FluvialChannelWidthCoeff * unitDischarge) * (FluvialChannelWidthCoeff * unitDischarge) / astronomy::JulianYear;
    const double effAreaM2 = equivQ / MeanContinentalRunoffMYr;
    return StockMontgomeryBasaltK * core::approx::pow(effAreaM2, StreamPowerAreaExp);
}

// Unified bedrock incision efficiency per unit stream power k_omega = E / omega (m / (yr * W/m²))
// anchored at Q_ref = 1e11 m³/yr via Stock & Montgomery (1999) and Whipple & Tucker (1999),
// shared by subaerial rivers and submarine turbidity canyons.
double unifiedStreamPowerEfficiency() {
    static const double value = [] {
        constexpr double RefQ = 1.0e11; // m³/yr
        const double qS = RefQ / astronomy::JulianYear;
        const double widthM = FluvialChannelWidthCoeff * std::sqrt(qS);
        const double unitQs = qS / widthM;
        const double ratePerSlopeMYr = StockMontgomeryBasaltK * core::exact::pow(RefQ / MeanContinentalRunoffMYr, StreamPowerAreaExp);
        return ratePerSlopeMYr / (physics::LiquidEquivalentDensity * physics::Gravity * unitQs);
    }();
    return value;
}

// Effective net in-channel suspended settling velocity (m/yr) combining Ferguson & Church (2004)
// Stokes settling for Wentworth (1922) medium silt (D = 1/32 mm = 31.25 um) with Rouse (1937) /
// Davy & Lague (2009) Eq. 9 turbulent suspension ratio P = w_s / (kappa * u_*), where u_* = sqrt(g h S)
// from Manning's equation (Manning 1890; Chow 1959; credits/landscape.md).
double channelEffectiveSettlingMYr(double dischargeM3Yr, double widthM, double slope) {
    constexpr double VonKarman = 0.41;
    constexpr double MediumSiltDiameterM = 1.0 / 32'000.0; // Wentworth (1922) 1/32 mm medium silt
    static const double WsSiltMs = fergusonChurchSettlingMs(MediumSiltDiameterM, petrology::FelsicDensity, physics::LiquidEquivalentDensity);
    if (!(dischargeM3Yr > 0.0) || !(widthM > 0.0)) return WsSiltMs * astronomy::JulianYear;
    if (!(slope > 0.0)) return WsSiltMs * astronomy::JulianYear;
    const double qS = dischargeM3Yr / astronomy::JulianYear;
    const double depthM = core::approx::pow(hydrology::BedRoughness * qS / (widthM * std::sqrt(slope)), 0.6);
    const double uStarMs = std::sqrt(physics::Gravity * depthM * slope);
    const double rouseFactor = uStarMs > 0.0 ? std::min(1.0, WsSiltMs / (VonKarman * uStarMs)) : 1.0;
    return WsSiltMs * rouseFactor * astronomy::JulianYear;
}

isostasy::SurfaceCut entrainRiverBed(planet::Planet& planet, size_t cell, double drop, double reach,
                          double discharge, double incomingDepositDepthM, double dtYears,
                          hydrology::RiverExchange* exchange) {
    const double area = planet.grid->area[cell];
    const double cover = isostasy::sedimentVolume(planet, cell);
    const double coverSolid = planet.crust.sediment[cell] + planet.crust.basaltSediment[cell];
    const double coverExpansion = coverSolid > 0.0 ? cover / coverSolid : 1.0;
    const petrology::Basement basement = planet.crust.basement.empty() ? petrology::Basement::Oceanic : planet.crust.basement[cell];
    const double rockK = rockErodibilityRelative(basement);
    // SPACE (Shobe et al. 2017, Eqs. 7–8; Sklar & Dietrich 2001, 2004): existing plus equilibrium
    // active alluvial cover shelters bedrock and supplies weaker unconsolidated solids.
    const double effectiveCoverM = cover / area + 0.5 * std::max(0.0, incomingDepositDepthM);
    const double exposure = core::approx::exp(-effectiveCoverM / FluvialCoverShieldingM);
    const double rockWeight = rockK * exposure;
    const double coverWeight = CoverRelativeErodibility * (1.0 - exposure) * coverExpansion;
    const double weight = rockWeight + coverWeight;
    // Exact Airy-rebounded surface-lowering fraction f_iso = 1 - rho / AsthenosphereDensity
    // (Baldwin et al. 2003): removing 1 m of rock lowers compensated topography by f_iso m.
    const double rockDensity = planet.crust.felsic[cell] > 0.0 ? petrology::FelsicDensity : petrology::BasaltDensity;
    const double fIsoRock = std::max(0.05, 1.0 - rockDensity / petrology::AsthenosphereDensity);
    const double fIsoCover = std::max(0.05, 1.0 - petrology::SedimentDensity / petrology::AsthenosphereDensity);
    const double rockShare = weight > 0.0 ? rockWeight / weight : 1.0;
    const double fIso = rockShare * fIsoRock + (1.0 - rockShare) * fIsoCover;
    const double powerMYr = streamPowerRateMYr(discharge, area / std::max(reach, 1.0));
    const double deltaZ = drop * -core::approx::expm1(-fIso * weight * powerMYr * dtYears / std::max(reach, 1.0));
    // Bound explicit per-step rock cut to <= 2.0 * drop so Airy-rebounded incision stays
    // monotonic without overshooting downstream accommodation space in a single multi-Myr step.
    const double removed = area * std::min(deltaZ / fIso, 2.0 * drop);
    const auto stocks = [&] {
        const double res = planet.crust.alteredCrust.empty() ? 0.0 : planet.crust.alteredCrust[cell].residue;
        return std::array{planet.crust.felsic[cell], planet.crust.basalt[cell] + res,
                          planet.crust.sediment[cell], planet.crust.basaltSediment[cell]};
    };
    const auto prior = exchange ? stocks() : std::array<double, 4>{};
    const double coverRequest = weight > 0.0 ? removed * (coverWeight / weight) : 0.0;
    const double rockRequest = weight > 0.0 ? removed * (rockWeight / weight) : 0.0;
    const auto coverCut = isostasy::cutCover(planet, cell, coverRequest);
    auto rockCut = isostasy::cutBedrock(planet, cell, rockRequest);
    // If thin alluvial cover strips mid-step, reallocate only the newly gained bedrock
    // exposure over the remaining step fraction (never double-counting rockCut).
    if (cover > 0.0 && coverRequest > coverCut.volume && coverCut.volume >= 0.999999 * cover) {
        const double remFrac = std::clamp((coverRequest - coverCut.volume) / coverRequest, 0.0, 1.0);
        const double remDrop = std::max(0.0, drop - (coverCut.volume * fIsoCover + rockCut.volume * fIsoRock) / area);
        const double postExposure = core::approx::exp(-0.5 * std::max(0.0, incomingDepositDepthM) / FluvialCoverShieldingM);
        const double gainedExposure = std::max(0.0, postExposure - exposure);
        const double extraDeltaZ = remDrop
            * -core::approx::expm1(-fIsoRock * rockK * gainedExposure * powerMYr * (remFrac * dtYears) / std::max(reach, 1.0));
        const double maxExtraWanted = std::max(0.0, area * 2.0 * drop - (coverCut.volume + rockCut.volume));
        const double extraWanted = std::min(area * (extraDeltaZ / fIsoRock), maxExtraWanted);
        if (extraWanted > 0.0) {
            const auto extraCut = isostasy::cutBedrock(planet, cell, extraWanted);
            rockCut.felsic += extraCut.felsic;
            rockCut.basalt += extraCut.basalt;
            rockCut.water += extraCut.water;
            rockCut.volume += extraCut.volume;
        }
    }
    if (exchange) {
        const auto after = stocks();
        for (size_t part = 0; part < prior.size(); ++part) exchange->removedM3[part] += prior[part] - after[part];
    }
    return {coverCut.felsic + rockCut.felsic, coverCut.basalt + rockCut.basalt, rockCut.water,
            coverCut.volume + rockCut.volume};
}

// Physical glacial basal sliding, thermal regime & abrasion state (Weertman 1957; Robin 1955;
// Hallet 1979; Paterson 1994; Cuffey & Paterson 2010; Herman et al. 2015; Koppes et al. 2015;
// Alley et al. 1997, credits/landscape.md).
struct GlacialBasalState {
    double slideSpeedMYr{};
    double iceThicknessM{};
    double basalMeltMYr{};
};

GlacialBasalState evaluateGlacialBasalState(const planet::Planet& planet, size_t cell,
                                            double iceFluxM3Yr, double slope, double reach,
                                            double surfaceK, double netAccumMYr) {
    if (!(iceFluxM3Yr > 0.0) || !(slope > 0.0)) return {};
    constexpr double IceDensityKgM3 = 917.0;                // Paterson (1994)
    constexpr double IceBasalYieldStressPa = 100.0e3;       // Paterson (1994); Cuffey & Paterson (2010) §8.10.2
    constexpr double IceConductivityWmK = 2.1;              // Paterson (1994) Table 10.1
    constexpr double IceDiffusivityM2Yr = 1.09e-6 * astronomy::JulianYear; // Paterson (1994) Table 10.1
    constexpr double IceLatentHeatJkg = 3.34e5;             // Paterson (1994)
    constexpr double ClausiusClapeyronKPerPa = 7.42e-8;     // Paterson (1994) Ch. 10
    constexpr double IceTriplePointMinK = 251.165;          // Ice Ih-III-Liquid triple point (Wagner et al. 2011; Cuffey & Paterson 2010)
    constexpr double WeertmanSlidingCoeff = 1.0e-8;         // m/(yr Pa²), u_s = 100 m/yr at tau_b = 1 bar (Paterson 1994)
    constexpr double WarmIceActivationJMol = 115'000.0;     // Cuffey & Paterson (2010) Ch. 3 near PMP
    const double area = planet.grid->area[cell];
    const double cellWidthM = std::max(1.0, area / std::max(reach, 1.0));
    const double unitIceFluxM2Yr = iceFluxM3Yr / cellWidthM;
    const double rhoIceG = IceDensityKgM3 * physics::Gravity;
    // Paterson (1994) plastic basal-yield glacier profile bounds ice thickness H <= sqrt(2 tau_0 L / (rho g))
    // without inflating flat-bed slopes. Steady shallow-ice balance q_ice = H * u_s with Weertman sliding
    // u_s = c_s * (rho g H S)^2 gives u_{s,temp} = (c_s (rho g)^2)^(1/3) * (q_ice * S)^(2/3).
    const double hPlasticCapM = std::sqrt((2.0 * IceBasalYieldStressPa * std::max(reach, 1.0)) / rhoIceG);
    const double cbrtQs = core::approx::cbrt(unitIceFluxM2Yr * slope);
    double uTempMYr = core::approx::cbrt(WeertmanSlidingCoeff * rhoIceG * rhoIceG) * cbrtQs * cbrtQs;
    if (!(uTempMYr > 0.0)) return {};
    const double hIceM = std::min(unitIceFluxM2Yr / uTempMYr, hPlasticCapM);
    const double tauBPa = std::min(IceBasalYieldStressPa, rhoIceG * hIceM * slope);
    uTempMYr = std::min(uTempMYr, WeertmanSlidingCoeff * tauBPa * tauBPa);
    // Geothermal heat flux from local geotherm or Jaupart & Mareschal (2015) Table 1 fallback.
    double qGeoWm2 = 0.065;
    if (cell < planet.crust.geotherm.size() && planet.crust.geotherm[cell] > 0.0f) {
        qGeoWm2 = petrology::FelsicConductivity * double(planet.crust.geotherm[cell]);
    } else if (cell < planet.crust.basement.size() && planet.crust.basement[cell] == petrology::Basement::Craton) {
        qGeoWm2 = 0.045;
    }
    // Robin (1955) / Paterson (1994) Ch. 10 vertical snow-advection thermal boundary layer
    // thickness h_th = H / sqrt(1 + (2/pi) Pe) comparing basal temperature T_b to pressure-melting point.
    // Evaluate geothermal basal regime first so frozen beds never self-ignite via fictitious temperate friction.
    const double peclet = netAccumMYr > 0.0 ? (netAccumMYr * hIceM / IceDiffusivityM2Yr) : 0.0;
    const double hThermalM = hIceM / std::sqrt(1.0 + (2.0 / std::numbers::pi) * peclet);
    const double tPmpK = std::max(IceTriplePointMinK, 273.15 - ClausiusClapeyronKPerPa * rhoIceG * hIceM);
    const auto coldSlidingFactor = [&](double tBedK) {
        return tBedK < tPmpK
            ? core::approx::exp(std::clamp((WarmIceActivationJMol / physics::MolarGasConstant)
                                     * (1.0 / tPmpK - 1.0 / std::max(100.0, tBedK)), -30.0, 0.0))
            : 1.0;
    };
    const double tBasalGeoK = std::min(tPmpK, surfaceK + (qGeoWm2 * hThermalM) / IceConductivityWmK);
    const double tfGeo = coldSlidingFactor(tBasalGeoK);
    const double fricFluxWm2 = tauBPa * ((uTempMYr * tfGeo) / astronomy::JulianYear);
    const double tBasalK = std::min(tPmpK, surfaceK + ((qGeoWm2 + fricFluxWm2) * hThermalM) / IceConductivityWmK);
    const double thermalSlidingFactor = coldSlidingFactor(tBasalK);
    const double uSlideMYr = uTempMYr * thermalSlidingFactor;
    const double basalMeltMYr = ((qGeoWm2 + tauBPa * (uSlideMYr / astronomy::JulianYear)) / (IceDensityKgM3 * IceLatentHeatJkg)) * astronomy::JulianYear;
    return {uSlideMYr, hIceM, basalMeltMYr};
}

isostasy::SurfaceCut entrainGlacialBed(planet::Planet& planet, size_t cell, double drop,
                             double slideSpeedMYr, double dtYears,
                             hydrology::RiverExchange* exchange) {
    if (!(drop > 0.0) || !(slideSpeedMYr > 0.0) || !(dtYears > 0.0)) return {};
    // Hallet (1979) / Herman et al. (2015) / Koppes et al. (2015) sliding-velocity abrasion law
    // E_g = K_g * u_s^2 with K_g = 2.7e-7 yr/m (Herman et al. 2015 Science, l ≈ 2.02).
    constexpr double HermanGlacialAbrasionCoeff = 2.7e-7; // yr/m
    const double area = planet.grid->area[cell];
    const petrology::Basement basement = planet.crust.basement.empty() ? petrology::Basement::Oceanic : planet.crust.basement[cell];
    const double rockK = rockErodibilityRelative(basement);
    const double rockDensity = planet.crust.felsic[cell] > 0.0 ? petrology::FelsicDensity : petrology::BasaltDensity;
    const double fIso = std::max(0.05, 1.0 - rockDensity / petrology::AsthenosphereDensity);
    const double erosionRateMYr = HermanGlacialAbrasionCoeff * rockK * slideSpeedMYr * slideSpeedMYr;
    const double deltaZ = drop * -core::approx::expm1(-fIso * erosionRateMYr * dtYears / drop);
    const double removed = area * std::min(deltaZ / fIso, 2.0 * drop);
    if (!(removed > 0.0)) return {};
    const auto stocks = [&] {
        const double res = planet.crust.alteredCrust.empty() ? 0.0 : planet.crust.alteredCrust[cell].residue;
        return std::array{planet.crust.felsic[cell], planet.crust.basalt[cell] + res,
                          planet.crust.sediment[cell], planet.crust.basaltSediment[cell]};
    };
    const auto prior = exchange ? stocks() : std::array<double, 4>{};
    const auto coverCut = isostasy::cutCover(planet, cell, removed);
    const auto rockCut = isostasy::cutBedrock(planet, cell, std::max(0.0, removed - coverCut.volume));
    if (exchange) {
        const auto after = stocks();
        for (size_t part = 0; part < prior.size(); ++part) exchange->removedM3[part] += prior[part] - after[part];
    }
    return {coverCut.felsic + rockCut.felsic, coverCut.basalt + rockCut.basalt, rockCut.water,
            coverCut.volume + rockCut.volume};
}

} // namespace

void settleSphereLakes(planet::Planet& planet) {
    if (planet.hydrology.freshwaterVolume <= 0.0) return;
    if (planet.ocean.marineCellM3.empty()) routeWater(planet, 0.0, true);
    else ocean::settleStandingWater(planet, false);
}

void erodeSphereSurface(planet::Planet& planet, double dtYears, std::span<hydrology::RiverExchange> exchange,
                        SphereRiverFunding* riverFunding) {
    const grid::IcoGrid& grid = *planet.grid;
    const size_t n = size_t(grid.cells);
    if (dtYears > 0.0 && !exchange.empty() && exchange.size() != n)
        throw std::invalid_argument("river exchanges must have one entry per cell");
    const RiverNetwork& flow = routeWater(planet, dtYears, false, riverFunding);
    if (dtYears <= 0.0 || planet.topography.elevation.size() != n) return;
    RiverWorkspace& ws = riverWorkspace();
    if (planet.crust.basaltSediment.empty()) planet.crust.basaltSediment.assign(n, 0.0);
    double releasedWater = 0.0;
    auto& preCover = ws.filled; // reuse scratch vector (no longer needed after routeWater)
    preCover.resize(n);
    for (size_t i = 0; i < n; ++i) preCover[i] = isostasy::sedimentVolume(planet, i);
    if (!flow.order.empty()) {
    auto& load = ws.load;
    auto& marineMouthQ = ws.marineMouthQ;
    auto& marineMouthLoad = ws.marineMouthLoad;
    auto& sinkRingSpill = ws.sinkRingSpill;
    auto& dirtySpillCells = ws.dirtySpillCells;
    auto& activeMouths = ws.activeMouths;
    auto& iceFlux = ws.iceFlux;
    load.assign(n, Load{});
    marineMouthQ.assign(n, 0.0);
    marineMouthLoad.assign(n, Load{});
    iceFlux.assign(n, 0.0);
    if (sinkRingSpill.size() != n) sinkRingSpill.assign(n, Load{});
    dirtySpillCells.clear();
    activeMouths.clear();
    const auto temperatureAt = [&](size_t cell) {
        return planet.climate.temperature.empty() ? 288.15f : planet.climate.temperature[cell];
    };
    // Clausius-Clapeyron ice sublimation scaled from Priestley-Taylor 0 °C evaporation over
    // snow albedo (0.80 vs open water 0.06) and latent heat of sublimation vs vaporization
    // (L_s = 2.834 MJ/kg, L_v = 2.45 MJ/kg, R_v = 461.52 J/(kg K); Murphy & Koop 2005).
    const auto snowSublimationMYr = [](double kelvin) {
        constexpr double SnowAlbedoFactor = (1.0 - 0.80) / (1.0 - 0.06);
        constexpr double LatentRatio = 2.45e6 / 2.834e6;
        constexpr double LsOverRvK = 2.834e6 / 461.52;
        const double sub0C = double(hydrology::evaporativeDemand(0.0f)) * SnowAlbedoFactor * LatentRatio;
        const double t = std::clamp(kelvin, 100.0, 273.15);
        return sub0C * core::approx::exp(LsOverRvK * (1.0 / 273.15 - 1.0 / t));
    };
    if (flow.rains && !planet.climate.precipitation.empty()) {
        for (size_t i = 0; i < n; ++i) {
            const float kelvin = temperatureAt(i);
            if (kelvin > 273.15f) continue;
            if (std::max(planet.hydrology.freshwaterLevel[i], ocean::marineLevelAt(planet, i)) > double(planet.topography.elevation[i])) continue;
            if (!planet.crust.magmaShare.empty() && planet.crust.magmaShare[i] >= float(mantle::CriticalMeltFraction)) continue;
            if (planet.climate.precipitation[i] > 0.0f) {
                const double netSnowMYr = std::max(0.0, double(planet.climate.precipitation[i]) - snowSublimationMYr(double(kelvin)));
                iceFlux[i] = netSnowMYr * grid.area[i];
            }
        }
    }
    for (auto it = flow.order.rbegin(); it != flow.order.rend(); ++it) {
        const size_t i = size_t(*it);
        const int32_t below = flow.downstream[i];
        auto* transfers = exchange.empty() ? nullptr : &exchange[i];
        const Load incoming = load[i];
        isostasy::SurfaceCut entrained;
        Load outgoing;
        if (below >= 0 && flow.discharge[i] > 0.0) {
            const size_t j = size_t(below);
            const int32_t edgeIdx = flow.downstreamEdge[i];
            const double reach = edgeIdx >= 0 ? grid.edges[size_t(edgeIdx)].distance : grid.meanSpacing;
            const bool isLake = planet.hydrology.freshwaterLevel[i] > planet.topography.elevation[i];
            const bool submerged = std::max(planet.hydrology.freshwaterLevel[i], ocean::marineLevelAt(planet, i)) > planet.topography.elevation[i];
            const double base = std::max({double(planet.topography.elevation[j]), planet.hydrology.freshwaterLevel[j], ocean::marineLevelAt(planet, j)});
            const double drop = submerged ? 0.0 : std::max(0.0, double(planet.topography.elevation[i]) - base);
            const double widthM = riverChannelWidthM(flow.discharge[i], grid.area[i] / std::max(reach, 1.0));
            const double slope = drop / std::max(reach, 1.0);
            // Rouse (1937) + Ferguson & Church (2004) suspended medium-silt settling speed
            // across Manning open-channel shear velocity u_* = sqrt(g h S).
            const double vSettleMYr = channelEffectiveSettlingMYr(flow.discharge[i], widthM, slope);
            const double effArea = widthM * std::max(reach, 1.0) * (vSettleMYr / FluvialSettlingMPerYear);
            const auto passage = sphereSedimentPassage(flow.discharge[i], effArea);
            if (drop > 0.0) {
                // Steady-state SPACE active alluvial cover (Shobe et al. 2017, Eqs. 2, 7 & 8):
                // balance incoming deposition flux D = (1 - P_in) (Q_sed / dt) / A against alluvial
                // entrainment capacity E_s,max = K_s A^m S, solving 1 - exp(-H_eq / H*) = D / E_s,max
                // so bedrock exposure stays strictly dt-invariant without an invented residence clock.
                const double incomingVol = isostasy::sedimentVolume(incoming.felsic, incoming.basalt);
                const double depRateMYr = dtYears > 0.0
                    ? (1.0 - passage.incoming) * (incomingVol / dtYears) / grid.area[i] : 0.0;
                const double maxCoverEntrainMYr = CoverRelativeErodibility
                    * streamPowerRateMYr(flow.discharge[i], grid.area[i] / std::max(reach, 1.0)) * slope;
                double activeIncomingCoverM = 0.0;
                if (depRateMYr > 0.0) {
                    const double loadRatio = maxCoverEntrainMYr > 0.0
                        ? std::min(0.99, depRateMYr / maxCoverEntrainMYr) : 0.99;
                    activeIncomingCoverM = -FluvialCoverShieldingM * core::exact::log(1.0 - loadRatio);
                }
                entrained = entrainRiverBed(planet, i, drop, reach, flow.discharge[i], activeIncomingCoverM, dtYears, transfers);
                releasedWater += entrained.water;
                ocean::placeSurfaceWater(planet, i, entrained.water);
                planet.ledger.eroded += entrained.volume;
            }

            if (isLake) {
                // Brune (1953) reservoir/lake trap efficiency E = tau / (tau + 0.012 yr) using
                // total lake basin volume: lakes trap >98% of incoming sediment as deltas/beds,
                // spilling excess downstream only if single-step deposition overfills the basin.
                const double lakeVol = flow.lakeVolumeM3[i] > 0.0
                    ? flow.lakeVolumeM3[i]
                    : std::max(0.0, planet.hydrology.freshwaterLevel[i] - double(planet.topography.elevation[i])) * grid.area[i];
                const double tauYr = lakeVol / flow.discharge[i];
                const double passFrac = 0.012 / (tauYr + 0.012);
                outgoing.felsic = passFrac * incoming.felsic;
                outgoing.basalt = passFrac * incoming.basalt;
                const double trapVol = isostasy::sedimentVolume(incoming.felsic - outgoing.felsic, incoming.basalt - outgoing.basalt);
                const double lakeCapVol = lakeVol;
                if (trapVol > lakeCapVol && trapVol > 0.0) {
                    const double keep = lakeCapVol / trapVol;
                    outgoing.felsic = incoming.felsic - (incoming.felsic - outgoing.felsic) * keep;
                    outgoing.basalt = incoming.basalt - (incoming.basalt - outgoing.basalt) * keep;
                }
            } else {
                // Mesh-independent hydraulic channel passage: bed area W_c(Q) * reach scales
                // linearly with river length so settling e-folding length is invariant across L4-L7.
                outgoing.felsic = passage.incoming * incoming.felsic + passage.local * entrained.felsic;
                outgoing.basalt = passage.incoming * incoming.basalt + passage.local * entrained.basalt;
                // Bound single-step alluvial aggradation on sloping reaches so overfilled valleys
                // bypass excess sediment downstream toward coastal plains and shelves instead of
                // building inverted sediment spires above their own feeder slopes.
                const double laidF = (incoming.felsic + entrained.felsic) - outgoing.felsic;
                const double laidB = (incoming.basalt + entrained.basalt) - outgoing.basalt;
                const double laidVol = isostasy::sedimentVolume(laidF, laidB);
                const double maxLayVol = grid.area[i] * std::max(1.0, 1.5 * drop);
                if (laidVol > maxLayVol && laidVol > 0.0) {
                    const double keep = maxLayVol / laidVol;
                    outgoing.felsic = (incoming.felsic + entrained.felsic) - laidF * keep;
                    outgoing.basalt = (incoming.basalt + entrained.basalt) - laidB * keep;
                }
            }
            if (ocean::marineLevelAt(planet, i) <= planet.topography.elevation[i] && ocean::marineLevelAt(planet, j) > planet.topography.elevation[j]
                && (outgoing.felsic + outgoing.basalt) > 0.0) {
                if (marineMouthLoad[j].felsic == 0.0 && marineMouthLoad[j].basalt == 0.0)
                    activeMouths.push_back(uint32_t(j));
                marineMouthQ[j] += flow.discharge[i];
                marineMouthLoad[j].felsic += outgoing.felsic;
                marineMouthLoad[j].basalt += outgoing.basalt;
            } else {
                load[j].felsic += outgoing.felsic;
                load[j].basalt += outgoing.basalt;
            }
        } else if (below >= 0 && iceFlux[i] > 0.0) {
            const size_t j = size_t(below);
            const int32_t edgeIdx = flow.downstreamEdge[i];
            const double reach = edgeIdx >= 0 ? grid.edges[size_t(edgeIdx)].distance : grid.meanSpacing;
            const bool submerged = std::max(planet.hydrology.freshwaterLevel[i], ocean::marineLevelAt(planet, i)) > double(planet.topography.elevation[i]);
            const double base = std::max({double(planet.topography.elevation[j]), planet.hydrology.freshwaterLevel[j], ocean::marineLevelAt(planet, j)});
            const double drop = submerged ? 0.0 : std::max(0.0, double(planet.topography.elevation[i]) - base);
            const double slope = drop / std::max(reach, 1.0);
            const double surfK = double(temperatureAt(i));
            const double localAccumMYr = !planet.climate.precipitation.empty()
                ? std::max(0.0, double(planet.climate.precipitation[i]) - snowSublimationMYr(surfK)) : 0.0;
            GlacialBasalState glac{};
            if (!submerged && drop > 0.0) {
                // Weertman (1957) / Robin (1955) / Paterson (1994) basal sliding & thermal regime
                // driving Hallet (1979) / Herman et al. (2015) / Koppes et al. (2015) abrasion E_g = K_g u_s^2.
                glac = evaluateGlacialBasalState(planet, i, iceFlux[i], slope, reach, surfK, localAccumMYr);
                entrained = entrainGlacialBed(planet, i, drop, glac.slideSpeedMYr, dtYears, transfers);
                releasedWater += entrained.water;
                ocean::placeSurfaceWater(planet, i, entrained.water);
                planet.ledger.eroded += entrained.volume;
            }
            // Accumulate glacial ice downslope until entering the warm ablation zone or standing water.
            if (temperatureAt(j) <= 273.15f
                && std::max(planet.hydrology.freshwaterLevel[j], ocean::marineLevelAt(planet, j)) <= double(planet.topography.elevation[j])) {
                iceFlux[j] += iceFlux[i];
            }
            // Subglacial debris advection vs basal meltout lodgement (Alley et al. 1997; Paterson 1994):
            // passage = exp(-reach * m_basal / (u_s * H_ice)).
            const double slidingFluxM2Yr = glac.slideSpeedMYr * glac.iceThicknessM;
            const double glacPass = (drop > 0.0 && slidingFluxM2Yr > 0.0)
                ? core::approx::exp(-std::min(50.0, std::max(reach, 1.0) * glac.basalMeltMYr / slidingFluxM2Yr))
                : 0.0;
            outgoing.felsic = glacPass * (incoming.felsic + entrained.felsic);
            outgoing.basalt = glacPass * (incoming.basalt + entrained.basalt);
            if (ocean::marineLevelAt(planet, i) <= planet.topography.elevation[i] && ocean::marineLevelAt(planet, j) > planet.topography.elevation[j]
                && (outgoing.felsic + outgoing.basalt) > 0.0) {
                if (marineMouthLoad[j].felsic == 0.0 && marineMouthLoad[j].basalt == 0.0)
                    activeMouths.push_back(uint32_t(j));
                marineMouthLoad[j].felsic += outgoing.felsic;
                marineMouthLoad[j].basalt += outgoing.basalt;
            } else {
                load[j].felsic += outgoing.felsic;
                load[j].basalt += outgoing.basalt;
            }
        }
        // Record remaining pre-existing cover before in-step deposition so the subsequent
        // hillslope pass never cannibalizes freshly deposited same-step fluvial sediment.
        preCover[i] = isostasy::sedimentVolume(planet, i);
        const double laidFelsic = (incoming.felsic + entrained.felsic) - outgoing.felsic;
        const double laidBasalt = (incoming.basalt + entrained.basalt) - outgoing.basalt;
        // If an endorheic land sink (below < 0, non-marine) receives more sediment in one step than
        // fits in a single basin floor cell, progressively fill {i} and its adjacent lower neighbors
        // to a common horizontal alluvial plain level H (never inverted and never uphill onto rims
        // above H), buffered in sinkRingSpill for strict visit-order invariance.
        const double laidVol = isostasy::sedimentVolume(laidFelsic, laidBasalt);
        const double sinkCapVol = 300.0 * grid.area[i];
        if (below < 0 && ocean::marineLevelAt(planet, i) <= planet.topography.elevation[i] && grid.degree[i] > 0
            && laidVol > sinkCapVol && laidVol > 0.0) {
            const uint8_t deg = grid.degree[i];
            struct PoolCell {
                double elev{};
                double area{};
                int8_t slot{}; // -1 = sink cell i, 0..deg-1 = neighbor index
            };
            std::array<PoolCell, 7> cells{};
            cells[0] = {double(planet.topography.elevation[i]), grid.area[i], -1};
            for (uint8_t k = 0; k < deg; ++k) {
                const size_t nb = size_t(grid.neighbors[i][k]);
                cells[size_t(k) + 1] = {double(planet.topography.elevation[nb]), grid.area[nb], int8_t(k)};
            }
            const size_t count = size_t(deg) + 1;
            std::sort(cells.begin(), cells.begin() + count, [](const PoolCell& a, const PoolCell& b) {
                return a.elev < b.elev || (a.elev == b.elev && a.slot < b.slot);
            });
            double level = cells[0].elev;
            double poolArea = cells[0].area;
            double remVol = laidVol;
            for (size_t idx = 1; idx < count; ++idx) {
                if (cells[idx].elev > level) {
                    const double need = poolArea * (cells[idx].elev - level);
                    if (remVol <= need) {
                        level += remVol / poolArea;
                        remVol = 0.0;
                        break;
                    }
                    remVol -= need;
                    level = cells[idx].elev;
                }
                poolArea += cells[idx].area;
            }
            if (remVol > 0.0) level += remVol / poolArea;

            std::array<double, 6> nbVol{};
            double spillVol = 0.0;
            for (uint8_t k = 0; k < deg; ++k) {
                const size_t nb = size_t(grid.neighbors[i][k]);
                const double roomM = level - double(planet.topography.elevation[nb]);
                if (roomM > 0.0) {
                    nbVol[k] = grid.area[nb] * roomM;
                    spillVol += nbVol[k];
                }
            }
            if (spillVol > 0.0) {
                const double spillShare = std::min(1.0, spillVol / laidVol);
                const double spillF = laidFelsic * spillShare, spillB = laidBasalt * spillShare;
                const double keepF = laidFelsic - spillF, keepB = laidBasalt - spillB;
                const double priorF = planet.crust.sediment[i], priorB = planet.crust.basaltSediment[i];
                planet.crust.sediment[i] = priorF + keepF;
                planet.crust.basaltSediment[i] = priorB + keepB;
                if (transfers) {
                    transfers->depositedM3[0] += planet.crust.sediment[i] - priorF;
                    transfers->depositedM3[1] += planet.crust.basaltSediment[i] - priorB;
                }
                int lastIdx = -1;
                for (uint8_t k = 0; k < deg; ++k)
                    if (nbVol[k] > 0.0) lastIdx = int(k);
                double remF = spillF, remB = spillB;
                for (uint8_t k = 0; k < deg; ++k) {
                    if (!(nbVol[k] > 0.0)) continue;
                    const size_t nb = size_t(grid.neighbors[i][k]);
                    const bool isLast = int(k) == lastIdx;
                    const double share = nbVol[k] / spillVol;
                    const double addF = std::max(0.0, isLast ? remF : spillF * share);
                    const double addB = std::max(0.0, isLast ? remB : spillB * share);
                    remF -= addF;
                    remB -= addB;
                    if (sinkRingSpill[nb].felsic == 0.0 && sinkRingSpill[nb].basalt == 0.0
                        && (addF > 0.0 || addB > 0.0))
                        dirtySpillCells.push_back(uint32_t(nb));
                    sinkRingSpill[nb].felsic += addF;
                    sinkRingSpill[nb].basalt += addB;
                }
                planet.ledger.deposited += laidVol;
            } else {
                const double priorFelsic = planet.crust.sediment[i], priorBasalt = planet.crust.basaltSediment[i];
                planet.crust.sediment[i] = priorFelsic + laidFelsic;
                planet.crust.basaltSediment[i] = priorBasalt + laidBasalt;
                if (transfers) {
                    transfers->depositedM3[0] += planet.crust.sediment[i] - priorFelsic;
                    transfers->depositedM3[1] += planet.crust.basaltSediment[i] - priorBasalt;
                }
                planet.ledger.deposited += laidVol;
            }
        } else {
            const double priorFelsic = planet.crust.sediment[i], priorBasalt = planet.crust.basaltSediment[i];
            planet.crust.sediment[i] = priorFelsic + laidFelsic;
            planet.crust.basaltSediment[i] = priorBasalt + laidBasalt;
            if (transfers) {
                transfers->depositedM3[0] += planet.crust.sediment[i] - priorFelsic;
                transfers->depositedM3[1] += planet.crust.basaltSediment[i] - priorBasalt;
            }
            planet.ledger.deposited += isostasy::sedimentVolume(laidFelsic, laidBasalt);
        }
    }
    for (uint32_t idx : dirtySpillCells) {
        const size_t i = size_t(idx);
        const auto sp = sinkRingSpill[i];
        sinkRingSpill[i] = {};
        if (sp.felsic <= 0.0 && sp.basalt <= 0.0) continue;
        const double pF = planet.crust.sediment[i], pB = planet.crust.basaltSediment[i];
        planet.crust.sediment[i] = pF + sp.felsic;
        planet.crust.basaltSediment[i] = pB + sp.basalt;
        if (!exchange.empty()) {
            exchange[i].depositedM3[0] += planet.crust.sediment[i] - pF;
            exchange[i].depositedM3[1] += planet.crust.basaltSediment[i] - pB;
        }
    }

    // River-fed hyperpycnal turbidity currents plunge and incise submarine canyons
    // when suspended sediment concentration overcomes the freshwater-to-seawater density
    // deficit (~26-27 kg/m³ at modern salinity; Mulder & Syvitski 1995; Mulder et al. 2003;
    // Parker et al. 1986; Meiburg & Kneller 2010; Harris & Whiteway 2011, credits/coasts.md).
    // Hypopycnal plumes settle passively on coastal deltas and shelves.
    constexpr double BottomDragCoeff = 0.004;             // Parker et al. (1986) C_D
    constexpr double MaxTurbidityRunoutM = 1'500'000.0;   // 1500 km submarine fan runout (Pirmez & Imran 2003)
    constexpr double ShieldsCritical = 0.045;             // Shields (1936) critical dimensionless bed shear
    constexpr double TurbiditeSiltDiameterM = 25.0e-6;    // Wentworth (1922) fine-medium silt (Pirmez & Imran 2003)
    const double kOmegaRock = unifiedStreamPowerEfficiency();
    const double seawaterDeficitKgM3 = std::max(1.0, 0.76 * std::max(0.0, planet.ocean.salinity));
    std::sort(activeMouths.begin(), activeMouths.end());
    for (uint32_t mouthIdx : activeMouths) {
        const size_t mouth = size_t(mouthIdx);
        const Load totalLoad = marineMouthLoad[mouth];
        const double carriedVol = totalLoad.felsic + totalLoad.basalt;
        if (carriedVol <= 0.0) continue;
        const double sedMassKg = totalLoad.felsic * petrology::FelsicDensity + totalLoad.basalt * petrology::BasaltDensity;
        const double sedDensity = sedMassKg / carriedVol;
        // Cap turbulent turbidity suspension concentration at Bagnold's ~9% volume auto-suspension
        // limit (~250 kg/m³; Bagnold 1962; Mulder & Alexander 2001; Parker et al. 1986, credits/coasts.md).
        constexpr double MaxTurbidityConcKgM3 = 250.0;
        const double meanConcKgM3 = (dtYears > 0.0 && marineMouthQ[mouth] > 0.0)
            ? (sedMassKg / dtYears) / marineMouthQ[mouth] : 0.0;
        const double buoyancyFactor = std::max(0.0, 1.0 - physics::LiquidEquivalentDensity / sedDensity);
        const double critConcKgM3 = buoyancyFactor > 0.0 ? (seawaterDeficitKgM3 / buoyancyFactor) : MaxTurbidityConcKgM3;
        // Log-normal daily suspended-sediment concentration distribution (Ferguson 1986 Table 1
        // s ≈ 0.75; Mulder & Syvitski 1995; Syvitski et al. 2000, credits/coasts.md):
        // for ln(C) ~ N(mu, sigma^2) with mean C_bar = exp(mu + sigma^2/2), the time fraction
        // exceeding C_crit is P(C >= C_crit) = 0.5 erfc((ln(C_crit/C_bar) + sigma^2/2)/(sqrt(2) sigma)),
        // the hyperpycnal sediment-mass fraction is 0.5 erfc((ln(C_crit/C_bar) - sigma^2/2)/(sqrt(2) sigma)),
        // and the conditional flood concentration is E[C | C >= C_crit] = C_bar * f_hyper / P.
        // Hypersaline brines where C_crit >= C_max cannot auto-suspend and remain 100% hypopycnal.
        constexpr double DailyConcLogSigma = 0.75; // Ferguson (1986) Table 1
        constexpr double HalfSigmaSq = 0.5 * DailyConcLogSigma * DailyConcLogSigma;
        const double invSqrt2Sigma = 1.0 / (std::numbers::sqrt2 * DailyConcLogSigma);
        double hyperTimeDuty = 0.0;
        double hyperShare = 0.0;
        double excessDensity = 0.0;
        if (meanConcKgM3 > 0.0 && buoyancyFactor > 0.0 && critConcKgM3 < MaxTurbidityConcKgM3) {
            const double logRatio = core::exact::log(critConcKgM3 / meanConcKgM3);
            hyperTimeDuty = 0.5 * core::exact::erfc((logRatio + HalfSigmaSq) * invSqrt2Sigma);
            hyperShare = std::clamp(0.5 * core::exact::erfc((logRatio - HalfSigmaSq) * invSqrt2Sigma), 0.0, 1.0);
            if (hyperShare > 0.0) {
                const double condConc = hyperTimeDuty > 0.0
                    ? meanConcKgM3 * (hyperShare / hyperTimeDuty) : MaxTurbidityConcKgM3;
                const double floodConcKgM3 = std::clamp(condConc, critConcKgM3, MaxTurbidityConcKgM3);
                excessDensity = std::max(0.0, floodConcKgM3 * buoyancyFactor - seawaterDeficitKgM3);
            }
        }
        Load carried{totalLoad.felsic * hyperShare, totalLoad.basalt * hyperShare};
        Load hypo{totalLoad.felsic - carried.felsic, totalLoad.basalt - carried.basalt};
        // Run hyperpycnal turbidity currents BEFORE hypopycnal delta placement and scale canyon
        // incision duration by the flood-exceedance time duty (dtYears * hyperTimeDuty) so
        // flood-only currents never cannibalize freshly deposited hypopycnal shelf mud at the
        // river mouth while preserving mesh-independent slope incision for permanent canyons.
        if (carried.felsic + carried.basalt > 0.0 && excessDensity > 0.0) {
            const double qS = std::max(1.0, marineMouthQ[mouth] / astronomy::JulianYear);
            const double reducedG = physics::Gravity * (excessDensity / physics::SeawaterDensity);
            // Critical densimetric Froude plunge depth Fr_d = U / sqrt(g' H) = 1 with river mouth
            // width W_c = 4 sqrt(Q_s) (Akiyama & Stefan 1984; Parker et al. 1986; Meiburg & Kneller 2010):
            // Q_s = W_c * H * sqrt(g' H) => H = (Q_s / (W_c sqrt(g')))^(2/3).
            const double mouthWidthM = std::max(1.0, FluvialChannelWidthCoeff * std::sqrt(qS));
            const double plungeArg = qS / (mouthWidthM * std::sqrt(reducedG));
            const double currentDepthM = core::approx::cbrt(plungeArg * plungeArg);
            const double wSettleMs = fergusonChurchSettlingMs(TurbiditeSiltDiameterM, sedDensity, physics::SeawaterDensity);
            const double tauCritPa = ShieldsCritical * std::max(0.0, sedDensity - physics::SeawaterDensity) * physics::Gravity * TurbiditeSiltDiameterM;
            const double hyperDtYears = dtYears * hyperTimeDuty;
            double runoutM = 0.0;
            size_t cur = mouth;
            for (int guard = 0; guard < 64; ++guard) {
                const double curElev = planet.topography.elevation[cur];
                const double curSea = ocean::marineLevelAt(planet, cur);
                int32_t steepest = -1;
                double bestSlope = 0.0;
                double bestDrop = 0.0;
                double bestReach = 0.0;
                if (curSea > curElev) {
                    const uint8_t deg = grid.degree[cur];
                    for (uint8_t k = 0; k < deg; ++k) {
                        const int32_t nb = grid.neighbors[cur][k];
                        if (ocean::marineLevelAt(planet, size_t(nb)) <= planet.topography.elevation[size_t(nb)]) continue;
                        const double drop = curElev - double(planet.topography.elevation[size_t(nb)]);
                        if (drop <= 0.0) continue;
                        const double reach = grid.edges[size_t(grid.cellEdges[cur][k])].distance;
                        const double slope = drop / std::max(reach, 1.0);
                        if (slope > bestSlope || (slope == bestSlope && (steepest < 0 || nb < steepest))) {
                            bestSlope = slope;
                            bestDrop = drop;
                            bestReach = reach;
                            steepest = nb;
                        }
                    }
                }
                if (steepest < 0 || runoutM >= MaxTurbidityRunoutM || guard == 63) {
                    const double priorF = planet.crust.sediment[cur], priorB = planet.crust.basaltSediment[cur];
                    planet.crust.sediment[cur] = priorF + carried.felsic;
                    planet.crust.basaltSediment[cur] = priorB + carried.basalt;
                    if (!exchange.empty()) {
                        exchange[cur].depositedM3[0] += planet.crust.sediment[cur] - priorF;
                        exchange[cur].depositedM3[1] += planet.crust.basaltSediment[cur] - priorB;
                    }
                    planet.ledger.deposited += isostasy::sedimentVolume(carried.felsic, carried.basalt);
                    break;
                }
                // Parker et al. (1986) equilibrium turbidity current velocity U = sqrt(g' H S / C_D),
                // shear velocity u_* = sqrt(C_D) U = sqrt(g' H S), and Bagnold (1962) / Parker et al.
                // (1986) Eq. 12 auto-suspension criterion U S / w_s > 1 alongside Shields (1936)
                // critical shear stress tau_b > tau_c (credits/coasts.md).
                const double speedMs = std::sqrt(reducedG * currentDepthM * bestSlope / BottomDragCoeff);
                const double tauBedPa = physics::SeawaterDensity * reducedG * currentDepthM * bestSlope;
                const bool autoSuspended = (wSettleMs > 0.0) && (speedMs * bestSlope > wSettleMs);
                if (autoSuspended && tauBedPa > tauCritPa && hyperDtYears > 0.0
                    && (planet.crust.magmaShare.empty() || planet.crust.magmaShare[cur] < float(mantle::CriticalMeltFraction))) {
                    const double area = grid.area[cur];
                    const double excessPowerWm2 = (tauBedPa - tauCritPa) * speedMs;
                    const double rockRateMYr = kOmegaRock * excessPowerWm2;
                    const double mudRateMYr = MarineMudOverRockErodibility * rockRateMYr;
                    const double wantedMud = area * bestDrop
                        * -core::approx::expm1(-mudRateMYr * hyperDtYears / std::max(bestDrop, 1.0));
                    if (wantedMud > 0.0) {
                        const double priorRes = planet.crust.alteredCrust.empty() ? 0.0 : planet.crust.alteredCrust[cur].residue;
                        const auto priorStocks = std::array{planet.crust.felsic[cur], planet.crust.basalt[cur] + priorRes,
                                                            planet.crust.sediment[cur], planet.crust.basaltSediment[cur]};
                        const auto coverCut = isostasy::cutCover(planet, cur, wantedMud);
                        const double remFrac = std::clamp((wantedMud - coverCut.volume) / wantedMud, 0.0, 1.0);
                        const double remDrop = std::max(0.0, bestDrop - coverCut.volume / area);
                        const double wantedRock = remDrop > 0.0
                            ? area * remDrop * -core::approx::expm1(-rockRateMYr * (remFrac * hyperDtYears) / remDrop)
                            : 0.0;
                        const auto rockCut = wantedRock > 0.0 ? isostasy::cutBedrock(planet, cur, wantedRock) : isostasy::SurfaceCut{};
                        if (!exchange.empty()) {
                            const double afterRes = planet.crust.alteredCrust.empty() ? 0.0 : planet.crust.alteredCrust[cur].residue;
                            const auto afterStocks = std::array{planet.crust.felsic[cur], planet.crust.basalt[cur] + afterRes,
                                                                planet.crust.sediment[cur], planet.crust.basaltSediment[cur]};
                            for (size_t part = 0; part < 4; ++part)
                                exchange[cur].removedM3[part] += priorStocks[part] - afterStocks[part];
                        }
                        carried.felsic += coverCut.felsic + rockCut.felsic;
                        carried.basalt += coverCut.basalt + rockCut.basalt;
                        releasedWater += rockCut.water;
                        ocean::placeSurfaceWater(planet, cur, rockCut.water);
                        planet.ledger.eroded += coverCut.volume + rockCut.volume;
                    }
                }
                // Advective Rouse settling length L_s = U * H / w_s using Ferguson & Church (2004)
                // fine-medium silt fall velocity (Meiburg & Kneller 2010; credits/coasts.md).
                const double settleLengthM = wSettleMs > 0.0 ? std::max(1.0, speedMs * currentDepthM / wSettleMs) : MaxTurbidityRunoutM;
                const double settleShare = -core::approx::expm1(-std::max(bestReach, 1.0) / settleLengthM);
                const double depF = carried.felsic * settleShare;
                const double depB = carried.basalt * settleShare;
                carried.felsic -= depF;
                carried.basalt -= depB;
                const double priorF = planet.crust.sediment[cur], priorB = planet.crust.basaltSediment[cur];
                planet.crust.sediment[cur] = priorF + depF;
                planet.crust.basaltSediment[cur] = priorB + depB;
                if (!exchange.empty()) {
                    exchange[cur].depositedM3[0] += planet.crust.sediment[cur] - priorF;
                    exchange[cur].depositedM3[1] += planet.crust.basaltSediment[cur] - priorB;
                }
                planet.ledger.deposited += isostasy::sedimentVolume(depF, depB);
                runoutM += bestReach;
                cur = size_t(steepest);
            }
        }
        if (hypo.felsic + hypo.basalt > 0.0) {
            // Hypopycnal plume: buoyant river water settles at the mouth up to true submarine
            // accommodation space (<= depthM, never building above sea level) and progrades
            // seaward up to a physical MaxDeltaProgradeM distance independent of cell spacing.
            constexpr double MaxDeltaProgradeM = 1'200'000.0;
            size_t cur = mouth;
            double progradeM = 0.0;
            for (int guard = 0; guard < 32 && (hypo.felsic + hypo.basalt) > 0.0; ++guard) {
                const double depthM = std::max(0.0, ocean::marineLevelAt(planet, cur) - double(planet.topography.elevation[cur]));
                const double bulkVol = isostasy::sedimentVolume(hypo.felsic, hypo.basalt);
                int32_t nextSea = -1;
                double nextDist = grid.meanSpacing;
                double deepestElev = double(planet.topography.elevation[cur]);
                const uint8_t deg = grid.degree[cur];
                for (uint8_t k = 0; k < deg; ++k) {
                    const int32_t nb = grid.neighbors[cur][k];
                    if (ocean::marineLevelAt(planet, size_t(nb)) <= planet.topography.elevation[size_t(nb)]) continue;
                    const double nbElev = double(planet.topography.elevation[size_t(nb)]);
                    if (nbElev < deepestElev || (nbElev == deepestElev && (nextSea < 0 || nb < nextSea))) {
                        deepestElev = nbElev;
                        nextSea = nb;
                        nextDist = grid.edges[size_t(grid.cellEdges[cur][k])].distance;
                    }
                }
                const bool canPrograde = nextSea >= 0 && (progradeM + nextDist) <= MaxDeltaProgradeM && guard < 31;
                const double roomVol = canPrograde ? (grid.area[cur] * depthM) : bulkVol;
                const double share = bulkVol > 0.0 ? std::min(1.0, roomVol / bulkVol) : 1.0;
                const double depF = hypo.felsic * share;
                const double depB = hypo.basalt * share;
                const double priorF = planet.crust.sediment[cur], priorB = planet.crust.basaltSediment[cur];
                planet.crust.sediment[cur] = priorF + depF;
                planet.crust.basaltSediment[cur] = priorB + depB;
                if (!exchange.empty()) {
                    exchange[cur].depositedM3[0] += planet.crust.sediment[cur] - priorF;
                    exchange[cur].depositedM3[1] += planet.crust.basaltSediment[cur] - priorB;
                }
                planet.ledger.deposited += isostasy::sedimentVolume(depF, depB);
                hypo.felsic -= depF;
                hypo.basalt -= depB;
                if (!canPrograde) break;
                progradeM += nextDist;
                cur = size_t(nextSea);
            }
        }
    }
    } // end if (!flow.order.empty())
    // Mass-conserving nonlinear hillslope creep & regional threshold bedrock landsliding
    // (Culling 1960; Fernandes & Dietrich 1997; Schmidt & Montgomery 1995 Eq. 1; Roering et al.
    // 1999 Eq. 5; Montgomery & Brandon 2002 §2 & Eq. 5; Avouac & Burov 1996 Table 1,
    // credits/landscape.md). Soil creep (K_soil = 0.01 m²/yr) diffuses loose cover at any slope,
    // while bare bedrock fails via threshold landsliding (K_ls = 2500 m²/yr) only where relief
    // exceeds the Culmann critical cohesive rock-slope height H_c = (4 c / (rho g)) tan(pi/4 + phi/2)
    // (rock-mass cohesion c = 1 MPa, internal friction mu = 0.60 => phi ≈ 31°).
    {
        constexpr double SoilCreepDiffusivityM2Yr = 0.01;          // Fernandes & Dietrich (1997) Table 1
        constexpr double RegionalLandslideDiffusivityM2Yr = 2'500.0; // Avouac & Burov (1996) Table 1 mid-range (500-5000 m²/yr)
        constexpr double HillslopeCriticalSlope = 0.60;            // Montgomery & Brandon (2002) tan(31°)
        constexpr double LocalReliefWindowM = 10'000.0;            // Montgomery & Brandon (2002) 10 km relief window
        constexpr double RockMassCohesionPa = 1.0e6;               // Schmidt & Montgomery (1995) Table 1
        constexpr double ByerleeMu = 0.60;                         // Byerlee (1978) tan(phi) = 0.60
        const double secPlusTanPhi = std::sqrt(1.0 + ByerleeMu * ByerleeMu) + ByerleeMu; // tan(pi/4 + phi/2)
        constexpr double SupercriticalDenomFloor = SoilCreepDiffusivityM2Yr / RegionalLandslideDiffusivityM2Yr;
        auto& hillDep = ws.hillDep;
        hillDep.assign(n, Load{});
        const bool hasCellEdges = grid.cellEdges.size() == n;
        const bool hasMagma = planet.crust.magmaShare.size() == n;
        const bool hasAltered = !planet.crust.alteredCrust.empty();
        const bool hasFreshwater = planet.hydrology.freshwaterLevel.size() == n;
        for (size_t i = 0; i < n; ++i) {
            if (hasMagma && planet.crust.magmaShare[i] >= float(mantle::CriticalMeltFraction)) continue;
            const double elevI = double(planet.topography.elevation[i]);
            const double freshI = hasFreshwater ? planet.hydrology.freshwaterLevel[i] : ocean::DryWaterLevel;
            if (std::max(freshI, ocean::marineLevelAt(planet, i)) > elevI) continue;
            const double availCheck = planet.crust.felsic[i] + planet.crust.basalt[i] + preCover[i]
                + (hasAltered ? planet.crust.alteredCrust[i].residue : 0.0);
            if (!(availCheck > 0.0)) continue;
            const uint8_t deg = grid.degree[i];
            if (deg == 0) continue;
            const double rockDensity = planet.crust.felsic[i] > 0.0 ? petrology::FelsicDensity : petrology::BasaltDensity;
            const double fIso = std::max(0.05, 1.0 - rockDensity / petrology::AsthenosphereDensity);
            const double culmannHeightM = (4.0 * RockMassCohesionPa / (rockDensity * physics::Gravity)) * secPlusTanPhi;
            const double areaI = grid.area[i];
            std::array<double, 6> edgeRate{};
            double sumRate = 0.0, sumRockRate = 0.0, sumLambda = 0.0, maxDrop = 0.0, maxExDrop = 0.0;
            int lastIdx = -1;
            for (uint8_t k = 0; k < deg; ++k) {
                const size_t nb = size_t(grid.neighbors[i][k]);
                const double freshNb = hasFreshwater ? planet.hydrology.freshwaterLevel[nb] : ocean::DryWaterLevel;
                const double baseNb = std::max({double(planet.topography.elevation[nb]), freshNb, ocean::marineLevelAt(planet, nb)});
                const double drop = elevI - baseNb;
                if (drop <= 0.0) continue;
                const int32_t eIdx = hasCellEdges ? grid.cellEdges[i][k] : -1;
                const double reach = (eIdx >= 0 && grid.edges[size_t(eIdx)].distance > 0.0)
                    ? grid.edges[size_t(eIdx)].distance : grid.meanSpacing;
                if (!(reach > 0.0)) continue;
                const double width = (eIdx >= 0 && grid.edges[size_t(eIdx)].length > 0.0)
                    ? grid.edges[size_t(eIdx)].length : (areaI / reach);
                if (!(width > 0.0)) continue;
                const double slope = drop / reach;
                const double exDrop = std::max(0.0, drop - culmannHeightM);
                double dRock = 0.0;
                if (exDrop > 0.0) {
                    const double localSlope = exDrop / std::min(reach, LocalReliefWindowM);
                    const double ratio = localSlope / HillslopeCriticalSlope;
                    const double r2 = ratio * ratio;
                    const double denom = std::max(SupercriticalDenomFloor, 1.0 - r2);
                    dRock = RegionalLandslideDiffusivityM2Yr * (r2 / denom);
                }
                const double dCover = preCover[i] > 0.0 ? SoilCreepDiffusivityM2Yr : 0.0;
                const double coverFlux = width * dCover * slope;
                const double rockFlux = width * dRock * (exDrop / reach);
                const double rate = coverFlux + rockFlux;
                if (!(rate > 0.0)) continue;
                edgeRate[k] = rate;
                sumRate += rate;
                sumRockRate += rockFlux;
                sumLambda += fIso * width * (dCover + dRock) * (1.0 / reach) * (1.0 / areaI + 1.0 / grid.area[nb]);
                maxDrop = std::max(maxDrop, drop);
                maxExDrop = std::max(maxExDrop, exDrop);
                lastIdx = int(k);
            }
            if (!(sumRate > 0.0) || lastIdx < 0) continue;
            const double lambdaDt = sumLambda * dtYears;
            const double damp = lambdaDt > 1.0e-9 ? (-core::approx::expm1(-lambdaDt)) / lambdaDt : 1.0;
            const double eqCap = areaI * std::min(0.45 * std::max(maxExDrop, preCover[i] > 0.0 ? maxDrop : 0.0) / fIso,
                                                  1.5 * maxDrop);
            const double cutRequest = std::min(sumRate * dtYears * damp, eqCap);
            if (!(cutRequest > 0.0)) continue;
            const double rockShareMax = sumRockRate / sumRate;
            const double maxRockRequest = cutRequest * rockShareMax;

            const auto stocks = [&] {
                const double res = hasAltered ? planet.crust.alteredCrust[i].residue : 0.0;
                return std::array{planet.crust.felsic[i], planet.crust.basalt[i] + res,
                                  planet.crust.sediment[i], planet.crust.basaltSediment[i]};
            };
            const auto prior = !exchange.empty() ? stocks() : std::array<double, 4>{};
            const auto coverCut = preCover[i] > 0.0
                ? isostasy::cutCover(planet, i, std::min(cutRequest, preCover[i])) : isostasy::SurfaceCut{};
            const double rockWanted = std::min(maxRockRequest, std::max(0.0, cutRequest - coverCut.volume));
            const auto rockCut = rockWanted > 0.0 ? isostasy::cutBedrock(planet, i, rockWanted) : isostasy::SurfaceCut{};
            if (!exchange.empty()) {
                const auto after = stocks();
                for (size_t part = 0; part < 4; ++part)
                    exchange[i].removedM3[part] += prior[part] - after[part];
            }
            const double cutF = coverCut.felsic + rockCut.felsic;
            const double cutB = coverCut.basalt + rockCut.basalt;
            const double cutVol = coverCut.volume + rockCut.volume;
            if (!(cutVol > 0.0)) continue;
            releasedWater += rockCut.water;
            ocean::placeSurfaceWater(planet, i, rockCut.water);
            planet.ledger.eroded += cutVol;

            double remF = cutF, remB = cutB;
            for (uint8_t k = 0; k < deg; ++k) {
                if (!(edgeRate[k] > 0.0)) continue;
                const size_t nb = size_t(grid.neighbors[i][k]);
                const bool isLast = int(k) == lastIdx;
                const double share = edgeRate[k] / sumRate;
                const double addF = std::max(0.0, isLast ? remF : std::min(remF, cutF * share));
                const double addB = std::max(0.0, isLast ? remB : std::min(remB, cutB * share));
                remF -= addF;
                remB -= addB;
                hillDep[nb].felsic += addF;
                hillDep[nb].basalt += addB;
            }
        }
        for (size_t i = 0; i < n; ++i) {
            if (hillDep[i].felsic <= 0.0 && hillDep[i].basalt <= 0.0) continue;
            const double pF = planet.crust.sediment[i], pB = planet.crust.basaltSediment[i];
            planet.crust.sediment[i] = pF + hillDep[i].felsic;
            planet.crust.basaltSediment[i] = pB + hillDep[i].basalt;
            if (!exchange.empty()) {
                exchange[i].depositedM3[0] += planet.crust.sediment[i] - pF;
                exchange[i].depositedM3[1] += planet.crust.basaltSediment[i] - pB;
            }
            planet.ledger.deposited += isostasy::sedimentVolume(hillDep[i].felsic, hillDep[i].basalt);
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
    const double e1 = core::exact::expm1(-settling);
    return {1.0 + e1, -e1 / settling};
}

} // namespace derivean::sim
