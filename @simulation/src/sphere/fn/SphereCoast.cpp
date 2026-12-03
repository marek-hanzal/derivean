// Geological wave growth, retreat and conservative deposition at marine faces (375 lines).
#include "sphere/fn/SphereCoast.hpp"

#include "ocean/constant/CoastWaves.hpp"
#include "core/fn/Approx.hpp"
#include "core/fn/ApproxErf.hpp"
#include "core/fn/Exact.hpp"
#include "core/service/Workers.hpp"
#include "geometry/constant/Sphere.hpp"
#include "material/constant/Materials.hpp"
#include "grid/fn/IcoGrid.hpp"
#include "sphere/fn/SphereCrustWater.hpp"
#include "sphere/fn/SphereMarine.hpp"
#include "sphere/fn/SphereOcean.hpp"
#include "sphere/fn/SphereSurface.hpp"

#include "ocean/constant/SeaLevel.hpp"
#include <algorithm>
#include <array>
#include <cmath>
#include <mutex>
#include <numbers>
#include <stdexcept>
#include <vector>

namespace derivean::sim {
namespace {

struct MarineSurface {
    double head{ocean::DryWaterLevel};
    double open{};
};

struct WindWaves {
    geometry::Vec3 heading;
    double windScaleSquared{};
    double fetch{};
};

struct FetchSegment {
    double length;
    double sine;
    double cosine;
};

struct Retreat {
    std::array<double, 6> faceVolumeRate{}; // m³/yr of above-water cliff swept by each face
    double volumeRate{};
    double areaRate{};
    double volume{};
};

struct ShoreCuts {
    Retreat cover;
    Retreat bedrock;
};

const std::vector<FetchSegment>& cachedFetchSegments(const grid::IcoGrid& grid) {
    static std::array<std::once_flag, 8> flags;
    static std::array<std::vector<FetchSegment>, 8> table;
    const size_t lvl = size_t(std::clamp(grid.level, 0, 7));
    std::call_once(flags[lvl], [&] {
        const double halfCircle = std::numbers::pi * geometry::PlanetRadius;
        // Nyquist sampling of the Voronoi grid (Δs = 0.5 h; Shannon 1949) resolves every
        // discrete island and strait represented on the mesh without arbitrary fixed cutoffs.
        const double step = 0.5 * grid.meanSpacing;
        auto& segments = table[lvl];
        segments.reserve(size_t(halfCircle / step) + 1);
        for (double distance = 0.0; distance < halfCircle;) {
            const double length = std::min(step, halfCircle - distance);
            double sine, cosine;
            core::exact::sincos((distance + 0.5 * length) / geometry::PlanetRadius, sine, cosine);
            segments.push_back({length, sine, cosine});
            distance += length;
        }
    });
    return table[lvl];
}

double traceFetch(const grid::IcoGrid& grid, const std::vector<MarineSurface>& sea,
                  const std::vector<FetchSegment>& segments, int cell, const WindWaves& waves) {
    const geometry::Vec3 start = grid.centre[cell];
    const double head = sea[cell].head;
    // Here even the fully developed sea is reached for wind speeds below the
    // upper exp(-12) tail. Longer fetch cannot change their wave height.
    const double reach = 12.0 * waves.windScaleSquared * ocean::FullSea * ocean::FullSea / ocean::FetchGrowth;
    double fetch = 0.0;
    int32_t hint = cell;
    for (const auto& segment : segments) {
        hint = grid::locateCellUnit(grid, start * segment.cosine - waves.heading * segment.sine, hint);
        if (sea[hint].head != head || sea[hint].open <= 0.0) break;
        fetch += sea[hint].open * segment.length;
        if (fetch >= reach) break;
    }
    return std::min(fetch, reach);
}

// Distant-basin ocean swell fetch traced away from a leeward shore face (Young 1999;
// Holthuijsen 2007). Requires open ocean beyond the Pierson & Moskowitz (1964) / JONSWAP
// (Hasselmann et al. 1973) fully developed wind-sea fetch F_PM = U² FullSea² / FetchGrowth
// and beyond the immediate coastal cell so enclosed bays do not generate synthetic swell.
double traceSwellFetch(const grid::IcoGrid& grid, const std::vector<MarineSurface>& sea,
                       const std::vector<FetchSegment>& segments, int offshoreCell,
                       const geometry::Vec3& onshoreNormal, double windScaleSquared) {
    const geometry::Vec3 start = grid.centre[offshoreCell];
    const double head = sea[offshoreCell].head;
    const double fullSeaFetch = windScaleSquared * ocean::FullSea * ocean::FullSea / ocean::FetchGrowth;
    const double reach = 12.0 * fullSeaFetch;
    double traveled = 0.0;
    double fetch = 0.0;
    int32_t hint = offshoreCell;
    for (const auto& segment : segments) {
        traveled += segment.length;
        hint = grid::locateCell(grid, start * segment.cosine - onshoreNormal * segment.sine, hint);
        if (sea[hint].head != head || sea[hint].open <= 0.0) break;
        if (traveled >= fullSeaFetch && hint != offshoreCell) {
            fetch += sea[hint].open * segment.length;
            if (fetch >= reach) break;
        }
    }
    return std::min(fetch, reach);
}

// Integrate E[max(H-Hc,0)] as the integral of P(H>h) between the rock
// threshold and the breaking height. For a Rayleigh U, U²/scale² is exponential.
// The deep-water fetch fit gives H <= sqrt(k F) U and H <= FullSea U².
// References: docs/credits/coasts.md, wave growth and wind speed frequencies.
double waveSurplus(const WindWaves& waves, double fetch, double critical, double breaking) {
    if (fetch <= 0.0 || breaking <= critical) return 0.0;
    const double growth = ocean::FetchGrowth * fetch;
    const double fullyDeveloped = ocean::FullSea * waves.windScaleSquared;
    const double transition = growth / ocean::FullSea;
    const double slowEnd = std::min(transition, breaking);
    double surplus = 0.0;
    if (slowEnd > critical)
        surplus = fullyDeveloped * core::approx::exp(-critical / fullyDeveloped) *
                  -core::approx::expm1((critical - slowEnd) / fullyDeveloped);
    const double fastBegin = std::max(transition, critical);
    if (breaking > fastBegin) {
        const double scale = std::sqrt(growth * waves.windScaleSquared);
        surplus += (std::sqrt(std::numbers::pi) * 0.5) * scale *
                   std::max(0.0, core::approx::erfc(fastBegin / scale) - core::approx::erfc(breaking / scale));
    }
    return surplus;
}

double cliffThreshold(const planet::Planet& planet, size_t cell, material::Material rock) {
    const double strength = material::definitionOf(rock).compressiveStrength;
    const double damage = planet.tectonics.damage.empty() ? 0.0 : planet.tectonics.damage[cell];
    // Same wave force, quarrying fit and joint weakening as the coastal
    // landscape model. See Sunamura (1977) in docs/credits/coasts.md.
    return std::max(double(ocean::LeastWithstand), ocean::Withstand * strength * (1.0 - (1.0 - ocean::CrushedStrength) * damage));
}

void addRetreat(Retreat& retreat, int face, const WindWaves& waves, double fetch, double critical,
                double breaking, double exposedLength, double cliffHeight) {
    const double attack = waveSurplus(waves, fetch, critical, breaking);
    const double sweep = exposedLength * ocean::Quarry * attack / (critical * critical);
    const double volumeRate = sweep * cliffHeight;
    retreat.faceVolumeRate[face] = volumeRate;
    retreat.volumeRate += volumeRate;
    retreat.areaRate += sweep;
}

double exposedVolume(const Retreat& retreat, double solidArea) {
    if (retreat.areaRate <= 0.0) return 0.0;
    return solidArea * (retreat.volumeRate / retreat.areaRate);
}

// Integrate dH/dx = -BedFriction * H^2 / h^2 (Waves.hpp) across an equilibrium rocky
// wave-cut shore platform (W_p ≈ 350 m, depth h_p ≈ 2 * SeaSwing; Trenhaile 2000;
// Sunamura 1992, credits/coasts.md). Strictly semigroup-invariant across dt subdivision.
double platformShelterFactor(double offshoreDepth) {
    constexpr double EquilibriumPlatformWidthM = 350.0;
    const double depth = std::clamp(std::min(offshoreDepth, 2.0 * double(ocean::SeaSwing)), 0.5, 4.0);
    const double breaking = double(ocean::Breaker) * depth;
    const double heightRatio = 1.0 / (1.0 + double(ocean::BedFriction) * EquilibriumPlatformWidthM * breaking / (depth * depth));
    return heightRatio * heightRatio;
}

double volumeAfter(const Retreat& retreat, double area, double exposed, double years,
                   double shelterFactor = 1.0) {
    if (retreat.areaRate <= 0.0 || years <= 0.0 || exposed <= 0.0) return 0.0;
    const double effectiveAreaCut = years * retreat.areaRate * shelterFactor;
    // The active shore retreats into the remaining fraction of a coarse cell.
    return exposed * -core::approx::expm1(-effectiveAreaCut / area);
}

} // namespace

void erodeSphereCoasts(planet::Planet& planet, double dtYears, core::Workers* workers,
                       std::span<hydrology::RiverExchange> exchange) {
    if (dtYears <= 0.0 || planet.ocean.surfaceWater <= 0.0) return;
    const auto& grid = *planet.grid;
    const size_t n = size_t(grid.cells);
    if (!exchange.empty() && exchange.size() != n)
        throw std::invalid_argument("coastal exchanges must have one entry per cell");
    if (planet.crust.basaltSediment.empty()) planet.crust.basaltSediment.assign(n, 0.0);
    const auto pass = [&](const auto& work) {
        if (workers && grid.cells >= 1024) workers->parallelFor(grid.cells, work, 256);
        else work(0, grid.cells);
    };
    const bool hasLakes = planet.hydrology.freshwaterLevel.size() == n;
    struct CoastWorkspace {
        std::vector<MarineSurface> sea;
        std::vector<WindWaves> waves;
        std::vector<ShoreCuts> cuts;
    };
    static thread_local CoastWorkspace tlsWs;
    CoastWorkspace& ws = tlsWs;
    ws.sea.resize(n);
    auto& sea = ws.sea;
    const bool hasTemp = planet.climate.temperature.size() == n;
    pass([&](int begin, int end) {
        for (int i = begin; i < end; ++i) {
            sea[i] = MarineSurface{};
            const double head = marineLevelAt(planet, size_t(i));
            if (head == ocean::DryWaterLevel || (hasLakes && planet.hydrology.freshwaterLevel[i] >= head)) continue;
            const double z = grid.centre[i].z;
            const double cosLat = std::sqrt(std::max(0.0, 1.0 - z * z));
            const double temperature = hasTemp
                ? double(planet.climate.temperature[i])
                : oceanTemperatureForInsolation(cosLat, planet.climate.surfaceKelvin);
            sea[i] = {head, 1.0 - oceanIceCover(planet.ocean.salinity, temperature)};
        }
    });
    ws.waves.resize(n);
    auto& waves = ws.waves;
    // All great-circle rays use the same angular distances, regardless of heading.
    const auto& segments = cachedFetchSegments(grid);
    pass([&](int begin, int end) {
        for (int i = begin; i < end; ++i) {
            waves[i] = WindWaves{};
            if (sea[i].open <= 0.0) continue;
            bool coastal = false;
            for (int k = 0; k < grid.degree[i]; ++k) {
                const int j = grid.neighbors[i][k];
                coastal |= sea[j].head == ocean::DryWaterLevel && planet.topography.elevation[j] > sea[i].head;
            }
            if (!coastal) continue;
            const geometry::Vec3 wind = prevailingSphereWind(grid.centre[i], planet.mantle.omega);
            const double speedSquared = dot(wind, wind);
            if (speedSquared <= 1.0e-10) continue;
            const geometry::Vec3 heading = wind * (1.0 / std::sqrt(speedSquared));
            waves[i] = {heading, speedSquared * (4.0 / std::numbers::pi), 0.0};
            // Only ray-march windward fetch if at least one adjacent land face is onshore;
            // leeward-only coasts use traceSwellFetch and never read waves[i].fetch.
            bool anyOnshore = false;
            for (int k = 0; k < grid.degree[i]; ++k) {
                const int j = grid.neighbors[i][k];
                if (sea[j].head != ocean::DryWaterLevel || planet.topography.elevation[j] <= sea[i].head) continue;
                const auto& edge = grid.edges[grid.cellEdges[i][k]];
                const geometry::Vec3 normal = edge.left == i ? edge.normal : -edge.normal;
                if (dot(heading, normal) > 0.0) {
                    anyOnshore = true;
                    break;
                }
            }
            if (anyOnshore) waves[i].fetch = traceFetch(grid, sea, segments, i, waves[i]);
        }
    });
    ws.cuts.resize(n);
    auto& cuts = ws.cuts;
    pass([&](int begin, int end) {
        for (int i = begin; i < end; ++i) {
            cuts[i] = ShoreCuts{};
            const double bed = planet.topography.elevation[i];
            if (sea[i].head != ocean::DryWaterLevel || (hasLakes && planet.hydrology.freshwaterLevel[i] > bed)) continue;
            const double solid = 1.0 - double(planet.crust.magmaShare[i]);
            if (solid <= 0.0) continue;
            const double area = grid.area[i];
            const double lavaM = planet.crust.magmaticCrust.empty() ? 0.0 : planet.crust.magmaticCrust[i].lava.volume / area;
            const double cover = sedimentVolume(planet, size_t(i));
            const double residue = planet.crust.alteredCrust.empty() ? 0.0 : residueVolume(planet.crust.alteredCrust[i].residue);
            const material::Material rock = planet.crust.felsic[i] > 0.0 ? material::Material::Granite
                                : planet.crust.basalt[i] > 0.0 ? material::Material::Basalt
                                : material::Material::Eclogite;
            const double availableRock = rock == material::Material::Granite ? planet.crust.felsic[i]
                                       : rock == material::Material::Basalt ? planet.crust.basalt[i] : residue;
            if (cover <= 0.0 && availableRock <= 0.0) continue;
            const double critical = cliffThreshold(planet, size_t(i), rock);
            auto& cut = cuts[i];
            double maxOffshoreDepth = 0.0;
            for (int k = 0; k < grid.degree[i]; ++k) {
                const int j = grid.neighbors[i][k];
                const double head = sea[j].head;
                if (head == ocean::DryWaterLevel || sea[j].open <= 0.0 || bed <= head) continue;
                const double depth = head - planet.topography.elevation[j], relief = bed - head;
                const double cliff = relief - lavaM;
                if (cliff <= 0.0 || depth <= 0.0) continue;
                const auto& edge = grid.edges[grid.cellEdges[i][k]];
                const geometry::Vec3 normal = edge.left == j ? edge.normal : -edge.normal;
                const double onshore = waves[j].windScaleSquared > 0.0 ? dot(waves[j].heading, normal) : 0.0;
                if (onshore > 0.0) {
                    maxOffshoreDepth = std::max(maxOffshoreDepth, depth);
                    // Linear crossing of the two cell elevations locates the
                    // waterline between the offshore and dry column centres.
                    const double fetch = waves[j].fetch + edge.distance * depth / (depth + relief) * sea[j].open;
                    const double exposedLength = edge.length * onshore * sea[j].open;
                    if (cover > 0.0)
                        addRetreat(cut.cover, k, waves[j], fetch, ocean::LeastWithstand, ocean::Breaker * depth, exposedLength, cliff);
                    if (availableRock > 0.0)
                        addRetreat(cut.bedrock, k, waves[j], fetch, critical, ocean::Breaker * depth, exposedLength, cliff);
                } else {
                    // Leeward open-ocean coasts still experience swell radiated from distant
                    // mid-latitude/trade storm tracks (Young 1999; Holthuijsen 2007).
                    const double windSpeed = std::sqrt(waves[j].windScaleSquared * (std::numbers::pi * 0.25));
                    const double swellSpeed = std::max(double(ocean::StormCalm), 0.40 * windSpeed);
                    const double swellScaleSq = swellSpeed * swellSpeed * (4.0 / std::numbers::pi);
                    const double swellFetch = traceSwellFetch(grid, sea, segments, j, normal, swellScaleSq);
                    if (swellFetch > 0.0) {
                        maxOffshoreDepth = std::max(maxOffshoreDepth, depth);
                        const WindWaves swell{normal, swellScaleSq, swellFetch};
                        const double exposedLength = edge.length * sea[j].open;
                        if (cover > 0.0)
                            addRetreat(cut.cover, k, swell, swellFetch, ocean::LeastWithstand, ocean::Breaker * depth, exposedLength, cliff);
                        if (availableRock > 0.0)
                            addRetreat(cut.bedrock, k, swell, swellFetch, critical, ocean::Breaker * depth, exposedLength, cliff);
                    }
                }
            }
            double remainingYears = dtYears;
            if (cover > 0.0) {
                const double exposed = exposedVolume(cut.cover, area * solid);
                cut.cover.volume = std::min(cover, volumeAfter(cut.cover, area, exposed, dtYears));
                if (cut.cover.volume < cover || exposed <= cover) continue;
                remainingYears += core::approx::log1p(-cover / exposed) * area / cut.cover.areaRate;
            }
            const double exposed = std::max(0.0, exposedVolume(cut.bedrock, area * solid) - cut.cover.volume);
            const double shelter = maxOffshoreDepth > 0.0 ? platformShelterFactor(maxOffshoreDepth) : 1.0;
            cut.bedrock.volume = std::min(availableRock, volumeAfter(cut.bedrock, area, exposed, std::max(0.0, remainingYears), shelter));
        }
    });

    // A fixed order commits the independent face requests. Receivers were
    // marine at the start and are never donors during this interval.
    const auto cellStocks = [&](size_t cell) {
        const double res = planet.crust.alteredCrust.empty() ? 0.0 : planet.crust.alteredCrust[cell].residue;
        return std::array{planet.crust.felsic[cell], planet.crust.basalt[cell] + res,
                          planet.crust.sediment[cell], planet.crust.basaltSediment[cell]};
    };
    double releasedWater = 0.0;
    for (int i = 0; i < grid.cells; ++i) {
        const size_t idx = size_t(i);
        for (const Retreat* result : {&cuts[i].cover, &cuts[i].bedrock}) {
            if (result->volume <= 0.0) continue;
            const auto prior = !exchange.empty() ? cellStocks(idx) : std::array<double, 4>{};
            const auto cut = cutSphereSurface(planet, idx, result->volume);
            if (!exchange.empty()) {
                const auto after = cellStocks(idx);
                for (size_t part = 0; part < prior.size(); ++part)
                    exchange[idx].removedM3[part] += prior[part] - after[part];
            }
            for (int k = 0; k < grid.degree[i]; ++k) {
                const double fraction = result->faceVolumeRate[k] / result->volumeRate;
                if (fraction <= 0.0) continue;
                const size_t j = size_t(grid.neighbors[i][k]);
                const double priorF = planet.crust.sediment[j];
                const double priorB = planet.crust.basaltSediment[j];
                planet.crust.sediment[j] += fraction * cut.felsic;
                planet.crust.basaltSediment[j] += fraction * cut.basalt;
                if (!exchange.empty()) {
                    exchange[j].depositedM3[0] += planet.crust.sediment[j] - priorF;
                    exchange[j].depositedM3[1] += planet.crust.basaltSediment[j] - priorB;
                }
                placeSphereSurfaceWater(planet, j, fraction * cut.water);
            }
            releasedWater += cut.water;
            planet.ledger.eroded += cut.volume;
            planet.ledger.deposited += sedimentVolume(cut.felsic, cut.basalt);
        }
    }
    releaseBoundWater(planet, releasedWater, CrustWaterDestination::Surface);
}

} // namespace derivean::sim
