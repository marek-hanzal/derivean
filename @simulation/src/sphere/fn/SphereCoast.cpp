// Geological wave growth, retreat and conservative deposition at marine faces (283 lines).
#include "sphere/fn/SphereCoast.hpp"

#include "coast/constant/Waves.hpp"
#include "core/fn/Exact.hpp"
#include "core/service/Workers.hpp"
#include "geometry/constant/Sphere.hpp"
#include "material/constant/Materials.hpp"
#include "sphere/fn/IcoGrid.hpp"
#include "sphere/fn/SphereCrustWater.hpp"
#include "sphere/fn/SphereMarine.hpp"
#include "sphere/fn/SphereOcean.hpp"
#include "sphere/fn/SphereSurface.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <mutex>
#include <numbers>
#include <vector>

namespace derivean::sim {
namespace {

struct MarineSurface {
    double head{DryWaterLevel};
    double open{};
};

struct WindWaves {
    Vec3 heading;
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
    double exposedLength{};
    double volume{};
};

struct ShoreCuts {
    Retreat cover;
    Retreat bedrock;
};

const std::vector<FetchSegment>& cachedFetchSegments(const IcoGrid& grid) {
    static std::array<std::once_flag, 8> flags;
    static std::array<std::vector<FetchSegment>, 8> table;
    const size_t lvl = size_t(std::clamp(grid.level, 0, 7));
    std::call_once(flags[lvl], [&] {
        const double halfCircle = std::numbers::pi * PlanetRadius;
        const double step = 0.5 * grid.meanSpacing;
        auto& segments = table[lvl];
        segments.reserve(size_t(halfCircle / step) + 1);
        for (double distance = 0.0; distance < halfCircle;) {
            const double length = std::min(step, halfCircle - distance);
            double sine, cosine;
            exact::sincos((distance + 0.5 * length) / PlanetRadius, sine, cosine);
            segments.push_back({length, sine, cosine});
            distance += length;
        }
    });
    return table[lvl];
}

double traceFetch(const IcoGrid& grid, const std::vector<MarineSurface>& sea,
                  const std::vector<FetchSegment>& segments, int cell, const WindWaves& waves) {
    const Vec3 start = grid.centre[cell];
    const double head = sea[cell].head;
    // Here even the fully developed sea is reached for wind speeds below the
    // upper exp(-12) tail. Longer fetch cannot change their wave height.
    const double reach = 12.0 * waves.windScaleSquared * FullSea * FullSea / FetchGrowth;
    double fetch = 0.0;
    int32_t hint = cell;
    for (const auto& segment : segments) {
        hint = locateCell(grid, start * segment.cosine - waves.heading * segment.sine, hint);
        if (sea[hint].head != head || sea[hint].open <= 0.0) break;
        fetch += sea[hint].open * segment.length;
        if (fetch >= reach) break;
    }
    return std::min(fetch, reach);
}

// Integrate E[max(H-Hc,0)] as the integral of P(H>h) between the rock
// threshold and the breaking height. For a Rayleigh U, U²/scale² is exponential.
// The deep-water fetch fit gives H <= sqrt(k F) U and H <= FullSea U².
// References: docs/credits/coasts.md, wave growth and wind speed frequencies.
double waveSurplus(const WindWaves& waves, double fetch, double critical, double breaking) {
    if (fetch <= 0.0 || breaking <= critical) return 0.0;
    const double growth = FetchGrowth * fetch;
    const double fullyDeveloped = FullSea * waves.windScaleSquared;
    const double transition = growth / FullSea;
    const double slowEnd = std::min(transition, breaking);
    double surplus = 0.0;
    if (slowEnd > critical)
        surplus = fullyDeveloped * exact::exp(-critical / fullyDeveloped) *
                  -exact::expm1((critical - slowEnd) / fullyDeveloped);
    const double fastBegin = std::max(transition, critical);
    if (breaking > fastBegin) {
        const double scale = std::sqrt(growth * waves.windScaleSquared);
        surplus += (std::sqrt(std::numbers::pi) * 0.5) * scale *
                   (exact::erfc(fastBegin / scale) - exact::erfc(breaking / scale));
    }
    return surplus;
}

double cliffThreshold(const SpherePlanet& planet, size_t cell, Material rock) {
    const double strength = definitionOf(rock).compressiveStrength;
    const double damage = planet.tectonics.damage.empty() ? 0.0 : planet.tectonics.damage[cell];
    // Same wave force, quarrying fit and joint weakening as the coastal
    // landscape model. See Sunamura (1977) in docs/credits/coasts.md.
    return std::max(double(LeastWithstand), Withstand * strength * (1.0 - (1.0 - CrushedStrength) * damage));
}

void addRetreat(Retreat& retreat, int face, const WindWaves& waves, double fetch, double critical,
                double breaking, double exposedLength, double cliffHeight) {
    const double attack = waveSurplus(waves, fetch, critical, breaking);
    const double sweep = exposedLength * Quarry * attack / (critical * critical);
    const double volumeRate = sweep * cliffHeight;
    retreat.faceVolumeRate[face] = volumeRate;
    retreat.volumeRate += volumeRate;
    retreat.areaRate += sweep;
    retreat.exposedLength += exposedLength;
}

double exposedVolume(const Retreat& retreat, double solidArea) {
    if (retreat.areaRate <= 0.0) return 0.0;
    return solidArea * (retreat.volumeRate / retreat.areaRate);
}

double volumeAfter(const Retreat& retreat, double area, double exposed, double years, bool platformSheltered = false) {
    if (retreat.areaRate <= 0.0 || years <= 0.0 || exposed <= 0.0) return 0.0;
    double effectiveAreaCut = years * retreat.areaRate;
    if (platformSheltered && retreat.exposedLength > 0.0) {
        // As a rocky cliff retreats, its shallow wave-cut shore platform dissipates incoming
        // storm energy by bed friction (Sunamura 1992; Trenhaile 2000, credits/coasts.md).
        // Integrating dw/dt = v0 / (1 + w / w0) yields w(t) = w0 * (sqrt(1 + 2 v0 t / w0) - 1),
        // matching Sunamura linear retreat at short times while preventing whole-continent planing.
        constexpr double PlatformScaleM = 500.0;
        const double linearRetreatM = effectiveAreaCut / retreat.exposedLength;
        const double shelteredRetreatM = PlatformScaleM * (std::sqrt(1.0 + 2.0 * linearRetreatM / PlatformScaleM) - 1.0);
        effectiveAreaCut = shelteredRetreatM * retreat.exposedLength;
    }
    // The active shore retreats into the remaining fraction of a coarse cell.
    return exposed * -exact::expm1(-effectiveAreaCut / area);
}

} // namespace

void erodeSphereCoasts(SpherePlanet& planet, double dtYears, Workers* workers) {
    if (dtYears <= 0.0 || planet.surfaceWater <= 0.0) return;
    const auto& grid = *planet.grid;
    const size_t n = size_t(grid.cells);
    if (planet.basaltSediment.empty()) planet.basaltSediment.assign(n, 0.0);
    const auto pass = [&](const auto& work) {
        if (workers && grid.cells >= 4096) workers->parallelFor(grid.cells, work, 1024);
        else work(0, grid.cells);
    };
    const bool hasLakes = planet.freshwaterLevel.size() == n;
    struct CoastWorkspace {
        std::vector<MarineSurface> sea;
        std::vector<WindWaves> waves;
        std::vector<ShoreCuts> cuts;
    };
    static thread_local CoastWorkspace tlsWs;
    CoastWorkspace& ws = tlsWs;
    ws.sea.assign(n, MarineSurface{});
    auto& sea = ws.sea;
    pass([&](int begin, int end) {
        for (int i = begin; i < end; ++i) {
            const double head = marineLevelAt(planet, size_t(i));
            if (head == DryWaterLevel || (hasLakes && planet.freshwaterLevel[i] >= head)) continue;
            const double z = grid.centre[i].z;
            const double cosLat = std::sqrt(std::max(0.0, 1.0 - z * z));
            const double temperature = oceanTemperatureForInsolation(cosLat, planet.surfaceKelvin);
            sea[i] = {head, 1.0 - oceanIceCover(planet.salinity, temperature)};
        }
    });
    ws.waves.assign(n, WindWaves{});
    auto& waves = ws.waves;
    // All great-circle rays use the same angular distances, regardless of heading.
    const auto& segments = cachedFetchSegments(grid);
    pass([&](int begin, int end) {
        for (int i = begin; i < end; ++i) {
            if (sea[i].open <= 0.0) continue;
            bool coastal = false;
            for (int k = 0; k < grid.degree[i]; ++k) {
                const int j = grid.neighbors[i][k];
                coastal |= sea[j].head == DryWaterLevel && planet.elevation[j] > sea[i].head;
            }
            if (!coastal) continue;
            const Vec3 wind = prevailingSphereWind(grid.centre[i], planet.mantle.omega);
            const double speedSquared = dot(wind, wind);
            if (speedSquared <= 1.0e-10) continue;
            waves[i] = {wind * (1.0 / std::sqrt(speedSquared)), speedSquared * (4.0 / std::numbers::pi), 0.0};
            waves[i].fetch = traceFetch(grid, sea, segments, i, waves[i]);
        }
    });
    ws.cuts.assign(n, ShoreCuts{});
    auto& cuts = ws.cuts;
    pass([&](int begin, int end) {
        for (int i = begin; i < end; ++i) {
            const double bed = planet.elevation[i];
            if (sea[i].head != DryWaterLevel || (hasLakes && planet.freshwaterLevel[i] > bed)) continue;
            const double solid = 1.0 - double(planet.magmaShare[i]);
            if (solid <= 0.0) continue;
            const double area = grid.area[i];
            const double lavaM = planet.magmaticCrust.empty() ? 0.0 : planet.magmaticCrust[i].lava.volume / area;
            const double cover = sedimentVolume(planet, size_t(i));
            const double residue = planet.alteredCrust.empty() ? 0.0 : residueVolume(planet.alteredCrust[i].residue);
            const Material rock = planet.felsic[i] > 0.0 ? Material::Granite
                                : planet.basalt[i] > 0.0 ? Material::Basalt
                                : Material::Eclogite;
            const double availableRock = rock == Material::Granite ? planet.felsic[i]
                                       : rock == Material::Basalt ? planet.basalt[i] : residue;
            if (cover <= 0.0 && availableRock <= 0.0) continue;
            const double critical = cliffThreshold(planet, size_t(i), rock);
            auto& cut = cuts[i];
            for (int k = 0; k < grid.degree[i]; ++k) {
                const int j = grid.neighbors[i][k];
                const double head = sea[j].head;
                if (waves[j].windScaleSquared == 0.0 || bed <= head) continue;
                const auto& edge = grid.edges[grid.cellEdges[i][k]];
                const Vec3 normal = edge.left == j ? edge.normal : -edge.normal;
                const double onshore = dot(waves[j].heading, normal);
                if (onshore <= 0.0) continue;
                const double depth = head - planet.elevation[j], relief = bed - head;
                const double cliff = relief - lavaM;
                if (cliff <= 0.0) continue;
                // Linear crossing of the two cell elevations locates the
                // waterline between the offshore and dry column centres.
                const double fetch = waves[j].fetch + edge.distance * depth / (depth + relief) * sea[j].open;
                const double exposedLength = edge.length * onshore * sea[j].open;
                if (cover > 0.0)
                    addRetreat(cut.cover, k, waves[j], fetch, LeastWithstand, Breaker * depth, exposedLength, cliff);
                if (availableRock > 0.0)
                    addRetreat(cut.bedrock, k, waves[j], fetch, critical, Breaker * depth, exposedLength, cliff);
            }
            double remainingYears = dtYears;
            if (cover > 0.0) {
                const double exposed = exposedVolume(cut.cover, area * solid);
                cut.cover.volume = std::min(cover, volumeAfter(cut.cover, area, exposed, dtYears));
                if (cut.cover.volume < cover || exposed <= cover) continue;
                remainingYears += exact::log1p(-cover / exposed) * area / cut.cover.areaRate;
            }
            const double exposed = std::max(0.0, exposedVolume(cut.bedrock, area * solid) - cut.cover.volume);
            cut.bedrock.volume = std::min(availableRock, volumeAfter(cut.bedrock, area, exposed, std::max(0.0, remainingYears), true));
        }
    });

    // A fixed order commits the independent face requests. Receivers were
    // marine at the start and are never donors during this interval.
    double releasedWater = 0.0;
    for (int i = 0; i < grid.cells; ++i) {
        for (const Retreat* result : {&cuts[i].cover, &cuts[i].bedrock}) {
            if (result->volume <= 0.0) continue;
            const auto cut = cutSphereSurface(planet, size_t(i), result->volume);
            for (int k = 0; k < grid.degree[i]; ++k) {
                const double fraction = result->faceVolumeRate[k] / result->volumeRate;
                if (fraction <= 0.0) continue;
                const int j = grid.neighbors[i][k];
                planet.sediment[j] += fraction * cut.felsic;
                planet.basaltSediment[j] += fraction * cut.basalt;
                placeSphereSurfaceWater(planet, size_t(j), fraction * cut.water);
            }
            releasedWater += cut.water;
            planet.ledger.eroded += result->volume;
            planet.ledger.deposited += sedimentVolume(cut.felsic, cut.basalt);
        }
    }
    releaseBoundWater(planet, releasedWater, CrustWaterDestination::Surface);
}

} // namespace derivean::sim
