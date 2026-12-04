#include "coast/fn/CoastErosion.hpp"

#include "coast/constant/CoastWaves.hpp"
#include "coast/fn/CoastInternal.hpp"
#include "core/fn/Approx.hpp"
#include "core/service/Workers.hpp"
#include "grid/type/IcoGrid.hpp"
#include "tectonics/fn/CrustCut.hpp"
#include "material/constant/Materials.hpp"
#include "ocean/constant/SeaLevel.hpp"
#include "ocean/fn/Marine.hpp"
#include "ocean/fn/Ocean.hpp"
#include "tectonics/fn/CrustWater.hpp"
#include "tectonics/fn/GeologicalMemory.hpp"
#include "tectonics/type/CrustState.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <numbers>
#include <stdexcept>
#include <vector>

namespace derivean::coast {
namespace {

double cliffThreshold(std::span<const float> damage, size_t cell, material::Material rock) {
    const double strength = material::definitionOf(rock).compressiveStrength;
    const double dmg = damage.empty() ? 0.0 : damage[cell];
    // Same wave force, quarrying fit and joint weakening as the coastal
    // landscape model. See Sunamura (1977) in docs/credits/coasts.md.
    return std::max(double(LeastWithstand), Withstand * strength * (1.0 - (1.0 - CrushedStrength) * dmg));
}

void addRetreat(Retreat& retreat, int face, const WindWaves& waves, double fetch, double critical,
                double breaking, double exposedLength, double cliffHeight) {
    const double attack = waveSurplus(waves, fetch, critical, breaking);
    const double sweep = exposedLength * Quarry * attack / (critical * critical);
    const double volumeRate = sweep * cliffHeight;
    retreat.faceVolumeRate[face] = volumeRate;
    retreat.volumeRate += volumeRate;
    retreat.areaRate += sweep;
}

double exposedVolume(const Retreat& retreat, double solidArea) {
    return retreat.areaRate > 0.0 ? solidArea * (retreat.volumeRate / retreat.areaRate) : 0.0;
}

double volumeAfter(const Retreat& retreat, double area, double exposed, double years, double shelterFactor = 1.0) {
    if (retreat.areaRate <= 0.0 || years <= 0.0 || exposed <= 0.0) return 0.0;
    // The active shore retreats into the remaining fraction of a coarse cell.
    return exposed * -core::approx::expm1(-(years * retreat.areaRate * shelterFactor) / area);
}

} // namespace

void erodeCoasts(const CoastErosionInput& input, double dtYears, core::Workers* workers,
                 std::span<tectonics::SurfaceExchange> exchange,
                 std::span<tectonics::CellFabric> fabric) {
    auto& ocean = input.ocean;
    if (dtYears <= 0.0 || ocean.surfaceWater <= 0.0) return;
    const auto& grid = input.grid;
    const size_t n = size_t(grid.cells);
    if (!exchange.empty() && exchange.size() != n)
        throw std::invalid_argument("coastal exchanges must have one entry per cell");
    if (!fabric.empty() && fabric.size() != n)
        throw std::invalid_argument("coastal fabric span must have one entry per cell");
    auto& crust = input.crust;
    if (crust.basaltSediment.empty()) crust.basaltSediment.assign(n, 0.0);
    const auto pass = [&](const auto& work) {
        if (workers && grid.cells >= 1024) workers->parallelFor(grid.cells, work, 256);
        else work(0, grid.cells);
    };
    const auto& freshLevel = input.freshwater.level;
    const bool hasLakes = freshLevel.size() == n;
    struct CoastWorkspace {
        std::vector<MarineSurface> sea;
        std::vector<WindWaves> waves;
        std::vector<ShoreCuts> cuts;
    };
    static thread_local CoastWorkspace tlsWs;
    auto& sea = tlsWs.sea;
    sea.resize(n);
    const bool hasTemp = input.temperature.size() == n;
    pass([&](int begin, int end) {
        for (int i = begin; i < end; ++i) {
            sea[i] = MarineSurface{};
            const double head = ocean::marineLevelAt(ocean, input.elevation, size_t(i));
            if (head == ocean::DryWaterLevel || (hasLakes && freshLevel[i] >= head)) continue;
            const double z = grid.centre[i].z;
            const double cosLat = std::sqrt(std::max(0.0, 1.0 - z * z));
            const double temperature = hasTemp
                ? double(input.temperature[i])
                : ocean::oceanTemperatureForInsolation(cosLat, input.surfaceKelvin);
            sea[i] = {head, 1.0 - ocean::oceanIceCover(ocean.salinity, temperature)};
        }
    });
    auto& waves = tlsWs.waves;
    waves.resize(n);
    const auto& segments = cachedFetchSegments(grid);
    pass([&](int begin, int end) {
        for (int i = begin; i < end; ++i) {
            waves[i] = WindWaves{};
            if (sea[i].open <= 0.0) continue;
            bool coastal = false;
            for (int k = 0; k < grid.degree[i]; ++k) {
                const int j = grid.neighbors[i][k];
                coastal |= sea[j].head == ocean::DryWaterLevel && input.elevation[j] > sea[i].head;
            }
            if (!coastal) continue;
            const geometry::Vec3 wind = ocean::prevailingWind(grid.centre[i], input.omega);
            const double speedSquared = dot(wind, wind);
            if (speedSquared <= 1.0e-10) continue;
            const geometry::Vec3 heading = wind * (1.0 / std::sqrt(speedSquared));
            waves[i] = {heading, speedSquared * (4.0 / std::numbers::pi), 0.0};
            bool anyOnshore = false;
            for (int k = 0; k < grid.degree[i]; ++k) {
                const int j = grid.neighbors[i][k];
                if (sea[j].head != ocean::DryWaterLevel || input.elevation[j] <= sea[i].head) continue;
                const auto& edge = grid.edges[grid.cellEdges[i][k]];
                const geometry::Vec3 normal = edge.left == i ? edge.normal : -edge.normal;
                if (dot(heading, normal) > 0.0) { anyOnshore = true; break; }
            }
            if (anyOnshore) waves[i].fetch = traceFetch(grid, sea, segments, i, waves[i]);
        }
    });
    auto& cuts = tlsWs.cuts;
    cuts.resize(n);
    pass([&](int begin, int end) {
        for (int i = begin; i < end; ++i) {
            cuts[i] = ShoreCuts{};
            const double bed = input.elevation[i];
            if (sea[i].head != ocean::DryWaterLevel || (hasLakes && freshLevel[i] > bed)) continue;
            const double solid = 1.0 - double(crust.magmaShare[i]);
            if (solid <= 0.0) continue;
            const double area = grid.area[i];
            const double lavaM = crust.magmaticCrust.empty() ? 0.0 : crust.magmaticCrust[i].lava.volume / area;
            const double cover = tectonics::sedimentVolume(crust, size_t(i));
            const double granVol = crust.alteredCrust.empty() ? 0.0 : tectonics::granuliteVolume(crust.alteredCrust[i].granulite);
            const double residue = crust.alteredCrust.empty() ? 0.0 : tectonics::residueVolume(crust.alteredCrust[i].residue);
            const material::Material rock = crust.felsic[i] > 0.0 ? material::Material::Granite
                                : (crust.basalt[i] + granVol) > 0.0 ? material::Material::Basalt
                                : material::Material::Eclogite;
            const double availableRock = rock == material::Material::Granite ? crust.felsic[i]
                                       : rock == material::Material::Basalt ? (crust.basalt[i] + granVol) : residue;
            if (cover <= 0.0 && availableRock <= 0.0) continue;
            const double critical = cliffThreshold(input.damage, size_t(i), rock);
            auto& cut = cuts[i];
            const auto applyFaceWaves = [&](int k, const WindWaves& w, double fetch, double depth, double exposedLen, double cliff) {
                if (cover > 0.0) addRetreat(cut.cover, k, w, fetch, LeastWithstand, Breaker * depth, exposedLen, cliff);
                if (availableRock > 0.0) addRetreat(cut.bedrock, k, w, fetch, critical, Breaker * depth, exposedLen, cliff);
            };
            double maxOffshoreDepth = 0.0;
            for (int k = 0; k < grid.degree[i]; ++k) {
                const int j = grid.neighbors[i][k];
                const double head = sea[j].head;
                if (head == ocean::DryWaterLevel || sea[j].open <= 0.0 || bed <= head) continue;
                const double depth = head - input.elevation[j], relief = bed - head;
                const double cliff = relief - lavaM;
                if (cliff <= 0.0 || depth <= 0.0) continue;
                const auto& edge = grid.edges[grid.cellEdges[i][k]];
                const geometry::Vec3 normal = edge.left == j ? edge.normal : -edge.normal;
                const double onshore = waves[j].windScaleSquared > 0.0 ? dot(waves[j].heading, normal) : 0.0;
                if (onshore > 0.0) {
                    maxOffshoreDepth = std::max(maxOffshoreDepth, depth);
                    const double fetch = waves[j].fetch + edge.distance * depth / (depth + relief) * sea[j].open;
                    applyFaceWaves(k, waves[j], fetch, depth, edge.length * onshore * sea[j].open, cliff);
                } else {
                    // Leeward open-ocean coasts still experience swell radiated from distant
                    // mid-latitude/trade storm tracks (Young 1999; Holthuijsen 2007).
                    const double windSpeed = std::sqrt(waves[j].windScaleSquared * (std::numbers::pi * 0.25));
                    const double swellSpeed = std::max(double(StormCalm), 0.40 * windSpeed);
                    const double swellScaleSq = swellSpeed * swellSpeed * (4.0 / std::numbers::pi);
                    const double swellFetch = traceSwellFetch(grid, sea, segments, j, normal, swellScaleSq);
                    if (swellFetch > 0.0) {
                        maxOffshoreDepth = std::max(maxOffshoreDepth, depth);
                        const WindWaves swell{normal, swellScaleSq, swellFetch};
                        applyFaceWaves(k, swell, swellFetch, depth, edge.length * sea[j].open, cliff);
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
        const double res = crust.alteredCrust.empty()
            ? 0.0 : crust.alteredCrust[cell].residue + crust.alteredCrust[cell].granulite;
        return std::array{crust.felsic[cell], crust.basalt[cell] + res,
                          crust.sediment[cell], crust.basaltSediment[cell]};
    };
    double releasedWater = 0.0;
    for (int i = 0; i < grid.cells; ++i) {
        const size_t idx = size_t(i);
        for (const Retreat* result : {&cuts[i].cover, &cuts[i].bedrock}) {
            if (result->volume <= 0.0) continue;
            const auto prior = !exchange.empty() ? cellStocks(idx) : std::array<double, 4>{};
            const auto cut = tectonics::cutSurface(crust, grid.area, idx, result->volume);
            if (!exchange.empty()) {
                const auto after = cellStocks(idx);
                for (size_t part = 0; part < prior.size(); ++part)
                    exchange[idx].removedM3[part] += prior[part] - after[part];
            }
            double shoreLenM = 0.0;
            for (int k = 0; k < grid.degree[i]; ++k) {
                const double fraction = result->faceVolumeRate[k] / result->volumeRate;
                if (fraction <= 0.0) continue;
                shoreLenM += grid.edges[size_t(grid.cellEdges[i][k])].length;
                const size_t j = size_t(grid.neighbors[i][k]);
                const double priorF = crust.sediment[j], priorB = crust.basaltSediment[j];
                crust.sediment[j] += fraction * cut.felsic;
                crust.basaltSediment[j] += fraction * cut.basalt;
                if (!exchange.empty()) {
                    exchange[j].depositedM3[0] += crust.sediment[j] - priorF;
                    exchange[j].depositedM3[1] += crust.basaltSediment[j] - priorB;
                }
                ocean::placeSurfaceWater(ocean, input.freshwater.cellM3, input.freshwater.volume, j, fraction * cut.water);
            }
            if (!fabric.empty() && cut.volume > 0.0) {
                const double cutAreaM2 = result->volumeRate > 0.0 ? cut.volume * (result->areaRate / result->volumeRate) : 0.0;
                if (shoreLenM > 0.0) fabric[idx].coastalRetreatM += float(cutAreaM2 / shoreLenM);
                if (grid.area[idx] > 0.0) {
                    const double cutM = cut.volume / grid.area[idx];
                    fabric[idx].cumulativeExhumationM += float(cutM);
                    tectonics::erodeStratigraphicColumn(fabric[idx], cutM);
                }
            }
            releasedWater += cut.water;
            input.eroded += cut.volume;
            input.deposited += tectonics::sedimentVolume(cut.felsic, cut.basalt);
        }
    }
    tectonics::releaseBoundWaterToSurface(crust.alteredCrust, input.boundWater, ocean.surfaceWater, releasedWater);
}

} // namespace derivean::coast
