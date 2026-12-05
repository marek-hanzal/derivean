#include "carbon/fn/CarbonWeathering.hpp"
#include "carbon/fn/WeatheringInternal.hpp"

#include "core/fn/Approx.hpp"
#include "core/service/Workers.hpp"
#include "hydrology/fn/Evaporation.hpp"
#include "hydrology/fn/Rivers.hpp"
#include "ocean/constant/SeaLevel.hpp"
#include "ocean/fn/Marine.hpp"
#include "ocean/fn/Ocean.hpp"
#include "petrology/fn/CrustHydration.hpp"
#include "physics/constant/Codata.hpp"
#include "tectonics/fn/CrustCut.hpp"
#include "tectonics/fn/LidCooling.hpp"

#include <algorithm>
#include <cmath>
#include <numeric>
#include <vector>

namespace derivean::carbon {
namespace {

constexpr double LandReactionDepth = 20.0; // m, Rempe & Dietrich (2018)
constexpr double ReferenceRunoff = 37'288.0e9 / WeatheringReferenceLandArea; // m/yr, Dai & Trenberth (2002)
// Krissansen-Totton et al. (2018), Tables S1-S2, credits/planet.md.
constexpr double ReferenceSurfaceK = 288.0;
constexpr double AbioticLandShare = 0.30;
constexpr double BasaltActivationOverR = 80'000.0 / physics::MolarGasConstant;
constexpr double ReferenceDeepK = 275.5;
constexpr double PoreWarmingK = 9.0;
constexpr double ReferencePoreK = ReferenceDeepK + PoreWarmingK;
constexpr double MixedDepth = ocean::OceanMixedLayerDepthM;
constexpr double BackgroundExhumationMYr = 3.0e-5; // West (2012); Foley (2015) Table 1
constexpr double OrogenicExhumationMYr = 3.0e-4;   // West (2012); Foley (2015) Table 1
constexpr double OrogenicMacroSlope = 0.01;        // Montgomery & Brandon (2002)

struct LandWeatheringSupply {
    double supplyRate{};
    double caConc{};
};

LandWeatheringSupply landSupplyRateMolM2Yr(double lid, double felsicM, double basaltM,
                                           double felsicSedimentM, double basaltSedimentM, double coverM,
                                           double slope, double runoff, double area,
                                           const tectonics::SurfaceExchange* ex, double exchangeDtYears) {
    const double access = std::min(lid, LandReactionDepth);
    if (access <= 0.0) return {};
    const double sedimentShare = coverM > 0.0 ? std::min(1.0, access / coverM) : 0.0;
    const double rockDepth = std::max(0.0, access - coverM);
    const double felsicReach = std::min(rockDepth, felsicM);
    const double basaltReach = std::min(rockDepth - felsicReach, basaltM);
    const double totalCaInZone = FelsicCaMolM3 * (felsicReach + sedimentShare * felsicSedimentM)
                               + MaficCaMolM3 * (basaltReach + sedimentShare * basaltSedimentM);
    const double meanCaMolM3 = totalCaInZone / access;
    if (ex && exchangeDtYears > 0.0 && area > 0.0) {
        const double bedCa = FelsicCaMolM3 * ex->removedM3[0] + MaficCaMolM3 * ex->removedM3[1];
        const double netDepF = std::max(0.0, ex->depositedM3[0] - ex->removedM3[2]);
        const double netDepB = std::max(0.0, ex->depositedM3[1] - ex->removedM3[3]);
        const double depCa = FelsicCaMolM3 * netDepF + MaficCaMolM3 * netDepB;
        return {meanCaMolM3 * BackgroundExhumationMYr + (bedCa + depCa) / (area * exchangeDtYears), meanCaMolM3};
    }
    const double slopeFactor = std::min(1.0, slope / OrogenicMacroSlope);
    const double runoffFactor = std::sqrt(std::max(0.0, runoff) / ReferenceRunoff);
    return {meanCaMolM3 * (BackgroundExhumationMYr + OrogenicExhumationMYr * slopeFactor * runoffFactor), meanCaMolM3};
}

void assignInitialMarineStocks(const CarbonView& view, CarbonWeatheringCache& cache) {
    const double totalCap = cache.marineReactiveCapacityMol;
    if (cache.marineCells.empty() || totalCap <= 0.0) {
        cache.initialReactiveSeafloorCaMol = 0.0;
        return;
    }
    double targetTotal = std::clamp(view.carbon.reactiveSeafloorCaMol, 0.0, totalCap);
    if (view.carbon.calciumInventoryMol > 0.0)
        targetTotal = std::min(targetTotal, std::max(0.0, view.carbon.silicateCalciumMol));

    const bool hasCellVec = view.carbon.reactiveSeafloorCaCellMol.size() == size_t(cache.gridCells);
    if (!hasCellVec) {
        for (auto& m : cache.marineCells) m.initialStockMol = targetTotal * (m.capacityMol / totalCap);
    } else if (targetTotal <= 0.0) {
        for (auto& m : cache.marineCells) m.initialStockMol = 0.0;
    } else {
        double rawSum = 0.0;
        for (const auto& m : cache.marineCells)
            rawSum += std::clamp(view.carbon.reactiveSeafloorCaCellMol[size_t(m.cell)], 0.0, m.capacityMol);
        // Keep spatial stock strictly local to submerged cells: never teleport dry-cell stock into
        // empty marine cells. Only scale down proportionally if global caps tighten below rawSum.
        const double scale = (rawSum > targetTotal && rawSum > 0.0) ? (targetTotal / rawSum) : 1.0;
        for (auto& m : cache.marineCells)
            m.initialStockMol = std::clamp(view.carbon.reactiveSeafloorCaCellMol[size_t(m.cell)], 0.0, m.capacityMol) * scale;
    }
    double sum = 0.0;
    for (const auto& m : cache.marineCells) sum += m.initialStockMol;
    cache.initialReactiveSeafloorCaMol = sum;
}

} // namespace

CarbonWeatheringCache prepareCarbonWeathering(const CarbonView& view, core::Workers* workers,
                                              std::span<const tectonics::SurfaceExchange> stepExchange,
                                              double exchangeDtYears,
                                              std::span<const float> iceThicknessM,
                                              double landKineticBoost) {
    CarbonWeatheringCache cache;
    if (view.ocean.surfaceWater <= 0.0 || !view.grid) return cache;
    const auto& grid = *view.grid;
    const size_t n = size_t(grid.cells);
    cache.gridCells = grid.cells;
    const bool hasStepExchange = stepExchange.size() == n && exchangeDtYears > 0.0;
    const bool hasIce = iceThicknessM.size() == n;
    const double landBoost = std::max(1.0, landKineticBoost);
    const bool hasRain = view.climate.precipitation.size() == n;
    const bool hasTemperature = view.climate.temperature.size() == n;
    const bool hasFreshwater = view.hydrology.freshwaterLevel.size() == n;
    const bool hasLava = view.crust.magmaticCrust.size() == n;
    const bool hasSlope = view.topography.macroGrad.size() == n;
    const bool hasMagmaShare = view.crust.magmaShare.size() == n;
    const bool hasBasaltSediment = view.crust.basaltSediment.size() == n;

    cache.landShare = std::fma(std::clamp(view.landFlora, 0.0, 1.0), 1.0 - AbioticLandShare, AbioticLandShare);
    cache.marineRidgeSupplyMolYr = std::max(0.0, view.ridgeMagmaKm3Yr) * 1.0e9
        * (SeafloorReactionDepthM / ReferenceOceanicCrustM) * MaficCaMolM3 * SeafloorAlterationEfficiency;
    const double deepK = ocean::abyssalOceanKelvin(view.climate.surfaceKelvin, view.boilingKelvin, view.ocean.salinity);
    constexpr double FelsicReferenceMolM3 = FelsicCaMolM3;
    constexpr int cellsPerBlock = 256;
    const int blocks = (grid.cells + cellsPerBlock - 1) / cellsPerBlock;
    std::vector<double> partialMarineBase(size_t(blocks), 0.0);
    std::vector<double> partialMarineCap(size_t(blocks), 0.0);
    std::vector<double> partialSupplyW(size_t(blocks), 0.0);
    std::vector<std::vector<LandCellWeathering>> blockLand(static_cast<size_t>(blocks));
    std::vector<std::vector<MarineCellWeathering>> blockMarine(static_cast<size_t>(blocks));

    const auto sumColumns = [&](int begin, int end) {
        for (int block = begin; block < end; ++block) {
            double localMarineBase = 0.0, localMarineCap = 0.0, localSupplyW = 0.0;
            auto& localLand = blockLand[size_t(block)];
            auto& localMarine = blockMarine[size_t(block)];
            const int first = block * cellsPerBlock;
            const int last = std::min(first + cellsPerBlock, grid.cells);
            for (int i = first; i < last; ++i) {
                const double lid = tectonics::lithosphereDepthAt(view.lid, view.lithosphereM, size_t(i));
                if (lid <= 0.0) continue;
                const double area = grid.area[size_t(i)];
                const double magma = hasMagmaShare ? double(view.crust.magmaShare[size_t(i)]) : 0.0;
                double solidShare = 1.0 - magma;
                if (hasLava && view.crust.magmaticCrust[size_t(i)].lava.volume > 0.0) {
                    const double lava = view.crust.magmaticCrust[size_t(i)].lava.volume / area;
                    solidShare *= LandReactionDepth / (lava + LandReactionDepth);
                }
                if (solidShare <= 0.0) continue;
                const double basalt = view.crust.basalt[size_t(i)] / area;
                const double felsic = view.crust.felsic[size_t(i)] / area;
                const double felsicSediment = view.crust.sediment[size_t(i)] / area;
                const double basaltSediment = hasBasaltSediment ? view.crust.basaltSediment[size_t(i)] / area : 0.0;
                const double cover = tectonics::sedimentVolume(felsicSediment, basaltSediment);
                const double ground = view.topography.elevation[size_t(i)];
                const double fresh = hasFreshwater ? view.hydrology.freshwaterLevel[size_t(i)] : ocean::DryWaterLevel;
                const double head = ocean::marineLevelAt(view.ocean, view.topography.elevation, size_t(i));
                const double saltDepth = head - std::max(ground, fresh);
                const double kelvin = hasTemperature ? view.climate.temperature[size_t(i)] : view.climate.surfaceKelvin;
                if (head != ocean::DryWaterLevel && saltDepth > 0.0) {
                    const double marineCover = cover + felsic;
                    const double coverSeal = petrology::hydrothermalCoverAttenuation(marineCover);
                    const double basaltReach = std::min({basalt, std::max(0.0, lid - marineCover),
                                                         petrology::CrustHydrationDepthM * coverSeal});
                    if (basaltReach <= 0.0) continue;
                    const double reactiveBasaltM = std::min({basalt, std::max(0.0, lid - marineCover),
                                                             SeafloorReactionDepthM * coverSeal});
                    const double cellCap = area * solidShare * reactiveBasaltM * MaficCaMolM3 * SeafloorAlterationEfficiency;
                    if (cellCap <= 0.0) continue;
                    const double targetBottom = std::min(kelvin, deepK);
                    const double bottom = std::fma(saltDepth / (MixedDepth + saltDepth), targetBottom - kelvin, kelvin);
                    const double poreK = bottom + PoreWarmingK;
                    if (poreK <= 0.0) continue;
                    const double cellKin = area * solidShare * (basaltReach / petrology::CrustHydrationDepthM)
                        * core::approx::exp(BasaltActivationOverR * (1.0 / ReferencePoreK - 1.0 / poreK));
                    const double supplyW = area * solidShare * (0.05 + magma)
                        * (SeafloorReactionDepthM / std::max(lid, SeafloorReactionDepthM));
                    localMarineCap += cellCap;
                    localMarineBase += cellKin;
                    localSupplyW += supplyW;
                    localMarine.push_back({int32_t(i), cellCap, 0.0, cellKin, supplyW, poreK});
                } else if (fresh <= ground && hasRain && kelvin > 273.15 && kelvin <= view.boilingKelvin) {
                    const double iceM = hasIce ? std::max(0.0, double(iceThicknessM[size_t(i)])) : 0.0;
                    // Grounded continental ice sheets strongly suppress sub-ice silicate weathering
                    // (Hoffman et al. 1998; Pierrehumbert 2004).
                    const double iceShield = iceM > 0.0 ? core::approx::exp(-iceM / 25.0) : 1.0;
                    const double effSolid = solidShare * iceShield;
                    if (effSolid <= 1.0e-9) continue;
                    const double runoff = hydrology::runoffOf(view.climate.precipitation[size_t(i)], float(kelvin - 273.15));
                    if (runoff <= 0.0) continue;
                    const double slope = hasSlope ? length(view.topography.macroGrad[size_t(i)]) : 0.0;
                    const auto [supplyRate, caConc] = landSupplyRateMolM2Yr(
                        lid, felsic, basalt, felsicSediment, basaltSediment, cover, slope, runoff,
                        area, hasStepExchange ? &stepExchange[size_t(i)] : nullptr, exchangeDtYears);
                    if (supplyRate <= 0.0 || caConc <= 0.0) continue;
                    const double kineticBase = (caConc / FelsicReferenceMolM3) * (runoff / ReferenceRunoff)
                        * core::approx::exp((kelvin - ReferenceSurfaceK) / ContinentalTemperatureScale) * landBoost;
                    if (kineticBase > 0.0) localLand.push_back({area * effSolid, supplyRate * landBoost, kineticBase});
                }
            }
            partialMarineBase[size_t(block)] = localMarineBase;
            partialMarineCap[size_t(block)] = localMarineCap;
            partialSupplyW[size_t(block)] = localSupplyW;
        }
    };
    if (workers && grid.cells >= 1024 && blocks > 1) workers->parallelFor(blocks, sumColumns);
    else sumColumns(0, blocks);

    cache.marineBaseTotal = std::accumulate(partialMarineBase.begin(), partialMarineBase.end(), 0.0);
    cache.marineReactiveCapacityMol = std::accumulate(partialMarineCap.begin(), partialMarineCap.end(), 0.0);
    const double totalSupplyW = std::accumulate(partialSupplyW.begin(), partialSupplyW.end(), 0.0);

    size_t totalLand = 0, totalMarine = 0;
    for (const auto& bl : blockLand) totalLand += bl.size();
    for (const auto& bm : blockMarine) totalMarine += bm.size();
    cache.landCells.reserve(totalLand);
    cache.marineCells.reserve(totalMarine);
    for (const auto& bl : blockLand) cache.landCells.insert(cache.landCells.end(), bl.begin(), bl.end());
    for (const auto& bm : blockMarine) cache.marineCells.insert(cache.marineCells.end(), bm.begin(), bm.end());
    for (auto& m : cache.marineCells) {
        m.supplyMolYr = totalSupplyW > 0.0 ? (cache.marineRidgeSupplyMolYr * (m.supplyMolYr / totalSupplyW)) : 0.0;
    }
    assignInitialMarineStocks(view, cache);
    cache.valid = true;
    return cache;
}

} // namespace derivean::carbon
