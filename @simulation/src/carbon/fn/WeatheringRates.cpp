#include "carbon/fn/CarbonWeathering.hpp"
#include "carbon/fn/WeatheringInternal.hpp"

#include "core/fn/Approx.hpp"
#include "core/service/Workers.hpp"
#include "hydrology/fn/Evaporation.hpp"
#include "ocean/constant/SeaLevel.hpp"
#include "petrology/fn/CrustHydration.hpp"
#include "physics/constant/Codata.hpp"
#include "planet/type/Planet.hpp"
#include "tectonics/fn/LidCooling.hpp"
#include "ocean/fn/Marine.hpp"
#include "ocean/fn/Ocean.hpp"
#include "tectonics/fn/CrustCut.hpp"
#include "hydrology/fn/Rivers.hpp"

#include <algorithm>
#include <cmath>
#include <numeric>
#include <vector>

namespace derivean::carbon {
namespace {

constexpr double LandReactionDepth = 20.0; // m, Rempe & Dietrich (2018)
constexpr double ReferenceRunoff = 37'288.0e9 / WeatheringReferenceLandArea; // m/yr, Dai & Trenberth (2002)

// Krissansen-Totton et al. (2018), Tables S1–S2, credits/planet.md.
constexpr double ReferenceSurfaceK = 288.0;
constexpr double AbioticLandShare = 0.30;
constexpr double BasaltActivationOverR = 80'000.0 / physics::MolarGasConstant;
constexpr double ReferenceDeepK = 275.5;
constexpr double PoreWarmingK = 9.0;
constexpr double ReferencePoreK = ReferenceDeepK + PoreWarmingK;
constexpr double MixedDepth = ocean::OceanMixedLayerDepthM; // shared mixed-layer scale from SphereOcean.hpp
// West (2012) Fig. 2 & Foley (2015) Table 1 continental denudation rates:
// low-relief cratonic shields (~0.03 mm/yr) vs active orogenic belts (~0.30 mm/yr).
constexpr double BackgroundExhumationMYr = 3.0e-5; // m/yr (0.03 mm/yr, West 2012; Foley 2015 Table 1)
constexpr double OrogenicExhumationMYr = 3.0e-4;   // m/yr (0.30 mm/yr, West 2012; Foley 2015 Table 1)
constexpr double OrogenicMacroSlope = 0.01;        // m/m (~3 km relief over ~300 km range width, Montgomery & Brandon 2002)

struct LandWeatheringSupply {
    double supplyRate{};
    double caConc{};
};

// Exhumation-limited fresh silicate Ca supply rate (mol/(m² yr)) from rock composition
// and actual mechanical erosion rate E_dot (Foley 2015 Eq. 11; West 2012, credits/planet.md).
// When stepExchange from erodeSphereSurface is provided, fresh mineral supply uses the
// mesh-independent bedrock exhumation plus freshly deposited glacial/fluvial/talus rock flour
// (bulk Ca mass conservation remains closed via carbon's finite calcium reserve).
// Falls back to macro-slope scaling only in standalone callers without a preceding erosion pass.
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
        const double erodedCaRate = (bedCa + depCa) / (area * exchangeDtYears);
        return {meanCaMolM3 * BackgroundExhumationMYr + erodedCaRate, meanCaMolM3};
    }
    // Standalone fallback when no preceding erosion stepExchange is supplied:
    // stream-power exhumation E ∝ q^(1/2) S (Whipple & Tucker 1999, m = 0.5, n = 1)
    // anchored to West (2012) / Foley (2015) Table 1 denudation rates (0.03–0.30 mm/yr).
    const double slopeFactor = std::min(1.0, slope / OrogenicMacroSlope);
    const double runoffFactor = std::sqrt(std::max(0.0, runoff) / ReferenceRunoff);
    const double exhumationMYr = BackgroundExhumationMYr + OrogenicExhumationMYr * slopeFactor * runoffFactor;
    return {meanCaMolM3 * exhumationMYr, meanCaMolM3};
}

} // namespace

CarbonWeatheringCache prepareCarbonWeathering(const planet::Planet& planet, core::Workers* workers,
                                              std::span<const tectonics::SurfaceExchange> stepExchange,
                                              double exchangeDtYears) {
    CarbonWeatheringCache cache;
    if (planet.ocean.surfaceWater <= 0.0 || !planet.grid) return cache;
    const auto& grid = *planet.grid;
    const size_t n = size_t(grid.cells);
    const bool hasStepExchange = stepExchange.size() == n && exchangeDtYears > 0.0;
    const bool hasRain = planet.climate.precipitation.size() == n;
    const bool hasTemperature = planet.climate.temperature.size() == n;
    const bool hasFreshwater = planet.hydrology.freshwaterLevel.size() == n;
    const bool hasLava = planet.crust.magmaticCrust.size() == n;
    const bool hasSlope = planet.topography.macroGrad.size() == n;
    const bool hasMagmaShare = planet.crust.magmaShare.size() == n;
    const bool hasBasaltSediment = planet.crust.basaltSediment.size() == n;

    // Biological weathering enhancement scales continental silicate dissolution
    // from abiotic bare rock (~0.30) to vegetated modern continents (~1.0; Berner 1997).
    cache.landShare = std::fma(std::clamp(planet.state.landFlora, 0.0, 1.0), 1.0 - AbioticLandShare, AbioticLandShare);
    // Fresh reactive seafloor basalt Ca emplacement rate (mol/yr) from spreading-ridge magma
    // production: (ridgeMagmaKm3Yr * 1e9 m³/yr) * (600 m / 7100 m) * MaficCaMolM3 * 0.80
    // (~8.6 Tmol/yr at modern 21 km³/yr; Crisp 1984; White et al. 1992; Alt & Teagle 1999;
    // Coogan & Gillis 2013; Foley 2015, Eq. 11; Krissansen-Totton et al. 2018, Table S1).
    cache.marineRidgeSupplyMolYr = std::max(0.0, planet.state.ridgeMagmaKm3Yr) * 1.0e9
        * (SeafloorReactionDepthM / ReferenceOceanicCrustM)
        * MaficCaMolM3 * SeafloorAlterationEfficiency;
    const double deepK = ocean::abyssalOceanKelvin(planet.climate.surfaceKelvin, planet.state.boilingKelvin, planet.ocean.salinity);
    constexpr double FelsicReferenceMolM3 = FelsicCaMolM3;
    const int cellsPerBlock = grid.cells <= 8192 ? 256 : 1024;
    const int blocks = (grid.cells + cellsPerBlock - 1) / cellsPerBlock;
    std::vector<double> partialMarineBase(size_t(blocks), 0.0);
    std::vector<double> partialMarineCap(size_t(blocks), 0.0);
    std::vector<std::vector<LandCellWeathering>> blockLand(static_cast<size_t>(blocks));
    const auto sumColumns = [&](int begin, int end) {
        for (int block = begin; block < end; ++block) {
            double localMarineBase = 0.0;
            double localMarineCap = 0.0;
            auto& localLand = blockLand[size_t(block)];
            const int first = block * cellsPerBlock;
            const int last = std::min(first + cellsPerBlock, grid.cells);
            for (int i = first; i < last; ++i) {
                const double lid = tectonics::lithosphereDepthAt(planet.lid, planet.state.lithosphereM, size_t(i));
                if (lid <= 0.0) continue;
                const double area = grid.area[size_t(i)];
                double solidShare = hasMagmaShare ? 1.0 - double(planet.crust.magmaShare[size_t(i)]) : 1.0;
                if (hasLava && planet.crust.magmaticCrust[size_t(i)].lava.volume > 0.0) {
                    const double lava = planet.crust.magmaticCrust[size_t(i)].lava.volume / area;
                    // Active molten lava seals the underlying critical weathering zone over its
                    // characteristic thickness LandReactionDepth (20 m, Rempe & Dietrich 2018).
                    solidShare *= LandReactionDepth / (lava + LandReactionDepth);
                }
                if (solidShare <= 0.0) continue;
                const double basalt = planet.crust.basalt[size_t(i)] / area;
                const double felsic = planet.crust.felsic[size_t(i)] / area;
                const double felsicSediment = planet.crust.sediment[size_t(i)] / area;
                const double basaltSediment = hasBasaltSediment ? planet.crust.basaltSediment[size_t(i)] / area : 0.0;
                const double cover = tectonics::sedimentVolume(felsicSediment, basaltSediment);
                const double ground = planet.topography.elevation[size_t(i)];
                const double fresh = hasFreshwater ? planet.hydrology.freshwaterLevel[size_t(i)] : ocean::DryWaterLevel;
                const double head = ocean::marineLevelAt(planet.ocean, planet.topography.elevation, size_t(i));
                const double saltDepth = head - std::max(ground, fresh);
                const double kelvin = hasTemperature ? planet.climate.temperature[size_t(i)] : planet.climate.surfaceKelvin;
                if (head != ocean::DryWaterLevel && saltDepth > 0.0) {
                    const double marineCover = cover + felsic;
                    const double coverSeal = petrology::hydrothermalCoverAttenuation(marineCover);
                    const double basaltReach = std::min({basalt, std::max(0.0, lid - marineCover),
                                                         petrology::CrustHydrationDepthM * coverSeal});
                    if (basaltReach <= 0.0) continue;
                    const double reactiveBasaltM = std::min({basalt, std::max(0.0, lid - marineCover),
                                                             SeafloorReactionDepthM * coverSeal});
                    localMarineCap += area * solidShare * reactiveBasaltM
                        * MaficCaMolM3 * SeafloorAlterationEfficiency;
                    const double targetBottom = std::min(kelvin, deepK);
                    const double bottom = std::fma(saltDepth / (MixedDepth + saltDepth), targetBottom - kelvin, kelvin);
                    const double poreK = bottom + PoreWarmingK;
                    if (poreK <= 0.0) continue;
                    localMarineBase += area * solidShare * (basaltReach / petrology::CrustHydrationDepthM)
                        * core::approx::exp(BasaltActivationOverR * (1.0 / ReferencePoreK - 1.0 / poreK));
                } else if (fresh <= ground && hasRain && kelvin > 273.15 && kelvin <= planet.state.boilingKelvin) {
                    const double runoff = hydrology::runoffOf(planet.climate.precipitation[size_t(i)], float(kelvin - 273.15));
                    if (runoff <= 0.0) continue;
                    const double slope = hasSlope ? length(planet.topography.macroGrad[size_t(i)]) : 0.0;
                    const auto [supplyRate, caConc] = landSupplyRateMolM2Yr(
                        lid, felsic, basalt, felsicSediment, basaltSediment, cover, slope, runoff,
                        area, hasStepExchange ? &stepExchange[size_t(i)] : nullptr, exchangeDtYears);
                    if (supplyRate <= 0.0 || caConc <= 0.0) continue;
                    const double kineticBase = (caConc / FelsicReferenceMolM3) * (runoff / ReferenceRunoff)
                        * core::approx::exp((kelvin - ReferenceSurfaceK) / ContinentalTemperatureScale);
                    if (kineticBase > 0.0)
                        localLand.push_back({area * solidShare, supplyRate, kineticBase});
                }
            }
            partialMarineBase[size_t(block)] = localMarineBase;
            partialMarineCap[size_t(block)] = localMarineCap;
        }
    };
    if (workers && grid.cells >= 1024 && blocks > 1) workers->parallelFor(blocks, sumColumns);
    else sumColumns(0, blocks);
    cache.marineBaseTotal = std::accumulate(partialMarineBase.begin(), partialMarineBase.end(), 0.0);
    cache.marineReactiveCapacityMol = std::accumulate(partialMarineCap.begin(), partialMarineCap.end(), 0.0);
    double accessibleStock = std::clamp(planet.carbon.reactiveSeafloorCaMol, 0.0, cache.marineReactiveCapacityMol);
    if (planet.carbon.calciumInventoryMol > 0.0)
        accessibleStock = std::min(accessibleStock, std::max(0.0, planet.carbon.silicateCalciumMol));
    cache.initialReactiveSeafloorCaMol = accessibleStock;
    size_t totalLand = 0;
    for (const auto& bl : blockLand) totalLand += bl.size();
    cache.landCells.reserve(totalLand);
    for (const auto& bl : blockLand) cache.landCells.insert(cache.landCells.end(), bl.begin(), bl.end());
    cache.valid = true;
    return cache;
}

} // namespace derivean::carbon
