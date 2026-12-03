// Cohesive continental and reactive-reservoir seafloor silicate weathering solver (302 lines).
#include "sphere/fn/CarbonWeathering.hpp"

#include "core/fn/Approx.hpp"
#include "core/fn/Exact.hpp"
#include "core/service/Workers.hpp"
#include "geometry/constant/Sphere.hpp"
#include "hydrology/fn/Evaporation.hpp"
#include "physics/constant/Codata.hpp"
#include "petrology/fn/CrustHydration.hpp"
#include "sphere/fn/SphereLid.hpp"
#include "ocean/fn/Marine.hpp"
#include "ocean/fn/Ocean.hpp"
#include "sphere/fn/SphereSurface.hpp"

#include "ocean/constant/SeaLevel.hpp"
#include "isostasy/fn/SurfaceCut.hpp"
#include <algorithm>
#include <cmath>
#include <numbers>
#include <numeric>
#include <vector>

namespace derivean::sim {
namespace {

constexpr double PlanetArea = 4.0 * std::numbers::pi * geometry::PlanetRadius * geometry::PlanetRadius;
constexpr double LandReactionDepth = 20.0; // m, Rempe & Dietrich (2018)
constexpr double ReferenceLandArea = 0.29 * PlanetArea;
constexpr double ReferenceOceanArea = PlanetArea - ReferenceLandArea;
constexpr double ReferenceRunoff = 37'288.0e9 / ReferenceLandArea; // m/yr, Dai & Trenberth (2002)

// Krissansen-Totton et al. (2018), Tables S1–S2, credits/planet.md.
constexpr double ReferenceCarbonPa = 28.0;
constexpr double ReferenceSurfaceK = 288.0;
constexpr double ContinentalTemperatureScale = 25.0;
constexpr double ContinentalCarbonExponent = 0.30;
constexpr double AbioticLandShare = 0.30;
constexpr double SeaPorePHExponent = 0.25;
constexpr double BasaltActivationOverR = 80'000.0 / physics::MolarGasConstant;
constexpr double ReferenceOceanPH = 8.2;
constexpr double ReferenceDeepK = 275.5;
constexpr double PoreWarmingK = 9.0;
constexpr double ReferencePoreK = ReferenceDeepK + PoreWarmingK;
constexpr double MixedDepth = ocean::OceanMixedLayerDepthM; // shared mixed-layer scale from SphereOcean.hpp
constexpr double MarineDissolution = 0.45e12; // mol/yr, modern basalt dissolution
constexpr double LandDissolution = 8.0e12 - MarineDissolution; // modern steady balance with outgassing
// West (2012) Fig. 2 & Foley (2015) Table 1 continental denudation rates:
// low-relief cratonic shields (~0.03 mm/yr) vs active orogenic belts (~0.30 mm/yr).
constexpr double BackgroundExhumationMYr = 3.0e-5; // m/yr (0.03 mm/yr, West 2012; Foley 2015 Table 1)
constexpr double OrogenicExhumationMYr = 3.0e-4;   // m/yr (0.30 mm/yr, West 2012; Foley 2015 Table 1)
constexpr double OrogenicMacroSlope = 0.01;        // m/m (~3 km relief over ~300 km range width, Montgomery & Brandon 2002)

// Rate-based Foley (2015) Eq. 11 supply/kinetic limit (mol/(m² yr)):
// completely invariant to step size dtYears (eliminating the 7-40x static-column substep bug).
double weatheredRateMolM2Yr(double supplyRate, double kineticRate) {
    if (supplyRate <= 0.0 || kineticRate <= 0.0) return 0.0;
    return supplyRate * -core::approx::expm1(-kineticRate / supplyRate);
}

struct LandWeatheringSupply {
    double supplyRate{};
    double caConc{};
};

// Exhumation-limited fresh silicate Ca supply rate (mol/(m² yr)) from rock composition
// and actual mechanical erosion rate E_dot (Foley 2015 Eq. 11; West 2012, credits/planet.md).
// When stepExchange from erodeSphereSurface is provided, fresh mineral supply uses the
// mesh-independent bedrock exhumation plus freshly deposited glacial/fluvial/talus rock flour
// (bulk Ca mass conservation remains closed via PlanetCarbon's finite calcium reserve).
// Falls back to macro-slope scaling only in standalone callers without a preceding erosion pass.
LandWeatheringSupply landSupplyRateMolM2Yr(double lid, double felsicM, double basaltM,
                                           double felsicSedimentM, double basaltSedimentM, double coverM,
                                           double slope, double runoff, double area,
                                           const hydrology::RiverExchange* ex, double exchangeDtYears) {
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
                                              std::span<const hydrology::RiverExchange> stepExchange,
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
                const double lid = lithosphereDepthAt(planet, size_t(i));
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
                const double cover = isostasy::sedimentVolume(felsicSediment, basaltSediment);
                const double ground = planet.topography.elevation[size_t(i)];
                const double fresh = hasFreshwater ? planet.hydrology.freshwaterLevel[size_t(i)] : ocean::DryWaterLevel;
                const double head = ocean::marineLevelAt(planet, size_t(i));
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

CarbonWeatheringStep stepCarbonWeathering(const CarbonWeatheringCache& cache, double reactiveSeafloorCaMol,
                                          double carbonPa, double oceanPH,
                                          double dtYears, double tempDriftK) {
    CarbonWeatheringStep out;
    const double cap = std::max(0.0, cache.marineReactiveCapacityMol);
    const double r0 = std::clamp(reactiveSeafloorCaMol, 0.0, cap);
    out.nextReactiveSeafloorCaMol = r0;
    if (!cache.valid || !(dtYears > 0.0) || !std::isfinite(dtYears)) return out;

    const double tempScale = (tempDriftK != 0.0 && std::isfinite(tempDriftK))
        ? core::approx::exp(std::clamp(tempDriftK / ContinentalTemperatureScale, -4.0, 4.0)) : 1.0;
    const double landRate = std::isfinite(carbonPa) ? cache.landShare * LandDissolution / ReferenceLandArea
        * core::approx::pow(std::max(0.0, carbonPa) / ReferenceCarbonPa, ContinentalCarbonExponent) * tempScale : 0.0;
    if (landRate > 0.0 && !cache.landCells.empty()) {
        for (const auto& c : cache.landCells)
            out.landMol += c.areaSolid * weatheredRateMolM2Yr(c.supplyRate, landRate * c.kineticBase) * dtYears;
    }

    if (!(cap > 0.0)) return out;
    const double marineRate = std::isfinite(oceanPH) ? MarineDissolution / ReferenceOceanArea
        * core::approx::exp10(SeaPorePHExponent * (ReferenceOceanPH - oceanPH)) : 0.0;
    const double kKin = std::max(0.0, marineRate * cache.marineBaseTotal);
    const double supply = std::max(0.0, cache.marineRidgeSupplyMolYr);

    // Analytical integration of dR/dt = supply - (kKin / cap) * R on [0, dtYears]
    // bounded by 0 <= R <= cap (Coogan & Gillis 2013; Krissansen-Totton et al. 2018):
    // fresh seafloor basalt continues drawing down CO₂ at physical Arrhenius/pH rate kKin
    // when ridge spreading pauses (supply == 0), saturating smoothly as R -> 0.
    if (!(kKin > 0.0)) {
        const double nextR = std::min(cap, r0 + supply * dtYears);
        out.marineReplenishedMol = std::max(0.0, nextR - r0);
        out.nextReactiveSeafloorCaMol = nextR;
        return out;
    }

    const double alpha = kKin / cap; // 1/yr
    const auto integrateUnbounded = [&](double dur) -> std::pair<double, double> {
        const double x = alpha * dur;
        const double oneMinusExp = -core::exact::expm1(-x);
        const double expNegX = core::exact::exp(-x);
        // phi(x) = 1 - (1 - e^-x)/x >= 0, psi(x) = (1 - e^-x)/x in (0, 1], cancellation-free for small x.
        const double phi = (x < 1.0e-4)
            ? x * (0.5 - x * ((1.0 / 6.0) - x * ((1.0 / 24.0) - x * (1.0 / 120.0))))
            : std::max(0.0, 1.0 - oneMinusExp / x);
        const double psi = std::clamp(1.0 - phi, 0.0, 1.0);
        const double nextR = std::clamp(r0 * expNegX + supply * dur * psi, 0.0, cap);
        const double weathered = std::max(0.0, r0 * oneMinusExp + supply * dur * phi);
        return {weathered, nextR};
    };

    if (supply <= kKin) {
        const auto [weathered, nextR] = integrateUnbounded(dtYears);
        out.marineMol = weathered;
        out.nextReactiveSeafloorCaMol = nextR;
        out.marineReplenishedMol = std::max(0.0, nextR - r0 + weathered);
    } else {
        const double ratio = (kKin * (1.0 - r0 / cap)) / (supply - kKin);
        const double tHit = (r0 < cap && ratio > 0.0) ? core::exact::log1p(ratio) / alpha : 0.0;
        if (dtYears <= tHit) {
            const auto [weathered, nextR] = integrateUnbounded(dtYears);
            out.marineMol = weathered;
            out.nextReactiveSeafloorCaMol = nextR;
            out.marineReplenishedMol = std::max(0.0, nextR - r0 + weathered);
        } else {
            const auto [w1, unusedR1] = (tHit > 0.0) ? integrateUnbounded(tHit) : std::pair{0.0, cap};
            (void)unusedR1;
            const double w2 = kKin * (dtYears - tHit);
            out.marineMol = w1 + w2;
            out.nextReactiveSeafloorCaMol = cap;
            out.marineReplenishedMol = std::max(0.0, cap - r0 + out.marineMol);
        }
    }
    return out;
}

double weatherableCationsMol(const CarbonWeatheringCache& cache, double carbonPa, double oceanPH,
                             double dtYears, double tempDriftK) {
    const auto step = stepCarbonWeathering(cache, cache.initialReactiveSeafloorCaMol,
                                           carbonPa, oceanPH, dtYears, tempDriftK);
    return step.landMol + step.marineMol;
}

double weatherableCationsMol(const planet::Planet& planet, double carbonPa, double oceanPH,
                             double dtYears, core::Workers* workers) {
    if (planet.ocean.surfaceWater <= 0.0 || !(dtYears > 0.0) || !std::isfinite(dtYears)) return 0.0;
    return weatherableCationsMol(prepareCarbonWeathering(planet, workers), carbonPa, oceanPH, dtYears);
}

} // namespace derivean::sim
