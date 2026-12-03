#include "sphere/fn/CarbonWeathering.hpp"

#include "core/fn/Approx.hpp"
#include "core/service/Workers.hpp"
#include "geometry/constant/Sphere.hpp"
#include "landscape/fn/Forcing.hpp"
#include "sphere/constant/Mantle.hpp"
#include "sphere/fn/CrustHydration.hpp"
#include "sphere/fn/SphereLid.hpp"
#include "sphere/fn/SphereMarine.hpp"
#include "sphere/fn/SphereOcean.hpp"
#include "sphere/fn/SphereSurface.hpp"

#include <algorithm>
#include <cmath>
#include <numbers>
#include <numeric>
#include <vector>

namespace derivean::sim {
namespace {

constexpr double PlanetArea = 4.0 * std::numbers::pi * PlanetRadius * PlanetRadius;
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
constexpr double BasaltActivationOverR = 80'000.0 / MolarGasConstant;
constexpr double ReferenceOceanPH = 8.2;
constexpr double ReferenceDeepK = 275.5;
constexpr double PoreWarmingK = 9.0;
constexpr double ReferencePoreK = ReferenceDeepK + PoreWarmingK;
constexpr double MixedDepth = OceanMixedLayerDepthM; // shared mixed-layer scale from SphereOcean.hpp
constexpr double MarineDissolution = 0.45e12; // mol/yr, modern basalt dissolution
// Stoichiometric Ca supply ceiling of off-axis hydrothermal basalt carbonation
// scales with fresh oceanic crust production: ~3 km²/yr modern seafloor × ~600 m
// permeable upper basalt × 2990 kg/m³ (= 5.38e12 kg/yr) × ~10 wt% CaO (~1.8 mol Ca/kg)
// at ~80% alteration efficiency ≈ 8.0 Tmol Ca/yr (Foley 2015, Eq. 11; Krissansen-Totton
// et al. 2018, Table S1), while modern pH-8.2 uptake stays kinetic-limited (~0.5–3 Tmol/yr;
// Alt & Teagle 1999; Coogan & Gillis 2013).
constexpr double MarineSupplyMaxMolYr = 8.0e12;
constexpr double ReferenceRidgeMagmaKm3Yr = 21.0; // modern mid-ocean ridge magma production (~21 km³/yr, Crisp 1984)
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
    return supplyRate * -approx::expm1(-kineticRate / supplyRate);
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
                                           const SphereRiverExchange* ex, double exchangeDtYears) {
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

CarbonWeatheringCache prepareCarbonWeathering(const SpherePlanet& planet, Workers* workers,
                                              std::span<const SphereRiverExchange> stepExchange,
                                              double exchangeDtYears) {
    CarbonWeatheringCache cache;
    if (planet.surfaceWater <= 0.0 || !planet.grid) return cache;
    const auto& grid = *planet.grid;
    const size_t n = size_t(grid.cells);
    const bool hasStepExchange = stepExchange.size() == n && exchangeDtYears > 0.0;
    const bool hasRain = planet.precipitation.size() == n;
    const bool hasTemperature = planet.temperature.size() == n;
    const bool hasFreshwater = planet.freshwaterLevel.size() == n;
    const bool hasLava = planet.magmaticCrust.size() == n;
    const bool hasSlope = planet.macroGrad.size() == n;
    const bool hasMagmaShare = planet.magmaShare.size() == n;
    const bool hasBasaltSediment = planet.basaltSediment.size() == n;

    // Biological weathering enhancement scales continental silicate dissolution
    // from abiotic bare rock (~0.30) to vegetated modern continents (~1.0; Berner 1997).
    cache.landShare = std::fma(std::clamp(planet.state.landFlora, 0.0, 1.0), 1.0 - AbioticLandShare, AbioticLandShare);
    // Seafloor hydrothermal carbonation scales with actual spreading-ridge magma production
    // (Coogan & Gillis 2013; Foley 2015; Alt & Teagle 1999) and drops cleanly to 0.0 at
    // tectonic death (ridgeMagmaKm3Yr == 0), never floored at an immortal 0.20 baseline.
    const double spreadScale = std::clamp(planet.state.ridgeMagmaKm3Yr / ReferenceRidgeMagmaKm3Yr, 0.0, 20.0);
    cache.marineCap = MarineSupplyMaxMolYr * spreadScale;
    const double deepK = abyssalOceanKelvin(planet.surfaceKelvin, planet.state.boilingKelvin, planet.salinity);
    constexpr double FelsicReferenceMolM3 = FelsicCaMolM3;
    const int cellsPerBlock = grid.cells <= 8192 ? 256 : 1024;
    const int blocks = (grid.cells + cellsPerBlock - 1) / cellsPerBlock;
    std::vector<double> partialMarineBase(size_t(blocks), 0.0);
    std::vector<std::vector<LandCellWeathering>> blockLand(static_cast<size_t>(blocks));
    const auto sumColumns = [&](int begin, int end) {
        for (int block = begin; block < end; ++block) {
            double localMarineBase = 0.0;
            auto& localLand = blockLand[size_t(block)];
            const int first = block * cellsPerBlock;
            const int last = std::min(first + cellsPerBlock, grid.cells);
            for (int i = first; i < last; ++i) {
                const double lid = lithosphereDepthAt(planet, size_t(i));
                if (lid <= 0.0) continue;
                const double area = grid.area[size_t(i)];
                double solidShare = hasMagmaShare ? 1.0 - double(planet.magmaShare[size_t(i)]) : 1.0;
                if (hasLava && planet.magmaticCrust[size_t(i)].lava.volume > 0.0) {
                    const double lava = planet.magmaticCrust[size_t(i)].lava.volume / area;
                    // Active molten lava seals the underlying critical weathering zone over its
                    // characteristic thickness LandReactionDepth (20 m, Rempe & Dietrich 2018).
                    solidShare *= LandReactionDepth / (lava + LandReactionDepth);
                }
                if (solidShare <= 0.0) continue;
                const double basalt = planet.basalt[size_t(i)] / area;
                const double felsic = planet.felsic[size_t(i)] / area;
                const double felsicSediment = planet.sediment[size_t(i)] / area;
                const double basaltSediment = hasBasaltSediment ? planet.basaltSediment[size_t(i)] / area : 0.0;
                const double cover = sedimentVolume(felsicSediment, basaltSediment);
                const double ground = planet.elevation[size_t(i)];
                const double fresh = hasFreshwater ? planet.freshwaterLevel[size_t(i)] : DryWaterLevel;
                const double head = marineLevelAt(planet, size_t(i));
                const double saltDepth = head - std::max(ground, fresh);
                const double kelvin = hasTemperature ? planet.temperature[size_t(i)] : planet.surfaceKelvin;
                if (head != DryWaterLevel && saltDepth > 0.0) {
                    const double marineCover = cover + felsic;
                    const double coverSeal = hydrothermalCoverAttenuation(marineCover);
                    const double basaltReach = std::min({basalt, std::max(0.0, lid - marineCover),
                                                         CrustHydrationDepthM * coverSeal});
                    if (basaltReach <= 0.0) continue;
                    const double targetBottom = std::min(kelvin, deepK);
                    const double bottom = std::fma(saltDepth / (MixedDepth + saltDepth), targetBottom - kelvin, kelvin);
                    const double poreK = bottom + PoreWarmingK;
                    if (poreK <= 0.0) continue;
                    localMarineBase += area * solidShare * (basaltReach / CrustHydrationDepthM)
                        * approx::exp(BasaltActivationOverR * (1.0 / ReferencePoreK - 1.0 / poreK));
                } else if (fresh <= ground && hasRain && kelvin > 273.15 && kelvin <= planet.state.boilingKelvin) {
                    const double runoff = runoffOf(planet.precipitation[size_t(i)], float(kelvin - 273.15));
                    if (runoff <= 0.0) continue;
                    const double slope = hasSlope ? length(planet.macroGrad[size_t(i)]) : 0.0;
                    const auto [supplyRate, caConc] = landSupplyRateMolM2Yr(
                        lid, felsic, basalt, felsicSediment, basaltSediment, cover, slope, runoff,
                        area, hasStepExchange ? &stepExchange[size_t(i)] : nullptr, exchangeDtYears);
                    if (supplyRate <= 0.0 || caConc <= 0.0) continue;
                    const double kineticBase = (caConc / FelsicReferenceMolM3) * (runoff / ReferenceRunoff)
                        * approx::exp((kelvin - ReferenceSurfaceK) / ContinentalTemperatureScale);
                    if (kineticBase > 0.0)
                        localLand.push_back({area * solidShare, supplyRate, kineticBase});
                }
            }
            partialMarineBase[size_t(block)] = localMarineBase;
        }
    };
    if (workers && grid.cells >= 1024 && blocks > 1) workers->parallelFor(blocks, sumColumns);
    else sumColumns(0, blocks);
    cache.marineBaseTotal = std::accumulate(partialMarineBase.begin(), partialMarineBase.end(), 0.0);
    size_t totalLand = 0;
    for (const auto& bl : blockLand) totalLand += bl.size();
    cache.landCells.reserve(totalLand);
    for (const auto& bl : blockLand) cache.landCells.insert(cache.landCells.end(), bl.begin(), bl.end());
    cache.valid = true;
    return cache;
}

double weatherableCationsMol(const CarbonWeatheringCache& cache, double carbonPa, double oceanPH,
                             double dtYears, double tempDriftK) {
    if (!cache.valid || !(dtYears > 0.0) || !std::isfinite(dtYears)) return 0.0;
    const double tempScale = (tempDriftK != 0.0 && std::isfinite(tempDriftK))
        ? approx::exp(std::clamp(tempDriftK / ContinentalTemperatureScale, -4.0, 4.0)) : 1.0;
    const double landRate = std::isfinite(carbonPa) ? cache.landShare * LandDissolution / ReferenceLandArea
        * approx::pow(std::max(0.0, carbonPa) / ReferenceCarbonPa, ContinentalCarbonExponent) * tempScale : 0.0;
    const double marineRate = std::isfinite(oceanPH) ? MarineDissolution / ReferenceOceanArea
        * approx::exp10(SeaPorePHExponent * (ReferenceOceanPH - oceanPH)) : 0.0;
    double landMol = 0.0;
    if (landRate > 0.0 && !cache.landCells.empty()) {
        for (const auto& c : cache.landCells)
            landMol += c.areaSolid * weatheredRateMolM2Yr(c.supplyRate, landRate * c.kineticBase) * dtYears;
    }
    const double marineKineticRate = marineRate * cache.marineBaseTotal;
    const double marineMol = (marineKineticRate > 0.0 && cache.marineCap > 0.0)
        ? (cache.marineCap * -approx::expm1(-marineKineticRate / cache.marineCap)) * dtYears : 0.0;
    return landMol + marineMol;
}

double weatherableCationsMol(const SpherePlanet& planet, double carbonPa, double oceanPH,
                             double dtYears, Workers* workers) {
    if (planet.surfaceWater <= 0.0 || !(dtYears > 0.0) || !std::isfinite(dtYears)) return 0.0;
    return weatherableCationsMol(prepareCarbonWeathering(planet, workers), carbonPa, oceanPH, dtYears);
}

} // namespace derivean::sim
