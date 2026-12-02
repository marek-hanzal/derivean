#include "sphere/fn/CarbonWeathering.hpp"

#include "core/fn/Exact.hpp"
#include "core/service/Workers.hpp"
#include "geometry/constant/Sphere.hpp"
#include "landscape/fn/Forcing.hpp"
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
constexpr double BasaltActivationOverR = 80'000.0 / 8.314462618;
constexpr double ReferenceOceanPH = 8.2;
constexpr double ReferenceDeepK = 275.5;
constexpr double PoreWarmingK = 9.0;
constexpr double ReferencePoreK = ReferenceDeepK + PoreWarmingK;
constexpr double MixedDepth = 60.0; // m, the mixed-layer scale in SphereOcean.cpp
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
constexpr double BackgroundExhumationMYr = 3.5e-5; // m/yr cratonic shield denudation (West 2012; Foley 2015)
constexpr double OrogenicExhumationMYr = 2.8e-4;   // m/yr active mountain-belt exhumation scale

// Rate-based Foley (2015) Eq. 11 supply/kinetic limit (mol/(m² yr)):
// completely invariant to step size dtYears (eliminating the 7-40x static-column substep bug).
double weatheredRateMolM2Yr(double supplyRate, double kineticRate) {
    if (supplyRate <= 0.0 || kineticRate <= 0.0) return 0.0;
    return supplyRate * -exact::expm1(-kineticRate / supplyRate);
}

struct LandWeatheringSupply {
    double supplyRate{};
    double caConc{};
};

// Exhumation-limited fresh silicate Ca supply rate (mol/(m² yr)) from rock composition
// and actual relief/runoff mechanical erosion rate E_dot (Foley 2015 Eq. 11; West 2012).
LandWeatheringSupply landSupplyRateMolM2Yr(double lid, double felsicM, double basaltM,
                                           double felsicSedimentM, double basaltSedimentM, double coverM,
                                           double slope, double runoff) {
    const double access = std::min(lid, LandReactionDepth);
    if (access <= 0.0) return {};
    const double sedimentShare = coverM > 0.0 ? std::min(1.0, access / coverM) : 0.0;
    const double rockDepth = std::max(0.0, access - coverM);
    const double felsicReach = std::min(rockDepth, felsicM);
    const double basaltReach = std::min(rockDepth - felsicReach, basaltM);
    const double totalCaInZone = FelsicCaMolM3 * (felsicReach + sedimentShare * felsicSedimentM)
                               + MaficCaMolM3 * (basaltReach + sedimentShare * basaltSedimentM);
    const double meanCaMolM3 = totalCaInZone / access;
    const double slopeFactor = std::min(1.0, slope / 0.012);
    const double runoffFactor = std::min(2.5, std::max(0.0, runoff) / ReferenceRunoff);
    const double exhumationMYr = BackgroundExhumationMYr + OrogenicExhumationMYr * slopeFactor * runoffFactor;
    return {meanCaMolM3 * exhumationMYr, meanCaMolM3};
}

} // namespace

double weatherableCationsMol(const SpherePlanet& planet, double carbonPa, double oceanPH,
                             double dtYears, Workers* workers) {
    if (planet.surfaceWater <= 0.0 || !(dtYears > 0.0) || !std::isfinite(dtYears)) return 0.0;
    const auto& grid = *planet.grid;
    const size_t n = size_t(grid.cells);
    const bool hasRain = planet.precipitation.size() == n;
    const bool hasTemperature = planet.temperature.size() == n;
    const bool hasFreshwater = planet.freshwaterLevel.size() == n;
    const bool hasLava = planet.magmaticCrust.size() == n;
    const bool hasSlope = planet.macroGrad.size() == n;
    const bool hasMagmaShare = planet.magmaShare.size() == n;
    const bool hasBasaltSediment = planet.basaltSediment.size() == n;

    // Biological weathering enhancement scales continental silicate dissolution
    // from abiotic bare rock (~0.30) to vegetated modern continents (~1.0; Berner 1997).
    const double landShare = std::lerp(AbioticLandShare, 1.0, std::clamp(planet.state.landFlora, 0.0, 1.0));
    const double landRate = std::isfinite(carbonPa) ? landShare * LandDissolution / ReferenceLandArea
        * exact::pow(std::max(0.0, carbonPa) / ReferenceCarbonPa, ContinentalCarbonExponent) : 0.0;
    // Seafloor hydrothermal carbonation scales with actual spreading-ridge magma production
    // (Coogan & Gillis 2013; Foley 2015; Alt & Teagle 1999) and drops cleanly to 0.0 at
    // tectonic death (ridgeMagmaKm3Yr == 0), never floored at an immortal 0.20 baseline.
    const double spreadScale = std::clamp(planet.state.ridgeMagmaKm3Yr / ReferenceRidgeMagmaKm3Yr, 0.0, 20.0);
    const double marineRate = std::isfinite(oceanPH) ? MarineDissolution / ReferenceOceanArea
        * exact::pow(10.0, SeaPorePHExponent * (ReferenceOceanPH - oceanPH)) : 0.0;
    const double deepK = std::max(271.15, ReferenceDeepK + planet.surfaceKelvin - ReferenceSurfaceK);
    constexpr double FelsicReferenceMolM3 = FelsicCaMolM3;
    constexpr int CellsPerBlock = 2048;
    const int blocks = (grid.cells + CellsPerBlock - 1) / CellsPerBlock;
    std::vector<double> partialLand(size_t(blocks), 0.0);
    std::vector<double> partialMarineRate(size_t(blocks), 0.0);
    const auto sumColumns = [&](int begin, int end) {
        for (int block = begin; block < end; ++block) {
            double localLand = 0.0;
            double localMarineRate = 0.0;
            const int first = block * CellsPerBlock;
            for (int i = first; i < std::min(first + CellsPerBlock, grid.cells); ++i) {
                const double lid = lithosphereDepthAt(planet, size_t(i));
                if (lid <= 0.0) continue;
                const double area = grid.area[i];
                double solidShare = hasMagmaShare ? 1.0 - double(planet.magmaShare[i]) : 1.0;
                if (hasLava && planet.magmaticCrust[i].lava.volume > 0.0) {
                    const double lava = planet.magmaticCrust[i].lava.volume / area;
                    const double relief = hasSlope ? length(planet.macroGrad[i]) * std::sqrt(area) : 0.0;
                    solidShare *= 1.0 - lava / std::max(lava, relief);
                }
                if (solidShare <= 0.0) continue;
                const double basalt = planet.basalt[i] / area;
                const double felsic = planet.felsic[i] / area;
                const double felsicSediment = planet.sediment[i] / area;
                const double basaltSediment = hasBasaltSediment ? planet.basaltSediment[i] / area : 0.0;
                const double cover = sedimentVolume(felsicSediment, basaltSediment);
                const double ground = planet.elevation[i];
                const double fresh = hasFreshwater ? planet.freshwaterLevel[i] : DryWaterLevel;
                const double head = marineLevelAt(planet, size_t(i));
                const double saltDepth = head - std::max(ground, fresh);
                const double kelvin = hasTemperature ? planet.temperature[i] : planet.surfaceKelvin;
                if (head != DryWaterLevel && saltDepth > 0.0) {
                    // Seafloor hydrothermal carbonation persists through thin pelagic cover
                    // along oceanic faults, sealing smoothly under >6 km continental crust
                    // (Coogan & Gillis 2013; Krissansen-Totton et al. 2018).
                    const double marineCover = cover + felsic;
                    const double coverSeal = std::clamp(1.0 - std::max(0.0, marineCover - 1000.0) / 5000.0, 0.0, 1.0);
                    const double basaltReach = std::min({basalt, std::max(0.0, lid - marineCover),
                                                         CrustHydrationDepthM * coverSeal});
                    if (basaltReach <= 0.0 || marineRate <= 0.0) continue;
                    // Appendix C's empirical pore warming over the seabed;
                    // shallow basins follow local water temperature. Abyssal off-axis
                    // hydrothermal circulation at 3-4 km depth is driven by oceanic heat flow,
                    // not surface sea-ice cover (Coogan & Gillis 2013).
                    const double bottom = std::lerp(kelvin, std::min(kelvin, deepK), saltDepth / (MixedDepth + saltDepth));
                    const double poreK = bottom + PoreWarmingK;
                    if (poreK <= 0.0) continue;
                    const double kinetics = marineRate * (basaltReach / CrustHydrationDepthM)
                        * exact::exp(BasaltActivationOverR * (1.0 / ReferencePoreK - 1.0 / poreK));
                    localMarineRate += area * solidShare * kinetics;
                } else if (fresh <= ground && hasRain && kelvin > 273.15 && kelvin <= planet.state.boilingKelvin && landRate > 0.0) {
                    const double runoff = runoffOf(planet.precipitation[i], float(kelvin - 273.15));
                    if (runoff <= 0.0) continue;
                    const double slope = hasSlope ? length(planet.macroGrad[i]) : 0.0;
                    const auto [supplyRate, caConc] = landSupplyRateMolM2Yr(lid, felsic, basalt, felsicSediment, basaltSediment,
                                                                            cover, slope, runoff);
                    const double kinetics = landRate * (caConc / FelsicReferenceMolM3) * (runoff / ReferenceRunoff)
                        * exact::exp((kelvin - ReferenceSurfaceK) / ContinentalTemperatureScale);
                    localLand += area * solidShare * weatheredRateMolM2Yr(supplyRate, kinetics) * dtYears;
                }
            }
            partialLand[block] = localLand;
            partialMarineRate[block] = localMarineRate;
        }
    };
    if (workers && grid.cells >= 8192 && blocks > 1) workers->parallelFor(blocks, sumColumns);
    else sumColumns(0, blocks);
    const double landMol = std::accumulate(partialLand.begin(), partialLand.end(), 0.0);
    const double marineKineticRate = std::accumulate(partialMarineRate.begin(), partialMarineRate.end(), 0.0);
    // Smooth global supply cap tied to fresh oceanic crust production (Foley 2015; KT18).
    const double marineCap = MarineSupplyMaxMolYr * spreadScale;
    const double marineMol = (marineKineticRate > 0.0 && marineCap > 0.0)
        ? (marineCap * -exact::expm1(-marineKineticRate / marineCap)) * dtYears : 0.0;
    return landMol + marineMol;
}

} // namespace derivean::sim
