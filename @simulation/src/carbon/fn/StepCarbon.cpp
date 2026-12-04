#include "carbon/fn/Carbon.hpp"
#include "carbon/fn/CarbonInternal.hpp"

#include "carbon/fn/CarbonChemistry.hpp"
#include "carbon/fn/CarbonWeathering.hpp"
#include "core/fn/Exact.hpp"
#include "physics/constant/Water.hpp"
#include "radiation/fn/WaterPhase.hpp"
#include "ocean/fn/Ocean.hpp"

#include <algorithm>
#include <cmath>
#include <limits>
#include <numbers>

namespace derivean::carbon {
namespace {

double estimateSeaIceFraction(const CarbonView& view) {
    constexpr double SeaIceTransitionWidthK = 10.0; // K, Budyko (1969); Sellers (1969)
    const double tFreeze = radiation::seawaterFreezeKelvin(view.ocean.salinity);
    const auto smoothIce = [](double u) {
        const double t = std::clamp(u, 0.0, 1.0);
        return t * t * (3.0 - 2.0 * t);
    };
    if (view.grid && view.ocean.oceanWet.size() == size_t(view.grid->cells)) {
        double wetA = 0.0, iceA = 0.0;
        const auto& grid = *view.grid;
        for (size_t i = 0; i < view.ocean.oceanWet.size(); ++i) {
            if (!view.ocean.oceanWet[i]) continue;
            const double a = grid.area[i];
            const double z = std::clamp(std::abs(grid.centre[i].z), 0.0, 1.0);
            const double cosLat = std::sqrt(std::max(0.0, 1.0 - z * z));
            const double tBin = ocean::oceanTemperatureForInsolation(cosLat, view.climate.surfaceKelvin);
            wetA += a;
            iceA += a * smoothIce((tFreeze - tBin) / SeaIceTransitionWidthK);
        }
        return wetA > 0.0 ? std::clamp(iceA / wetA, 0.0, 1.0) : 0.0;
    }
    double iceSum = 0.0;
    for (int b = 0; b < 16; ++b) {
        const double s = (double(b) + 0.5) / 16.0;
        const double cosLat = std::sqrt(std::max(0.0, 1.0 - s * s));
        const double tBin = ocean::oceanTemperatureForInsolation(cosLat, view.climate.surfaceKelvin);
        iceSum += smoothIce((tFreeze - tBin) / SeaIceTransitionWidthK);
    }
    return iceSum / 16.0;
}

} // namespace

void stepCarbon(CarbonContext& ctx, double dtYears, core::Workers* workers,
                std::span<const tectonics::SurfaceExchange> stepExchange) {
    auto& carbon = ctx.carbon;
    if (carbon.inventoryMol <= 0.0) return;

    stepUreyDecarbonation(ctx, dtYears);

    double mobile = atmosphericCarbonMol(ctx.view()) + carbon.dissolvedMol;
    const double steam = ctx.vaporWaterM3 * physics::LiquidEquivalentDensity / CarbonPlanetArea;
    const double oxygenWeight = ctx.oxygenBar * CarbonPaPerBar;
    const double marineWater = std::max(0.0, ctx.ocean.surfaceWater - ctx.hydrology.freshwaterVolume);
    const double waterKg = marineWater * physics::LiquidEquivalentDensity;

    // Estimate sea-ice cover fraction gating air-sea CO₂ exchange (Snowball Earth ice lid)
    // using the shared North (1975) P₂(sin φ) temperature profile (matching ClimateTemperature.cpp)
    // and Budyko (1969) / Sellers (1969) 10 K seasonal-to-perennial sea-ice transition width.
    // Computed strictly from committed geometry & climate state to preserve bit-exact seek determinism.
    const double seaIceFrac = waterKg > 0.0 ? estimateSeaIceFraction(ctx.view()) : 0.0;
    // Hard Snowball pack-ice lead fraction (~1% open leads; Maykut 1982; Pierrehumbert 2004)
    // ramping C¹-smoothly across a 5% open-waterbelt band (Abbot et al. 2011) to open-ocean exchange.
    constexpr double SnowballLeadFraction = 0.01;
    constexpr double WaterbeltTransitionBand = 0.05;
    const double openSeaFrac = std::max(0.0, 1.0 - seaIceFrac);
    const double lidT = std::clamp((openSeaFrac - SnowballLeadFraction) / WaterbeltTransitionBand, 0.0, 1.0);
    const double lidOpen = lidT * lidT * (3.0 - 2.0 * lidT);

    // Under a sealed Snowball ice lid (openSeaFrac <= 0.01), air-sea gas exchange is blocked
    // consistently for both dtYears > 0 and instantaneous dtYears == 0 post-event calls so
    // volcanic CO₂ accumulates in the atmosphere and cannot equilibrate through solid sea ice.
    const auto refreshBoiling = [&] {
        const auto boiling = radiation::surfaceBoilingPoint(
            {ctx.co2Bar * CarbonPaPerBar, ctx.oxygenBar * CarbonPaPerBar},
            ctx.vaporWaterM3 * (physics::LiquidEquivalentDensity / CarbonPlanetArea));
        ctx.surfacePressurePa = boiling.surfacePressurePa;
        ctx.boilingKelvin = boiling.boilingKelvin;
    };
    if (waterKg > 0.0 && lidOpen <= 0.0) {
        refreshBoiling();
        return;
    }

    const double oldDissMol = carbon.dissolvedMol;
    // Equilibrate ocean carbonate chemistry against weathered dissolved Ca²⁺ alkalinity.
    const auto makeOcean = [&](double tempK) {
        return oceanCarbonEquilibrium(waterKg, tempK, ctx.ocean.salinity, oxygenWeight, steam);
    };
    double stepTempK = ctx.climate.surfaceKelvin;
    auto ocean = makeOcean(stepTempK);
    double netCalciteDelta = 0.0;
    const auto equilibrate = [&](double calcium) {
        const auto eq = equilibrateOceanCarbon(ocean, mobile, 2.0 * calcium, calcium);
        if (!(waterKg > 0.0 && lidOpen < 1.0)) return eq;
        // Under partial sea-ice cover, blend open-air gas exchange with the ice-sealed ocean DIC
        // and recompute pH, calcite saturation, and CO2(aq) from the actual resulting composition.
        const double closedOceanDissMol = std::clamp(oldDissMol - netCalciteDelta, 0.0, mobile);
        const double actualDissMol = std::clamp(std::lerp(closedOceanDissMol, eq.dissolvedMol, lidOpen), 0.0, mobile);
        return speciateOceanCarbon(ocean, actualDissMol, 2.0 * calcium, calcium, std::max(0.0, mobile - actualDissMol));
    };
    auto solution = equilibrate(carbon.dissolvedCalciumMol);
    if (dtYears > 0.0 && ocean.solutionKg > 0.0
        && (carbon.silicateCalciumMol > 0.0 || carbon.carbonateMol > 0.0
            || carbon.buriedCarbonateMol > 0.0 || carbon.dissolvedCalciumMol > 0.0)) {
        // Substep long geological intervals (<= 1.75 Myr) so carbonate kinetics, climate
        // temperature, and silicate weathering evolve smoothly together.
        constexpr double MaxCarbonSubstepYears = 1.75e6;
        const int substeps = std::clamp(int(std::ceil(dtYears / MaxCarbonSubstepYears)), 1, 8);
        const double subDt = dtYears / double(substeps);
        const double effSubDt = subDt * lidOpen;
        const double initialCo2Bar = std::max(1.0e-7, ctx.co2Bar);
        const CarbonWeatheringCache weatheringCache = carbon.silicateCalciumMol > 0.0
            && (mobile > 0.0 || ctx.ridgeMagmaKm3Yr > 0.0)
            ? prepareCarbonWeathering(ctx.view(), workers, stepExchange, dtYears) : CarbonWeatheringCache{};
        double reactiveSeafloorCa = weatheringCache.valid
            ? std::clamp(carbon.reactiveSeafloorCaMol, 0.0,
                         std::min(weatheringCache.marineReactiveCapacityMol, carbon.silicateCalciumMol))
            : std::min(carbon.reactiveSeafloorCaMol, carbon.silicateCalciumMol);
        for (int step = 0; step < substeps; ++step) {
            if (step > 0 && mobile > 0.0) {
                // CO₂ radiative forcing ΔF = 5.35 ln(C / C₀) W/m² (Myhre et al. 1998, Table 3)
                // times equilibrium climate sensitivity parameter λ₀ = 0.8 K/(W/m²) (Charney et al. 1979 / IPCC)
                // -> ΔT = 4.28 ln(C / C₀) (~3.0 K per CO₂ doubling).
                constexpr double Co2ForcingCoeffWm2 = 5.35;
                constexpr double ClimateSensitivityKPerWm2 = 0.8;
                const double curCo2Bar = std::max(1.0e-7, solution.atmosphereMol / CarbonMolPerBar);
                const double dT = std::clamp(
                    Co2ForcingCoeffWm2 * ClimateSensitivityKPerWm2 * core::exact::log(curCo2Bar / initialCo2Bar),
                    -40.0, 40.0);
                stepTempK = std::clamp(ctx.climate.surfaceKelvin + dT, 200.0, std::max(280.0, ctx.boilingKelvin));
                ocean = makeOcean(stepTempK);
                solution = equilibrate(carbon.dissolvedCalciumMol);
            }
            if (weatheringCache.valid && carbon.silicateCalciumMol > 0.0) {
                const auto pressures = mobile > 0.0
                    ? radiation::gasPressures({solution.atmosphereMol * CarbonPaPerBar / CarbonMolPerBar, oxygenWeight}, steam)
                    : radiation::GasPressures{};
                const double stepCarbonPa = mobile > 0.0 ? pressures.carbonPa : 0.0;
                const double stepPH = mobile > 0.0 ? solution.pH : std::numeric_limits<double>::quiet_NaN();
                const CarbonWeatheringStep wStep = stepCarbonWeathering(
                    weatheringCache, reactiveSeafloorCa, stepCarbonPa, stepPH,
                    effSubDt, stepTempK - ctx.climate.surfaceKelvin);
                const double cations = wStep.landMol + wStep.marineMol;
                // Carbonic weathering converts two CO₂ into bicarbonate per Ca (Kojima et al. 1997).
                const double acidCapacity = mobile > 0.0
                    ? 0.5 * (solution.atmosphereMol + solution.aqueousCo2Mol) : 0.0;
                const double weathered = std::min({cations, carbon.silicateCalciumMol, acidCapacity});
                const double marineWeathered = cations > 0.0 ? wStep.marineMol * (weathered / cations) : 0.0;
                carbon.silicateCalciumMol -= weathered;
                carbon.dissolvedCalciumMol += weathered;
                const double maxReactive = std::min(weatheringCache.marineReactiveCapacityMol,
                                                    carbon.silicateCalciumMol);
                reactiveSeafloorCa = (weathered == cations)
                    ? std::min(wStep.nextReactiveSeafloorCaMol, maxReactive)
                    : std::clamp(reactiveSeafloorCa + wStep.marineReplenishedMol - marineWeathered,
                                 0.0, maxReactive);
                carbon.reactiveSeafloorCaMol = reactiveSeafloorCa;
                if (weathered > 0.0) solution = equilibrate(carbon.dissolvedCalciumMol);
            }
            // Kinetic seawater calcite precipitation P = k_p (Ω - 1)^n with reaction order n = 1.9
            // (Zhong & Mucci 1989, Table 2 at S = 35; Zeebe & Westbroek 2003, Eq. 2) and oceanic
            // carbonate-alkalinity residence time τ_carb = 100 kyr (Broecker & Peng 1982; Zeebe &
            // Westbroek 2003), bounded by equilibrium calciteExtent; dissolution acts ONLY on
            // reactive marine carbonateMol (never buriedCarbonateMol) and scales with openSeaFrac.
            constexpr double CalcitePrecipOrder = 1.9;        // Zhong & Mucci (1989) Table 2; Zeebe & Westbroek (2003)
            constexpr double OceanCarbonateResidenceYr = 1.0e5; // Broecker & Peng (1982); Zeebe & Westbroek (2003)
            constexpr double InvOceanCarbonateTau = 1.0 / OceanCarbonateResidenceYr;
            const double eqExtent = calciteExtent(ocean, solution, mobile, carbon.dissolvedCalciumMol, carbon.carbonateMol,
                                                  waterKg > 0.0 ? std::clamp(oldDissMol - netCalciteDelta, 0.0, mobile) : -1.0, lidOpen);
            double extent = 0.0;
            if (eqExtent > 0.0) {
                const double excessOmega = std::max(0.0, solution.calciteSaturation - 1.0);
                const double rateFrac = -core::exact::expm1(-effSubDt * InvOceanCarbonateTau * core::exact::pow(excessOmega, CalcitePrecipOrder));
                extent = eqExtent * std::clamp(rateFrac, 0.0, 1.0);
            } else if (eqExtent < 0.0 && openSeaFrac > 0.0) {
                const double undersat = std::max(0.0, 1.0 - solution.calciteSaturation);
                const double rateFrac = -core::exact::expm1(-effSubDt * InvOceanCarbonateTau * undersat * openSeaFrac);
                extent = eqExtent * std::clamp(rateFrac, 0.0, 1.0);
            }
            if (extent != 0.0) {
                mobile -= extent;
                netCalciteDelta += extent;
                carbon.dissolvedCalciumMol -= extent;
                carbon.carbonateMol += extent;
                solution = equilibrate(carbon.dissolvedCalciumMol);
            }
            // Reversible two-compartment diagenetic burial vs tectonic uplift & sedimentary carbonate
            // exhumation (Veizer & Jansen 1985, Table 1: t_{1/2} = 150 Myr -> τ_exhume = t_{1/2}/ln 2;
            // Berner 2004: ~80% crustal limestone / ~20% reactive marine carbonate -> τ_bury = 0.25 τ_exhume).
            constexpr double CarbonateHalfMassAgeYr = 150.0e6;
            constexpr double ExhumationTauYr = CarbonateHalfMassAgeYr / std::numbers::ln2;
            constexpr double BurialTauYr = 0.25 * ExhumationTauYr;
            const double totalCarbPool = carbon.carbonateMol + carbon.buriedCarbonateMol;
            if (totalCarbPool > 0.0 && ctx.felsicMaturity > 0.0) {
                const double kBury = ctx.felsicMaturity / BurialTauYr;
                const double kExhume = ctx.felsicMaturity / ExhumationTauYr;
                const double kSum = kBury + kExhume;
                const double eqBuried = totalCarbPool * (kBury / kSum);
                const double nextBuried = eqBuried + (carbon.buriedCarbonateMol - eqBuried) * core::exact::exp(-effSubDt * kSum);
                carbon.buriedCarbonateMol = std::clamp(nextBuried, 0.0, totalCarbPool);
                carbon.carbonateMol = totalCarbPool - carbon.buriedCarbonateMol;
            }
        }
    } else {
        const double extent = calciteExtent(ocean, solution, mobile, carbon.dissolvedCalciumMol, carbon.carbonateMol,
                                            waterKg > 0.0 ? std::clamp(oldDissMol - netCalciteDelta, 0.0, mobile) : -1.0, lidOpen);
        if (extent != 0.0) {
            mobile -= extent;
            netCalciteDelta += extent;
            carbon.dissolvedCalciumMol -= extent;
            carbon.carbonateMol += extent;
            solution = equilibrate(carbon.dissolvedCalciumMol);
        }
    }
    ctx.co2Bar = solution.atmosphereMol / CarbonMolPerBar;
    carbon.dissolvedMol = solution.dissolvedMol;
    carbon.oceanPH = solution.pH;
    carbon.calciteSaturation = solution.calciteSaturation;
    refreshBoiling();
}

} // namespace derivean::carbon
