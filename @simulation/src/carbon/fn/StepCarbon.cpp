#include "carbon/fn/Carbon.hpp"
#include "carbon/fn/CarbonInternal.hpp"

#include "carbon/fn/CarbonChemistry.hpp"
#include "carbon/fn/CarbonWeathering.hpp"
#include "core/fn/Exact.hpp"
#include "core/fn/RootFind.hpp"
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
                std::span<const tectonics::SurfaceExchange> stepExchange,
                double outgassedMol, std::span<const float> iceThicknessM,
                bool snowballDeglaciation, double* precipitatedCarbonateMolOut) {
    if (precipitatedCarbonateMolOut) *precipitatedCarbonateMolOut = 0.0;
    auto& carbon = ctx.carbon;
    const double addedOutgas = std::max(0.0, outgassedMol);
    if (carbon.inventoryMol <= 0.0) {
        if (addedOutgas > 0.0) addAtmosphericCarbon(ctx, addedOutgas);
        return;
    }

    stepUreyDecarbonation(ctx, dtYears);

    double mobile = atmosphericCarbonMol(ctx.view()) + carbon.dissolvedMol;
    const double steam = ctx.vaporWaterM3 * physics::LiquidEquivalentDensity / CarbonPlanetArea;
    const double oxygenWeight = ctx.oxygenBar * CarbonPaPerBar;
    const double marineWater = std::max(0.0, ctx.ocean.surfaceWater - ctx.hydrology.freshwaterVolume);
    const double waterKg = marineWater * physics::LiquidEquivalentDensity;

    // Sea-ice cover gating air-sea CO₂ exchange (Budyko 1969; Maykut 1982; Abbot et al. 2011).
    const double seaIceFrac = waterKg > 0.0 ? estimateSeaIceFraction(ctx.view()) : 0.0;
    constexpr double SnowballLeadFraction = 0.01;
    constexpr double WaterbeltTransitionBand = 0.05;
    const double openSeaFrac = std::max(0.0, 1.0 - seaIceFrac);
    const double lidT = std::clamp((openSeaFrac - SnowballLeadFraction) / WaterbeltTransitionBand, 0.0, 1.0);
    const double lidOpen = lidT * lidT * (3.0 - 2.0 * lidT);

    const auto refreshBoiling = [&] {
        const auto boiling = radiation::surfaceBoilingPoint(
            {ctx.co2Bar * CarbonPaPerBar, ctx.oxygenBar * CarbonPaPerBar},
            ctx.vaporWaterM3 * (physics::LiquidEquivalentDensity / CarbonPlanetArea));
        ctx.surfacePressurePa = boiling.surfacePressurePa;
        ctx.boilingKelvin = boiling.boilingKelvin;
    };
    if (waterKg > 0.0 && lidOpen <= 0.0) {
        if (addedOutgas > 0.0) addAtmosphericCarbon(ctx, addedOutgas);
        else refreshBoiling();
        return;
    }

    // Whole-ocean air-sea CO₂ gas exchange timescale (~1 kyr; Wanninkhof 2014; Broecker & Peng 1982).
    constexpr double InvAirSeaExchangeTauYr = 1.0 / 1000.0;
    double currentDissMol = carbon.dissolvedMol;
    const auto makeOcean = [&](double tempK) {
        return oceanCarbonEquilibrium(waterKg, tempK, ctx.ocean.salinity, oxygenWeight, steam);
    };
    double stepTempK = ctx.climate.surfaceKelvin;
    auto ocean = makeOcean(stepTempK);
    const auto equilibrateAt = [&](const OceanCarbonEquilibrium& oc, double mob, double ca,
                                   double calciteDelta, double gasRelax) {
        const auto eq = equilibrateOceanCarbon(oc, mob, 2.0 * ca, ca);
        if (!(waterKg > 0.0 && lidOpen < 1.0)) return eq;
        // Under partial sea-ice cover, relax DIC exponentially in dt * lidOpen toward equilibrium
        // (step-size invariant: 1 step of dt == 2 steps of dt/2) and recompute closed-ocean speciation.
        const double closedDic = std::clamp(currentDissMol - calciteDelta, 0.0, mob);
        const double actualDic = std::clamp(std::lerp(closedDic, eq.dissolvedMol, gasRelax), 0.0, mob);
        return speciateOceanCarbon(oc, actualDic, 2.0 * ca, ca, std::max(0.0, mob - actualDic));
    };
    CarbonSolution solution{};
    const double carbStartMol = carbon.carbonateMol + carbon.buriedCarbonateMol;
    if (dtYears > 0.0 && ocean.solutionKg > 0.0
        && (carbon.silicateCalciumMol > 0.0 || carbon.carbonateMol > 0.0
            || carbon.buriedCarbonateMol > 0.0 || carbon.dissolvedCalciumMol > 0.0 || addedOutgas > 0.0)) {
        // Implicit backward-Euler substepping (<= 500 kyr) coupling volcanic CO₂, silicate weathering
        // (Walker et al. 1981; Krissansen-Totton et al. 2018), kinetic calcite precipitation (Zhong &
        // Mucci 1989; Hoffman et al. 1998 cap carbonates), and radiative CO₂-T feedback.
        constexpr double MaxCarbonSubstepYears = 5.0e5;
        constexpr double CalcitePrecipOrder = 1.9;
        constexpr double InvOceanCarbonateTau = 1.0 / 1.0e5; // Broecker & Peng (1982)
        constexpr double CarbonateHalfMassAgeYr = 150.0e6;   // Veizer & Jansen (1985); Berner (2004)
        constexpr double ExhumationTauYr = CarbonateHalfMassAgeYr / std::numbers::ln2;
        constexpr double BurialTauYr = 0.25 * ExhumationTauYr;
        const double precipRateScale = snowballDeglaciation ? 5.0 : 1.0;
        const int substeps = std::clamp(int(std::ceil(dtYears / MaxCarbonSubstepYears)), 1, 8);
        const double subDt = dtYears / double(substeps);
        const double effSubDt = subDt * lidOpen;
        const double subGasRelax = lidOpen < 1.0
            ? std::clamp(-core::exact::expm1(-effSubDt * InvAirSeaExchangeTauYr), 0.0, 1.0)
            : 1.0;
        const double outgasSub = addedOutgas / double(substeps);
        const double initialCo2Bar = std::max(1.0e-7, ctx.co2Bar);
        const double maxTempK = std::min(radiation::WaterCriticalKelvin - 1.0, std::max({280.0, ctx.climate.surfaceKelvin, ctx.boilingKelvin}));
        const auto tempForAtmMol = [&](double atmMol) {
            const double curCo2Bar = std::max(1.0e-7, atmMol / CarbonMolPerBar);
            const double dT = std::clamp(5.35 * 0.8 * core::exact::log(curCo2Bar / initialCo2Bar), -40.0, 40.0);
            return std::clamp(ctx.climate.surfaceKelvin + dT, 200.0, maxTempK);
        };
        const auto iceSpan = snowballDeglaciation ? std::span<const float>{} : iceThicknessM;
        const CarbonWeatheringCache weatheringCache = carbon.silicateCalciumMol > 0.0
            && (mobile > 0.0 || addedOutgas > 0.0 || ctx.ridgeMagmaKm3Yr > 0.0)
            ? prepareCarbonWeathering(ctx.view(), workers, stepExchange, dtYears, iceSpan, snowballDeglaciation ? 4.0 : 1.0)
            : CarbonWeatheringCache{};
        std::vector<double> marineStocks(weatheringCache.marineCells.size(), 0.0);
        for (size_t i = 0; i < weatheringCache.marineCells.size(); ++i)
            marineStocks[i] = weatheringCache.marineCells[i].initialStockMol;
        struct SubstepEval {
            double extent{}, mobEnd{}, caEnd{}, tempEnd{}, carbonPa{}, oceanPH{};
            CarbonSolution solEnd{};
            CarbonWeatheringStep wStep{};
        };
        for (int step = 0; step < substeps; ++step) {
            if (step > 0 && mobile > 0.0) {
                stepTempK = tempForAtmMol(solution.atmosphereMol);
                ocean = makeOcean(stepTempK);
            }
            const double mobIn = mobile + outgasSub;
            const auto evalCandidate = [&](double w) -> SubstepEval {
                const double caIn = carbon.dissolvedCalciumMol + w;
                const auto solPre = equilibrateAt(ocean, mobIn, caIn, 0.0, subGasRelax);
                const double closedDic = waterKg > 0.0 ? std::clamp(currentDissMol, 0.0, mobIn) : -1.0;
                const double eqExt = calciteExtent(ocean, solPre, mobIn, caIn, carbon.carbonateMol, closedDic, subGasRelax);
                double ext = 0.0;
                if (eqExt > 0.0) {
                    const double exc = std::max(0.0, solPre.calciteSaturation - 1.0);
                    ext = eqExt * std::clamp(-core::exact::expm1(-effSubDt * InvOceanCarbonateTau * precipRateScale * core::exact::pow(exc, CalcitePrecipOrder)), 0.0, 1.0);
                } else if (eqExt < 0.0 && openSeaFrac > 0.0) {
                    const double und = std::max(0.0, 1.0 - solPre.calciteSaturation);
                    ext = eqExt * std::clamp(-core::exact::expm1(-effSubDt * InvOceanCarbonateTau * und * openSeaFrac), 0.0, 1.0);
                }
                const double mobEnd = mobIn - ext, caEnd = caIn - ext;
                const auto solEnd = (ext != 0.0) ? equilibrateAt(ocean, mobEnd, caEnd, ext, subGasRelax) : solPre;
                const double tempEnd = (mobEnd > 0.0) ? tempForAtmMol(solEnd.atmosphereMol) : stepTempK;
                CarbonWeatheringStep wStep{};
                double trialCarbonPa = 0.0, trialPh = std::numeric_limits<double>::quiet_NaN();
                if (weatheringCache.valid && carbon.silicateCalciumMol > 0.0) {
                    const auto p = mobEnd > 0.0
                        ? radiation::gasPressures({solEnd.atmosphereMol * CarbonPaPerBar / CarbonMolPerBar, oxygenWeight}, steam)
                        : radiation::GasPressures{};
                    trialCarbonPa = mobEnd > 0.0 ? p.carbonPa : 0.0;
                    trialPh = mobEnd > 0.0 ? solEnd.pH : std::numeric_limits<double>::quiet_NaN();
                    // Pure read-only spatial evaluation during root-finder trials (commit-only debit below).
                    wStep = stepCarbonWeatheringSpatial(weatheringCache, marineStocks, trialCarbonPa, trialPh,
                        effSubDt, tempEnd - ctx.climate.surfaceKelvin, nullptr, workers);
                }
                return {ext, mobEnd, caEnd, tempEnd, trialCarbonPa, trialPh, solEnd, wStep};
            };
            // Net Urey reaction CaSiO3 + CO2 -> CaCO3 + SiO2 consumes at most 1 mol C per mol Ca.
            const double wMax = weatheringCache.valid ? std::min(carbon.silicateCalciumMol, mobIn) : 0.0;
            double weathered = 0.0;
            SubstepEval chosen = evalCandidate(0.0);
            if (wMax > 0.0) {
                const double w0 = chosen.wStep.landMol + chosen.wStep.marineMol;
                if (w0 > 0.0) {
                    double lastW = -1.0;
                    SubstepEval lastEv{};
                    const auto res = [&](double w) {
                        lastEv = evalCandidate(w); lastW = w;
                        return (lastEv.wStep.landMol + lastEv.wStep.marineMol) - w;
                    };
                    double lo = 0.0, fLo = w0, hi = std::min(wMax, w0), fHi = res(hi);
                    while (fHi > 0.0 && hi < wMax) { lo = hi; fLo = fHi; hi = std::min(wMax, 2.0 * hi); fHi = res(hi); }
                    weathered = (fHi >= 0.0) ? hi : core::illinoisRoot(lo, hi, fLo, fHi, res, 32, std::max(1.0e-12 * hi, 1.0));
                    chosen = (weathered == lastW) ? lastEv : evalCandidate(weathered);
                }
            }
            const double cations = chosen.wStep.landMol + chosen.wStep.marineMol;
            carbon.silicateCalciumMol -= weathered; carbon.dissolvedCalciumMol = chosen.caEnd;
            carbon.carbonateMol += chosen.extent; mobile = chosen.mobEnd;
            currentDissMol = chosen.solEnd.dissolvedMol;
            if (weatheringCache.valid) {
                carbon.reactiveSeafloorCaMol = commitMarineWeatheringStep(
                    weatheringCache, marineStocks, chosen.carbonPa, chosen.oceanPH, effSubDt,
                    chosen.tempEnd - ctx.climate.surfaceKelvin, weathered, cations, carbon.silicateCalciumMol, workers);
            }
            solution = chosen.solEnd; stepTempK = chosen.tempEnd;
            const double totalCarbPool = carbon.carbonateMol + carbon.buriedCarbonateMol;
            if (totalCarbPool > 0.0 && ctx.felsicMaturity > 0.0) {
                const double kBury = ctx.felsicMaturity / BurialTauYr, kExhume = ctx.felsicMaturity / ExhumationTauYr;
                const double kSum = kBury + kExhume, eqBuried = totalCarbPool * (kBury / kSum);
                carbon.buriedCarbonateMol = std::clamp(eqBuried + (carbon.buriedCarbonateMol - eqBuried) * core::exact::exp(-effSubDt * kSum), 0.0, totalCarbPool);
                carbon.carbonateMol = totalCarbPool - carbon.buriedCarbonateMol;
            }
        }
        if (weatheringCache.valid && weatheringCache.gridCells > 0)
            commitReactiveSeafloorCellStocks(ctx, weatheringCache, marineStocks);
        if (precipitatedCarbonateMolOut)
            *precipitatedCarbonateMolOut = std::max(0.0, (carbon.carbonateMol + carbon.buriedCarbonateMol) - carbStartMol);
    } else {
        // Timeless (dt == 0) or non-reactive call: equilibrate gas-aqueous speciation (CO2 <-> DIC/pH)
        // only; mineral calcite precipitation/dissolution is strictly 0 in the dt -> 0+ kinetic limit
        // (Zeebe & Westbroek 2003). Under partial ice, gas exchange relaxes continuously in dt * lidOpen.
        if (addedOutgas > 0.0) mobile += addedOutgas;
        const double gasRelax = (dtYears > 0.0 && lidOpen < 1.0)
            ? std::clamp(-core::exact::expm1(-dtYears * lidOpen * InvAirSeaExchangeTauYr), 0.0, 1.0)
            : (lidOpen >= 1.0 ? 1.0 : 0.0);
        solution = equilibrateAt(ocean, mobile, carbon.dissolvedCalciumMol, 0.0, gasRelax);
    }
    ctx.co2Bar = solution.atmosphereMol / CarbonMolPerBar;
    carbon.dissolvedMol = solution.dissolvedMol;
    carbon.oceanPH = solution.pH;
    carbon.calciteSaturation = solution.calciteSaturation;
    refreshBoiling();
}

} // namespace derivean::carbon
