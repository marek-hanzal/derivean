#include "glaciology/fn/IceMassBalance.hpp"

#include "astronomy/constant/Sky.hpp"
#include "core/fn/Exact.hpp"
#include "glaciology/constant/Ice.hpp"
#include "ocean/fn/Ocean.hpp"
#include "physics/constant/Water.hpp"
#include "radiation/fn/WaterPhase.hpp"

#include <algorithm>
#include <cmath>
#include <numbers>

namespace derivean::glaciology {
namespace {

// Clausius-Clapeyron snow sublimation (m w.e./yr) over snow albedo 0.80 (Murphy & Koop 2005).
double snowSublimationWeMYr(double kelvin) {
    constexpr double RefEvapAt0C = 0.56; // m/yr open-water Priestley-Taylor demand at 0 C
    constexpr double SnowAlbedoFactor = (1.0 - 0.80) / (1.0 - 0.06);
    constexpr double LatentRatio = 2.45e6 / 2.834e6;
    constexpr double LsOverRvK = 2.834e6 / 461.52;
    const double sub0C = RefEvapAt0C * SnowAlbedoFactor * LatentRatio;
    const double t = std::clamp(kelvin, 100.0, IceMeltingPointK);
    return sub0C * core::exact::exp(LsOverRvK * (1.0 / IceMeltingPointK - 1.0 / t));
}

} // namespace

MassBalanceForcing buildMassBalanceForcing(double co2Bar, double oxygenBar, double surfacePressurePa,
                                           double surfaceKelvin, double tropopauseKelvin,
                                           double refElevationM, double surfaceThermalResponse,
                                           bool hasOcean) {
    const double surfK = std::max(150.0, surfaceKelvin);
    const auto env = radiation::environmentalAirState(
        {co2Bar * 1.0e5, oxygenBar * 1.0e5}, surfacePressurePa, surfK, hasOcean);
    return {
        .surfaceKelvin = surfK,
        .tropopauseKelvin = tropopauseKelvin,
        .lapseKelvinPerM = env.lapseKelvinPerM,
        .refElevationM = refElevationM,
        .surfaceThermalResponse = surfaceThermalResponse,
        .hasOcean = hasOcean,
    };
}

double bedSurfaceTemperatureK(double sinLat, double bedElevationM, double mantleTempK,
                              const MassBalanceForcing& forcing) {
    const double s = std::clamp(sinLat, -1.0, 1.0);
    const double cosLat = std::sqrt(std::max(0.0, 1.0 - s * s));
    const double zonalK = ocean::oceanTemperatureForInsolation(cosLat, forcing.surfaceKelvin);
    const double refK = zonalK + forcing.surfaceThermalResponse * mantleTempK;
    const double altM = bedElevationM - forcing.refElevationM;
    return radiation::airTemperatureAtHeight(refK, forcing.lapseKelvinPerM, altM, forcing.tropopauseKelvin);
}

double iceSurfaceTemperatureK(double bedTempK, double iceThicknessM, const MassBalanceForcing& forcing) {
    return radiation::airTemperatureAtHeight(
        bedTempK, forcing.lapseKelvinPerM, std::max(0.0, iceThicknessM), forcing.tropopauseKelvin);
}

double fallbackPrecipitationMYr(double bedTempK) {
    static const double refSatPa = radiation::saturatedWaterPressurePa(288.0);
    const double satPa = radiation::saturatedWaterPressurePa(std::clamp(bedTempK, 150.0, 288.0));
    return ModernGlobalPrecipMPerYr * std::clamp(satPa / refSatPa, 1.0e-5, 1.0);
}

SurfaceMassBalance evaluateSurfaceMassBalance(double bedTempK, double iceThicknessM, double absSinLat,
                                              double bedPrecipMYr, const MassBalanceForcing& forcing) {
    const double h = std::max(0.0, iceThicknessM);
    const double tIceK = iceSurfaceTemperatureK(bedTempK, h, forcing);

    // Elevation-desert moisture depletion along the ice dome (Cuffey & Paterson 2010 §5.2; Roe 2005).
    double localPrecipWeMYr = std::max(0.0, bedPrecipMYr);
    if (h > 0.0 && localPrecipWeMYr > 0.0 && tIceK < bedTempK) {
        const double esBed = std::max(1.0e-6, radiation::saturatedWaterPressurePa(std::clamp(bedTempK, 150.0, 373.15)));
        const double esIce = radiation::saturatedWaterPressurePa(std::clamp(tIceK, 150.0, 373.15));
        localPrecipWeMYr *= std::clamp(esIce / esBed, 0.01, 1.0);
    }

    // Closed-form annual sinusoidal temperature cycle T(theta) = T_ice + A_s cos(theta)
    // (Peixoto & Oort 1992 Ch. 10 seasonal amplitude; Reeh 1991; Hock 2003).
    constexpr double DaysPerYear = 365.25;
    const double seasonalAmpK = 2.0 + 7.0 * std::clamp(absSinLat, 0.0, 1.0);
    const double dT = tIceK - IceMeltingPointK;
    const double x = dT / seasonalAmpK;

    double snowFrac = 0.0;
    double pddKDays = 0.0;
    if (x <= -1.0) {
        snowFrac = 1.0;
        pddKDays = 0.0;
    } else if (x >= 1.0) {
        snowFrac = 0.0;
        pddKDays = DaysPerYear * dT;
    } else {
        const double theta0 = core::exact::acos(-x);
        snowFrac = 1.0 - theta0 / std::numbers::pi;
        pddKDays = (DaysPerYear / std::numbers::pi)
                 * (dT * theta0 + seasonalAmpK * std::sqrt(std::max(0.0, 1.0 - x * x)));
    }

    const double subWeMYr = snowFrac > 0.0 ? snowFrac * snowSublimationWeMYr(std::min(tIceK, IceMeltingPointK)) : 0.0;
    const double snowAccumWeMYr = std::max(0.0, snowFrac * localPrecipWeMYr - subWeMYr);

    // Positive-degree-day ablation: fresh snow melts first, then bare glacier ice (Hock 2003 Table 2).
    const double pddForSnow = snowAccumWeMYr / DegreeDaySnowMeltMPerDayK;
    double ablationWeMYr = 0.0;
    if (pddKDays <= pddForSnow) {
        ablationWeMYr = pddKDays * DegreeDaySnowMeltMPerDayK;
    } else {
        ablationWeMYr = snowAccumWeMYr + (pddKDays - pddForSnow) * DegreeDayIceMeltMPerDayK;
    }

    // Linearized radiative/sensible melt floor above 0 C so warm greenhouse states ablate stranded ice rapidly.
    if (tIceK > IceMeltingPointK) {
        constexpr double RadSlopeWm2K = 4.0 * radiation::StefanBoltzmann
            * IceMeltingPointK * IceMeltingPointK * IceMeltingPointK;
        const double radMeltWeMYr = (RadSlopeWm2K * (tIceK - IceMeltingPointK) * astronomy::JulianYear)
            / (physics::LiquidEquivalentDensity * IceLatentHeatJkg);
        ablationWeMYr = std::max(ablationWeMYr, radMeltWeMYr);
    }

    const double invRatio = 1.0 / IceToWaterRatio;
    const double accumIce = snowAccumWeMYr * invRatio;
    const double ablatIce = ablationWeMYr * invRatio;
    return {tIceK, accumIce, ablatIce, accumIce - ablatIce};
}

} // namespace derivean::glaciology
