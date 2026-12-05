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

constexpr double MeanObliquityRad = 23.320556 * (std::numbers::pi / 180.0);
constexpr double SolarConstantRefWm2 = 1361.0;

// Daily summer-solstice TOA insolation at |lat| in hemisphere `hemiSign` (Berger 1978, Eqs. 1-6).
double localSummerSolsticeWm2(double absSinLat, double oblRad, double ecc, double hemiESinVarpi) {
    const double sinPhi = std::clamp(absSinLat, 0.0, 1.0);
    const double cosPhi = std::sqrt(std::max(0.0, 1.0 - sinPhi * sinPhi));
    const double sinEps = core::exact::sin(oblRad);
    const double cosEps = core::exact::cos(oblRad);
    const double cosH0 = std::clamp(-(sinPhi * sinEps) / std::max(1.0e-12, cosPhi * cosEps), -1.0, 1.0);
    const double h0 = core::exact::acos(cosH0);
    const double sinH0 = std::sqrt(std::max(0.0, 1.0 - cosH0 * cosH0));
    const double oneMinusE2 = std::max(0.5, 1.0 - ecc * ecc);
    const double invR = (1.0 + hemiESinVarpi) / oneMinusE2;
    return (SolarConstantRefWm2 / std::numbers::pi) * (invR * invR)
         * (h0 * sinPhi * sinEps + cosPhi * cosEps * sinH0);
}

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
                                           bool hasOcean, double obliquityRad, double eccentricity,
                                           double precessionPhaseRad) {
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
        .obliquityRad = std::clamp(obliquityRad, 0.1, 1.2),
        .eccentricity = std::clamp(eccentricity, 0.0, 0.2),
        .precessionPhaseRad = precessionPhaseRad,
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

SurfaceMassBalance evaluateSurfaceMassBalance(double bedTempK, double iceThicknessM, double sinLat,
                                              double bedPrecipMYr, const MassBalanceForcing& forcing) {
    const double h = std::max(0.0, iceThicknessM);
    const double sLat = std::clamp(sinLat, -1.0, 1.0);
    const double absSinLat = std::abs(sLat);
    const double hemiSign = sLat >= 0.0 ? 1.0 : -1.0;

    // Seasonal/regional Milankovitch orbital forcing (Berger 1978; North 1975; Huybers 2006; Hock 2003):
    // 1) Obliquity redistributes annual-mean insolation along P_2(sin phi) = 0.5*(3 sin^2 phi - 1)
    //    with identically zero global spherical mean, and scales seasonal amplitude as sin(eps)/sin(eps_0).
    // 2) Climatic precession (hemi * e * sin varpi) modulates local summer peak amplitude and
    //    summer-solstice radiative melt in opposite phase across hemispheres without altering global TOA.
    const double obl = forcing.obliquityRad;
    const double ecc = forcing.eccentricity;
    const bool hasOrbitalPert = (obl != MeanObliquityRad) || (ecc > 0.0);
    double dTOblMeanK = 0.0;
    double oblAmpScale = 1.0;
    double hemiESinVarpi = 0.0;
    double dInsolSummerWm2 = 0.0;
    if (hasOrbitalPert) {
        static const double sinEps0 = core::exact::sin(MeanObliquityRad);
        static const double cosEps0 = core::exact::cos(MeanObliquityRad);
        static const double s2Ref = -0.3125 * (3.0 * cosEps0 * cosEps0 - 1.0);
        const double sinEps = core::exact::sin(obl);
        const double cosEps = core::exact::cos(obl);
        const double s2 = -0.3125 * (3.0 * cosEps * cosEps - 1.0);
        const double p2 = 0.5 * (3.0 * sLat * sLat - 1.0);
        // Zero-global-mean P_2 latitudinal redistribution (North 1975: Q_abs = 238.2, B = 1.90 W/(m^2 K)).
        dTOblMeanK = (238.2 * (s2 - s2Ref) / 1.90) * p2;
        oblAmpScale = std::clamp(sinEps / std::max(1.0e-6, sinEps0), 0.5, 1.6);
        hemiESinVarpi = hemiSign * ecc * core::exact::sin(forcing.precessionPhaseRad);
        dInsolSummerWm2 = localSummerSolsticeWm2(absSinLat, obl, ecc, hemiESinVarpi)
                        - localSummerSolsticeWm2(absSinLat, MeanObliquityRad, 0.0, 0.0);
    }

    const double tIceK = iceSurfaceTemperatureK(bedTempK + dTOblMeanK, h, forcing);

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
    const double baseAmpK = 2.0 + 7.0 * absSinLat;
    const double seasonalAmpK = std::max(0.5, baseAmpK * oblAmpScale * std::clamp(1.0 + 3.5 * hemiESinVarpi, 0.5, 1.6));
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

    // Radiation-enhanced summer melt from local orbital summer-solstice shortwave anomaly
    // (Hock 2003 Eq. 5; Cuffey & Paterson 2010 Ch. 5: melting glacier surface albedo ~0.45).
    if (hasOrbitalPert && dInsolSummerWm2 != 0.0) {
        const double meltSeasonFrac = std::clamp(1.0 - snowFrac, 0.0, 1.0);
        const double nearMeltGate = std::clamp((tIceK + seasonalAmpK - (IceMeltingPointK - 4.0)) / 6.0, 0.0, 1.0);
        const double effFrac = std::max(meltSeasonFrac, 0.25 * nearMeltGate);
        if (effFrac > 0.0) {
            constexpr double MeltingSurfaceAbsorptivity = 0.55; // 1 - 0.45 (Cuffey & Paterson 2010 Table 5.2)
            const double radAnomWeMYr = (MeltingSurfaceAbsorptivity * dInsolSummerWm2 * effFrac * astronomy::JulianYear)
                / (physics::LiquidEquivalentDensity * IceLatentHeatJkg);
            ablationWeMYr = std::max(0.0, ablationWeMYr + radAnomWeMYr);
        }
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
