#include "radiation/fn/PlanetClouds.hpp"

#include "physics/constant/Codata.hpp"
#include "physics/constant/Earth.hpp"
#include "radiation/fn/AirThermodynamics.hpp"

#include <algorithm>
#include <cmath>

namespace derivean::radiation::detail {
namespace {

constexpr double MagmaMeltSolidusK = 1500.0; // Primordial silicate solidus (Lebrun et al. 2013)
constexpr double LiquidWaterHeatCapacityJkgK = 4184.0; // UNESCO (1981), credits/planet.md
constexpr double IceHeatCapacityJkgK = 2100.0;
constexpr double WaterGasConstantJkgK = physics::MolarGasConstant / 0.01801528;

double smooth01(double x) {
    const double t = std::clamp(x, 0.0, 1.0);
    return t * t * (3.0 - 2.0 * t);
}

} // namespace

// Convert the well-mixed surface-saturation vapor mass from WaterPhase into the
// hydrostatically condensed tropospheric column mass (precipitable water) along
// the moist adiabat (Pierrehumbert 2010, §2.3.5). In dilute atmospheres (e.g.
// modern Earth) H_v / H_a ~ 0.22-0.28; in nondilute steam atmospheres (f_dry -> 0
// or T >= T_crit) the ratio smoothly approaches 1.
double troposphericVaporKgM2(DryGasColumn dry, double wellMixedVaporKgM2, double surfaceKelvin) {
    if (!(wellMixedVaporKgM2 > 0.0) || !(surfaceKelvin > 0.0) || surfaceKelvin >= WaterCriticalKelvin)
        return std::max(0.0, wellMixedVaporKgM2);
    const auto gas = airColumnGas(dry);
    const double pTotal = physics::Gravity * (gas.dryKgM2 + wellMixedVaporKgM2);
    if (!(pTotal > 0.0) || !std::isfinite(pTotal)) return std::max(0.0, wellMixedVaporKgM2);
    const auto air = airPointThermodynamics(gas, pTotal, surfaceKelvin, wellMixedVaporKgM2);
    const double fDry = std::clamp(1.0 - air.vaporPartialPa / pTotal, 0.0, 1.0);
    const double dlnT_dlnP = std::max(0.0, air.pseudoadiabatKelvinPerM * air.gasConstantJkgK / physics::Gravity);
    const double ccRatio = (air.phaseLatentJkg / (WaterGasConstantJkgK * surfaceKelvin)) * dlnT_dlnP;
    return wellMixedVaporKgM2 / (1.0 + fDry * ccRatio);
}

// Equilibrium Priestley-Taylor / Penman latent-heat fraction s / (s + gamma)
// bounding the share of surface heating that can drive moist convection rather
// than dry sensible heat (Priestley & Taylor 1972; L'Ecuyer et al. 2015).
// Uses exact IAPWS dp_sat/dT via AirThermalBasis (d ln p_sat / d ln T) and
// smoothly joins the nondilute steam fraction (p_v / p_total) as T -> WaterCriticalKelvin
// without dropping to zero or jumping discontinuously at T_crit.
double equilibriumLatentShare(DryGasColumn dry, double vaporKgM2, double surfaceKelvin) {
    if (!(surfaceKelvin > 0.0) || !(vaporKgM2 > 0.0)) return 0.0;
    const auto gas = airColumnGas(dry);
    const double pTotal = physics::Gravity * (gas.dryKgM2 + vaporKgM2);
    if (!(pTotal > 0.0) || !std::isfinite(pTotal)) return 0.0;
    const auto basis = airThermalBasisAt(gas, surfaceKelvin);
    const auto air = airPointThermodynamicsAt(gas, basis, pTotal, surfaceKelvin, vaporKgM2);
    const double steamShare = std::clamp(air.vaporPartialPa / pTotal, 0.0, 1.0);
    double bowen = 0.0;
    if (surfaceKelvin < WaterCriticalKelvin && air.phaseLatentJkg > 0.0 && basis.saturationPressurePa > 0.0) {
        const double s = (basis.saturationPressurePa * basis.saturationLogTemperatureSlope) / surfaceKelvin;
        const double eps = gas.dryGasConstantJkgK / WaterGasConstantJkgK;
        const double gamma = (air.heatCapacityJkgK * pTotal) / std::max(1.0, eps * air.phaseLatentJkg);
        bowen = s / (s + gamma);
    }
    return std::clamp(std::max(bowen, steamShare), 0.0, 1.0);
}

ShortwaveGasColumn shortwaveGasColumn(DryGasColumn dry, double vaporKgM2) {
    static const double nitrogenKgM2 = gasPressures({}, 0.0).totalPa / physics::Gravity;
    return {std::max(0.0, vaporKgM2), std::max(0.0, dry.carbonWeightPa) / physics::Gravity,
            nitrogenKgM2, std::max(0.0, dry.oxygenWeightPa) / physics::Gravity};
}

// Compute insolation-weighted surface cover across 16 latitude bins.
// Surface snow and sea-ice albedo are gated strictly on hasCondensableWater, which
// callers populate solely from actual surface + atmospheric water (never mantle/bound water).
GlobalSurface surfaceCoverAt(const HeatContext& prof, double surfaceKelvin, bool hasCondensableWater) {
    GlobalSurface surf;
    const double meltMagma = smooth01((surfaceKelvin - MagmaMeltSolidusK) / 300.0);
    const double solidMeltKeep = 1.0 - meltMagma;
    // Smooth equator-to-pole contrast (~36 K cold/modern -> ~20 K warm humid; no kink at 288 K).
    const double span = std::fma(smooth01((surfaceKelvin - 270.0) / 100.0), -16.0, 36.0);
    constexpr std::size_t BinsPerBand = HeatContext::AlbedoBins / CloudLatitudeBands;

    for (std::size_t b = 0; b < HeatContext::AlbedoBins; ++b) {
        const std::size_t bandIdx = std::min(CloudLatitudeBands - 1, b / BinsPerBand);
        auto& band = surf.bands[bandIdx];
        const double sinLat = (double(b) + 0.5) / double(HeatContext::AlbedoBins);
        const double cosLatSq = std::max(0.0, 1.0 - sinLat * sinLat);
        // Annual-mean insolation weighting s(φ) = 1 - 0.482 P₂(sin φ) (North 1975).
        const double insolW = 1.241 - 0.723 * sinLat * sinLat;
        const double tBin = surfaceKelvin + span * (cosLatSq - 2.0 / 3.0);
        const double ice = hasCondensableWater ? smooth01((prof.freezeK - tBin) / 10.0) : 0.0;
        const double snow = hasCondensableWater ? smooth01((273.15 - tBin) / 10.0) : 0.0;

        const double binTotalArea = prof.oceanShare[b] + prof.basaltShare[b] + prof.felsicShare[b] + prof.magmaShare[b];
        const double oceanArea = prof.oceanShare[b] * solidMeltKeep;
        const double basaltArea = prof.basaltShare[b] * solidMeltKeep;
        const double felsicArea = prof.felsicShare[b] * solidMeltKeep;
        const double magmaArea = std::max(0.0, binTotalArea - (oceanArea + basaltArea + felsicArea));

        const double openSea = oceanArea * (1.0 - ice);
        const double seaIce = oceanArea * ice;
        const double bareBasalt = basaltArea * (1.0 - snow);
        const double bareFelsic = felsicArea * (1.0 - snow);
        const double landSnow = (basaltArea + felsicArea) * snow;

        band.areaShare += binTotalArea;
        band.solarWeight += insolW * binTotalArea;
        band.solar[ShortwaveOceanIndex] += insolW * openSea;
        band.solar[ShortwaveSeaIceIndex] += insolW * seaIce;
        band.solar[ShortwaveSnowIndex] += insolW * landSnow;
        band.solar[ShortwaveBasaltIndex] += insolW * bareBasalt;
        band.solar[ShortwaveFelsicIndex] += insolW * bareFelsic;
        band.solar[ShortwaveMagmaIndex] += insolW * magmaArea;
        band.openSeaArea += openSea;
        band.openSeaSolar += insolW * openSea;
        band.meanSeaKelvin += openSea * std::max(prof.freezeK, tBin);
    }

    for (auto& band : surf.bands) {
        if (band.openSeaArea > 0.0) band.meanSeaKelvin /= band.openSeaArea;
        surf.totalSolarWeight += band.solarWeight;
        for (std::size_t g = 0; g < ShortwaveGroundAlbedo.size(); ++g)
            surf.totalSolar[g] += band.solar[g];
    }
    return surf;
}

double dotCover(const ShortwaveCover& a, const ShortwaveCover& b) {
    double sum = 0.0;
    for (std::size_t i = 0; i < a.size(); ++i) sum += a[i] * b[i];
    return sum;
}

void addCloudStock(GeologicalCloud& stock, std::size_t band, const CloudColumn& cloud, double areaShare) {
    const double liquid = areaShare * cloud.liquidKgM2;
    const double ice = areaShare * cloud.iceKgM2;
    stock.liquidKgM2[band] += liquid;
    stock.iceKgM2[band] += ice;
    stock.enthalpyJm2 += liquid * LiquidWaterHeatCapacityJkgK * cloud.liquidMeanKelvin +
        ice * (LiquidWaterHeatCapacityJkgK * WaterTripleKelvin - IceFusionJkg +
               IceHeatCapacityJkgK * (cloud.iceMeanKelvin - WaterTripleKelvin));
}

} // namespace derivean::radiation::detail
