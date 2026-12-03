// Global latitude-banded cloud preparation and coupled SW+LW radiative evaluation
// share one 4-band surface geometry and hydrostatic column state (382 lines).
#include "sphere/fn/PlanetClouds.hpp"

#include "physics/constant/Codata.hpp"
#include "physics/constant/Earth.hpp"
#include "sphere/fn/AirThermodynamics.hpp"
#include "sphere/fn/PlanetRadiation.hpp"

#include <algorithm>
#include <cmath>
#include <numeric>

namespace derivean::sim {
namespace {

constexpr double TripleKelvin = WaterTripleKelvin;
constexpr double LiquidWaterHeatCapacityJkgK = 4184.0; // UNESCO (1981), credits/planet.md
constexpr double IceHeatCapacityJkgK = 2100.0;
constexpr double WaterGasConstantJkgK = physics::MolarGasConstant / 0.01801528;

double smooth01(double x) {
    const double t = std::clamp(x, 0.0, 1.0);
    return t * t * (3.0 - 2.0 * t);
}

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

struct BandSurface {
    double areaShare{};
    double solarWeight{}; // sum of insolW * areaShare over this latitude band
    ShortwaveCover solar{}; // insolation-weighted cover per global m²
    double openSeaArea{};
    double openSeaSolar{};
    double meanSeaKelvin{};
};

struct GlobalSurface {
    std::array<BandSurface, CloudLatitudeBands> bands{};
    ShortwaveCover totalSolar{};
    double totalSolarWeight{};
};

// Compute insolation-weighted surface cover across 16 latitude bins.
// Surface snow and sea-ice albedo are gated strictly on hasCondensableWater, which
// callers populate solely from actual surface + atmospheric water (never mantle/bound water).
GlobalSurface surfaceCoverAt(const PlanetHeatContext& prof, double surfaceKelvin, bool hasCondensableWater) {
    GlobalSurface surf;
    const double meltMagma = smooth01((surfaceKelvin - PrimordialSolidusK) / 300.0);
    const double solidMeltKeep = 1.0 - meltMagma;
    // Smooth equator-to-pole contrast (~36 K cold/modern -> ~20 K warm humid; no kink at 288 K).
    const double span = std::fma(smooth01((surfaceKelvin - 270.0) / 100.0), -16.0, 36.0);
    constexpr std::size_t BinsPerBand = PlanetHeatContext::AlbedoBins / CloudLatitudeBands;

    for (std::size_t b = 0; b < PlanetHeatContext::AlbedoBins; ++b) {
        const std::size_t bandIdx = std::min(CloudLatitudeBands - 1, b / BinsPerBand);
        auto& band = surf.bands[bandIdx];
        const double sinLat = (double(b) + 0.5) / double(PlanetHeatContext::AlbedoBins);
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
        ice * (LiquidWaterHeatCapacityJkgK * TripleKelvin - IceFusionJkg +
               IceHeatCapacityJkgK * (cloud.iceMeanKelvin - TripleKelvin));
}

thread_local RadiativeBenchmarkOverride tlsRadiativeOverride{};

} // namespace

ScopedRadiativeOverride::ScopedRadiativeOverride(RadiativeBenchmarkOverride next)
    : previous_(tlsRadiativeOverride) {
    tlsRadiativeOverride = next;
}

ScopedRadiativeOverride::~ScopedRadiativeOverride() {
    tlsRadiativeOverride = previous_;
}

PlanetClouds preparePlanetClouds(const PlanetHeatContext& context, DryGasColumn dry,
                                 double vaporKgM2, double surfaceKelvin,
                                 double incidentWm2, double interiorWm2,
                                 bool hasCondensableWater) {
    PlanetClouds result;
    if (tlsRadiativeOverride.disableClouds) return result;
    if (!hasCondensableWater || !(vaporKgM2 > 0.0) || !(surfaceKelvin > 0.0) || !std::isfinite(vaporKgM2 + surfaceKelvin))
        return result;

    const auto surf = surfaceCoverAt(context, surfaceKelvin, hasCondensableWater);
    if (!(surf.totalSolarWeight > 0.0)) return result;

    const double columnVaporKgM2 = troposphericVaporKgM2(dry, vaporKgM2, surfaceKelvin);
    if (!(columnVaporKgM2 > 0.0)) return result;
    const auto totalGas = shortwaveGasColumn(dry, columnVaporKgM2);
    const auto clear = shortwaveAtmosphere(totalGas, surfaceKelvin);
    const double latentShare = equilibriumLatentShare(dry, columnVaporKgM2, surfaceKelvin);

    ShortwaveCover clearAbs{};
    ShortwaveCover groundAbs{};
    for (std::size_t g = 0; g < ShortwaveGroundAlbedo.size(); ++g) {
        clearAbs[g] = 1.0 - clear.reflected(ShortwaveGroundAlbedo[g]);
        groundAbs[g] = clear.groundAbsorbed(ShortwaveGroundAlbedo[g]);
    }
    const double clearAbsorbedFrac = dotCover(surf.totalSolar, clearAbs) / surf.totalSolarWeight;
    const double skin = radiativeSkinKelvin(incidentWm2 * clearAbsorbedFrac);

    double warmestSeaKelvin = 0.0;
    for (std::size_t i = 0; i < CloudLatitudeBands; ++i) {
        if (surf.bands[i].openSeaArea > 0.0) {
            result.bands[i].seaKelvin = surf.bands[i].meanSeaKelvin;
            warmestSeaKelvin = std::max(warmestSeaKelvin, surf.bands[i].meanSeaKelvin);
        }
    }

    const double invTotalSolar = 1.0 / surf.totalSolarWeight;
    const GasPressures surfPressure = gasPressures(dry, columnVaporKgM2);
    const double dryPressureShare = surfPressure.totalPa > 0.0
        ? std::clamp(1.0 - surfPressure.vaporPa / surfPressure.totalPa, 0.0, 1.0)
        : 0.0;
    bool hasDryBandCache = false;
    double cachedDryPower = 0.0;
    CloudColumn cachedDryDeep{};
    PreparedCloudOptics cachedDryOptics{};
    for (std::size_t i = 0; i < CloudLatitudeBands; ++i) {
        const auto& band = surf.bands[i];
        if (!(band.areaShare > 0.0)) continue;
        const double openSeaFrac = std::clamp(band.openSeaArea / band.areaShare, 0.0, 1.0);
        // Surface heating plus dilute marine tropospheric radiative-convective
        // forcing (L'Ecuyer et al. 2015; Wolf & Toon 2015): reduces strictly to
        // ground shortwave + interior heat in steam-dominated (f_dry -> 0) and
        // dry/frozen (openSeaFrac -> 0) regimes.
        const double groundSolarWm2 = incidentWm2 * (dotCover(band.solar, groundAbs) * invTotalSolar) / band.areaShare;
        const double clearSolarWm2 = incidentWm2 * (dotCover(band.solar, clearAbs) * invTotalSolar) / band.areaShare;
        const double marineAtmShare = openSeaFrac * dryPressureShare;
        const double radiativeSolarWm2 = std::fma(marineAtmShare, clearSolarWm2 - groundSolarWm2, groundSolarWm2);
        const double power = std::max(0.0, interiorWm2 + radiativeSolarWm2);
        auto& paths = result.bands[i];
        const bool reuseDryBand = hasDryBandCache && openSeaFrac == 0.0
            && std::abs(power - cachedDryPower) <= 1.0e-3 * std::max(1.0, power);
        if (reuseDryBand) {
            paths.deep = cachedDryDeep;
        } else {
            const double wetSatPa = (openSeaFrac > 0.0 && paths.seaKelvin > 0.0 && paths.seaKelvin < WaterCriticalKelvin)
                ? saturatedWaterPressurePa(paths.seaKelvin) : 0.0;
            paths.deep = cloudColumn(dry, columnVaporKgM2, surfaceKelvin, skin, power, openSeaFrac, wetSatPa);
        }
        const auto& deep = paths.deep;
        const double mass = deep.liquidKgM2 + deep.iceKgM2;
        if (mass > 0.0) {
            // Detrained stratiform/anvil cloud deck (Zuidema et al. 2005 0.15 kg/m²
            // path envelope; calibrated convective conversion timescale 470 s, cf.
            // Sundqvist 1988 ~500 s). Thin sub-envelope clouds (e.g. cold Snowball ice
            // clouds) keep their direct CloudColumn mass and settling rate.
            constexpr double StratiformPathKgM2 = 0.15;
            constexpr double ConversionSeconds = 470.0;
            const double deckMass = std::min(mass, StratiformPathKgM2);
            const double massScale = deckMass / mass;
            // WaterPhase.cpp returns sublimation heat (L_v + L_f) below TripleKelvin;
            // clamp to TripleKelvin before adding explicit ice fusion so latent heat stays
            // continuous across 273.16 K without double-counting IceFusionJkg.
            const double latent = waterVaporisationHeat(std::max(deep.topKelvin, TripleKelvin))
                + IceFusionJkg * (deep.iceKgM2 / mass);
            const double coreSettlingPower = latent * deep.peakSettlingKgM2s;
            const double anvilSettlingPower = latent * (deckMass / ConversionSeconds);
            const double settlingPower = std::min(coreSettlingPower, anvilSettlingPower);
            const double latentPower = power * latentShare;
            paths.deepCover = settlingPower > latentPower ? latentPower / settlingPower : 1.0;
            CloudColumn deck = deep;
            deck.liquidKgM2 *= massScale;
            deck.iceKgM2 *= massScale;
            addCloudStock(result.stock, i, deck, band.areaShare * paths.deepCover);
            paths.deepOptics = reuseDryBand
                ? cachedDryOptics
                : prepareCloudOptics(deep.above, deep.topKelvin,
                                     deck.liquidKgM2, deck.iceKgM2,
                                     deep.liquidRadiusM, deep.iceRadiusM);
        }
        if (openSeaFrac == 0.0 && !reuseDryBand) {
            hasDryBandCache = true;
            cachedDryPower = power;
            cachedDryDeep = paths.deep;
            cachedDryOptics = paths.deepOptics;
        }
        if (band.openSeaArea > 0.0 && paths.deepCover < 1.0) {
            paths.marine = marineCloud(dry, columnVaporKgM2, paths.seaKelvin, warmestSeaKelvin, skin, 1.0);
            // Shallow marine stratocumulus occupies the open-sea fraction left by deep cloud.
            paths.marine.cover *= 1.0 - paths.deepCover;
            if (paths.marine.cover > 0.0) {
                addCloudStock(result.stock, i, paths.marine.column, band.openSeaArea * paths.marine.cover);
                paths.marineOptics = prepareCloudOptics(paths.marine.column.above, paths.marine.column.topKelvin,
                                                        paths.marine.column.liquidKgM2, paths.marine.column.iceKgM2,
                                                        paths.marine.column.liquidRadiusM, paths.marine.column.iceRadiusM);
            }
        }
    }

    // Close the finite atmospheric water inventory if summed band condensate exceeds columnVaporKgM2.
    const double mass = result.stock.massKgM2();
    if (mass > columnVaporKgM2) {
        const double scale = columnVaporKgM2 / mass;
        for (std::size_t i = 0; i < CloudLatitudeBands; ++i) {
            result.bands[i].deepCover *= scale;
            result.bands[i].marine.cover *= scale;
            result.stock.liquidKgM2[i] *= scale;
            result.stock.iceKgM2[i] *= scale;
        }
        result.stock.enthalpyJm2 *= scale;
    }
    return result;
}

PlanetRadiativeState evaluatePlanetRadiationBlended(const PlanetHeatContext& context,
                                                    const PlanetClouds& cloudsLo,
                                                    const PlanetClouds& cloudsHi, double blendWeight,
                                                    DryGasColumn dry, double vaporKgM2, double liquidKgM2,
                                                    double surfaceKelvin, double incidentWm2,
                                                    bool hasCondensableWater) {
    const auto surf = surfaceCoverAt(context, surfaceKelvin, hasCondensableWater);
    const double columnVaporKgM2 = troposphericVaporKgM2(dry, vaporKgM2, surfaceKelvin);
    const auto totalGas = shortwaveGasColumn(dry, columnVaporKgM2);
    const auto clear = shortwaveAtmosphere(totalGas, surfaceKelvin);

    ShortwaveCover clearRefl{};
    for (std::size_t g = 0; g < ShortwaveGroundAlbedo.size(); ++g)
        clearRefl[g] = clear.reflected(ShortwaveGroundAlbedo[g]);

    const double invTotalSolar = surf.totalSolarWeight > 0.0 ? 1.0 / surf.totalSolarWeight : 0.0;
    const double clearAlbedo = surf.totalSolarWeight > 0.0
        ? dotCover(surf.totalSolar, clearRefl) * invTotalSolar
        : clear.reflected(ShortwaveGroundAlbedo[ShortwaveBasaltIndex]);
    const double clearAbsorbedFrac = 1.0 - clearAlbedo;

    const auto cloudSwDeltaFor = [&](const PlanetClouds& clouds) {
        double deltaAbs = 0.0;
        if (clouds.stock.massKgM2() > 0.0 && surf.totalSolarWeight > 0.0) {
            // Patchy-cloud insolation weighting (Windsor et al. 2023, Eq. 3).
            for (std::size_t i = 0; i < CloudLatitudeBands; ++i) {
                const auto& paths = clouds.bands[i];
                const auto& band = surf.bands[i];
                if (paths.deepCover > 0.0 && paths.deepOptics.active) {
                    const auto dRefl = cloudReflectedDelta(paths.deepOptics, clear);
                    deltaAbs -= paths.deepCover * (dotCover(band.solar, dRefl) * invTotalSolar);
                }
                if (paths.marine.cover > 0.0 && paths.marineOptics.active && band.openSeaSolar > 0.0) {
                    const double dRefl = cloudReflectedDeltaAt(paths.marineOptics, clear, ShortwaveOceanIndex);
                    deltaAbs -= paths.marine.cover * (band.openSeaSolar * invTotalSolar) * dRefl;
                }
            }
        }
        return deltaAbs;
    };

    const RadiativeBenchmarkOverride overrideCfg = tlsRadiativeOverride;
    const double w = std::clamp(blendWeight, 0.0, 1.0);
    const bool hasLo = hasCondensableWater && !overrideCfg.disableClouds && cloudsLo.stock.massKgM2() > 0.0;
    const bool hasHi = hasCondensableWater && !overrideCfg.disableClouds && w > 0.0 && cloudsHi.stock.massKgM2() > 0.0;
    const double swDeltaLo = hasLo ? cloudSwDeltaFor(cloudsLo) : 0.0;
    const double swDelta = w > 0.0 ? std::fma(w, (hasHi ? cloudSwDeltaFor(cloudsHi) : 0.0) - swDeltaLo, swDeltaLo) : swDeltaLo;
    const double bondAlbedo = overrideCfg.fixedBondAlbedo >= 0.0
        ? std::clamp(overrideCfg.fixedBondAlbedo, 0.0, 1.0)
        : std::clamp(1.0 - (clearAbsorbedFrac + swDelta), 0.04, 0.90);
    const double acceptedAbsorbedFrac = 1.0 - bondAlbedo;
    const double absorbedWm2 = incidentWm2 * acceptedAbsorbedFrac;
    const double skinK = radiativeSkinKelvin(absorbedWm2);

    const GasPressures pressure = gasPressures(dry, vaporKgM2);
    const double waterColumnPa = physics::Gravity * (vaporKgM2 + liquidKgM2) * pressure.waterWeightToPartial;
    const double clearOlr = planetLongwave(surfaceKelvin, pressure.vaporPa, pressure.carbonPa, waterColumnPa, skinK);

    const auto cloudLwFor = [&](const PlanetClouds& clouds) {
        double lw = 0.0;
        for (std::size_t i = 0; i < CloudLatitudeBands; ++i) {
            const auto& paths = clouds.bands[i];
            const auto& band = surf.bands[i];
            if (paths.deepCover > 0.0 && paths.deepOptics.active) {
                lw += band.areaShare * paths.deepCover *
                      cloudLongwaveDeltaWm2(paths.deepOptics, clearOlr, skinK, pressure.vaporPa);
            }
            if (paths.marine.cover > 0.0 && paths.marineOptics.active && band.openSeaArea > 0.0) {
                lw += band.openSeaArea * paths.marine.cover *
                      cloudLongwaveDeltaWm2(paths.marineOptics, clearOlr, skinK, pressure.vaporPa);
            }
        }
        return lw;
    };

    const double lwLo = hasLo ? cloudLwFor(cloudsLo) : 0.0;
    const double cloudLw = w > 0.0 ? std::fma(w, (hasHi ? cloudLwFor(cloudsHi) : 0.0) - lwLo, lwLo) : lwLo;
    const double outgoingWm2 = std::max(1.0, clearOlr + cloudLw);
    return {bondAlbedo, absorbedWm2, skinK, outgoingWm2,
            acceptedAbsorbedFrac - clearAbsorbedFrac, outgoingWm2 - clearOlr};
}

PlanetRadiativeState evaluatePlanetRadiation(const PlanetHeatContext& context, const PlanetClouds& clouds,
                                             DryGasColumn dry, double vaporKgM2, double liquidKgM2,
                                             double surfaceKelvin, double incidentWm2,
                                             bool hasCondensableWater) {
    return evaluatePlanetRadiationBlended(context, clouds, clouds, 0.0, dry, vaporKgM2, liquidKgM2,
                                          surfaceKelvin, incidentWm2, hasCondensableWater);
}

} // namespace derivean::sim
