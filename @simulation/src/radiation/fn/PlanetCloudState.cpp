#include "radiation/fn/PlanetClouds.hpp"

#include "physics/constant/Earth.hpp"
#include "radiation/fn/PlanetRadiation.hpp"

#include <algorithm>
#include <cmath>

namespace derivean::radiation {
namespace {

thread_local RadiativeBenchmarkOverride tlsRadiativeOverride{};

} // namespace

ScopedRadiativeOverride::ScopedRadiativeOverride(RadiativeBenchmarkOverride next)
    : previous_(tlsRadiativeOverride) {
    tlsRadiativeOverride = next;
}

ScopedRadiativeOverride::~ScopedRadiativeOverride() {
    tlsRadiativeOverride = previous_;
}

PlanetClouds preparePlanetClouds(const HeatContext& context, DryGasColumn dry,
                                 double vaporKgM2, double surfaceKelvin,
                                 double incidentWm2, double interiorWm2,
                                 bool hasCondensableWater) {
    PlanetClouds result;
    if (tlsRadiativeOverride.disableClouds) return result;
    if (!hasCondensableWater || !(vaporKgM2 > 0.0) || !(surfaceKelvin > 0.0) || !std::isfinite(vaporKgM2 + surfaceKelvin))
        return result;

    const auto surf = detail::surfaceCoverAt(context, surfaceKelvin, hasCondensableWater);
    if (!(surf.totalSolarWeight > 0.0)) return result;

    const double columnVaporKgM2 = detail::troposphericVaporKgM2(dry, vaporKgM2, surfaceKelvin);
    if (!(columnVaporKgM2 > 0.0)) return result;
    const auto totalGas = detail::shortwaveGasColumn(dry, columnVaporKgM2);
    const auto clear = shortwaveAtmosphere(totalGas, surfaceKelvin);
    const double latentShare = detail::equilibriumLatentShare(dry, columnVaporKgM2, surfaceKelvin);

    ShortwaveCover clearAbs{};
    ShortwaveCover groundAbs{};
    for (std::size_t g = 0; g < ShortwaveGroundAlbedo.size(); ++g) {
        clearAbs[g] = 1.0 - clear.reflected(ShortwaveGroundAlbedo[g]);
        groundAbs[g] = clear.groundAbsorbed(ShortwaveGroundAlbedo[g]);
    }
    const double clearAbsorbedFrac = detail::dotCover(surf.totalSolar, clearAbs) / surf.totalSolarWeight;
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
        const double groundSolarWm2 = incidentWm2 * (detail::dotCover(band.solar, groundAbs) * invTotalSolar) / band.areaShare;
        const double clearSolarWm2 = incidentWm2 * (detail::dotCover(band.solar, clearAbs) * invTotalSolar) / band.areaShare;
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
            // WaterSaturation returns sublimation heat (L_v + L_f) below WaterTripleKelvin;
            // clamp before adding explicit ice fusion so latent heat stays continuous across 273.16 K.
            const double latent = waterVaporisationHeat(std::max(deep.topKelvin, WaterTripleKelvin))
                + IceFusionJkg * (deep.iceKgM2 / mass);
            const double coreSettlingPower = latent * deep.peakSettlingKgM2s;
            const double anvilSettlingPower = latent * (deckMass / ConversionSeconds);
            const double settlingPower = std::min(coreSettlingPower, anvilSettlingPower);
            const double latentPower = power * latentShare;
            paths.deepCover = settlingPower > latentPower ? latentPower / settlingPower : 1.0;
            CloudColumn deck = deep;
            deck.liquidKgM2 *= massScale;
            deck.iceKgM2 *= massScale;
            detail::addCloudStock(result.stock, i, deck, band.areaShare * paths.deepCover);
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
                detail::addCloudStock(result.stock, i, paths.marine.column, band.openSeaArea * paths.marine.cover);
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

PlanetRadiativeState evaluatePlanetRadiationBlended(const HeatContext& context,
                                                    const PlanetClouds& cloudsLo,
                                                    const PlanetClouds& cloudsHi, double blendWeight,
                                                    DryGasColumn dry, double vaporKgM2, double liquidKgM2,
                                                    double surfaceKelvin, double incidentWm2,
                                                    bool hasCondensableWater) {
    const auto surf = detail::surfaceCoverAt(context, surfaceKelvin, hasCondensableWater);
    const double columnVaporKgM2 = detail::troposphericVaporKgM2(dry, vaporKgM2, surfaceKelvin);
    const auto totalGas = detail::shortwaveGasColumn(dry, columnVaporKgM2);
    const auto clear = shortwaveAtmosphere(totalGas, surfaceKelvin);

    ShortwaveCover clearRefl{};
    for (std::size_t g = 0; g < ShortwaveGroundAlbedo.size(); ++g)
        clearRefl[g] = clear.reflected(ShortwaveGroundAlbedo[g]);

    const double invTotalSolar = surf.totalSolarWeight > 0.0 ? 1.0 / surf.totalSolarWeight : 0.0;
    const double clearAlbedo = surf.totalSolarWeight > 0.0
        ? detail::dotCover(surf.totalSolar, clearRefl) * invTotalSolar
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
                    deltaAbs -= paths.deepCover * (detail::dotCover(band.solar, dRefl) * invTotalSolar);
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

PlanetRadiativeState evaluatePlanetRadiation(const HeatContext& context, const PlanetClouds& clouds,
                                             DryGasColumn dry, double vaporKgM2, double liquidKgM2,
                                             double surfaceKelvin, double incidentWm2,
                                             bool hasCondensableWater) {
    return evaluatePlanetRadiationBlended(context, clouds, clouds, 0.0, dry, vaporKgM2, liquidKgM2,
                                          surfaceKelvin, incidentWm2, hasCondensableWater);
}

} // namespace derivean::radiation
