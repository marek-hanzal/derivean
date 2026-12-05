#include "planet/fn/StepPlanetHeat.hpp"
#include "planet/fn/SurfaceContext.hpp"
#include "planet/fn/PlanetHeatInternal.hpp"

#include "astronomy/constant/Sky.hpp"
#include "astronomy/fn/DeepTime.hpp"
#include "core/fn/RootFind.hpp"
#include "mantle/fn/CoreHeat.hpp"
#include "mantle/fn/SilicateThermal.hpp"
#include "planet/fn/PlanetWater.hpp"
#include "radiation/fn/PlanetRadiation.hpp"
#include "rheology/fn/LidConductance.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <numeric>
#include <utility>

namespace derivean::planet {
namespace {

template<class Residual>
double solveTemperature(double lo, double hi, Residual residual) {
    if (hi - lo <= 1.0e-9) return std::midpoint(lo, hi);
    return core::illinoisRoot(lo, hi, residual(lo), residual(hi), residual, 60, 1.0e-12);
}

// Insolation-weighted Bond albedo contribution from real grounded continental ice sheets
// (planet.ice.thicknessM) beyond temperature-only seasonal land snow (Donohoe & Battisti 2011).
struct IceSheetAlbedoProfile {
    bool active{false};
    std::array<double, radiation::HeatContext::AlbedoBins> iceAreaShare{}, landAreaShare{}, bareAlbedo{};
};

IceSheetAlbedoProfile buildIceSheetAlbedoProfile(const Planet& planet, const radiation::HeatContext& ctx) {
    IceSheetAlbedoProfile out{};
    if (ctx.benchmark.fixedBondAlbedo >= 0.0 || !planet.state.magmaOceanClosed || !planet.grid) return out;
    const auto& grid = *planet.grid;
    const size_t n = size_t(grid.cells);
    if (planet.ice.thicknessM.size() != n) return out;
    const bool hasWet = planet.ocean.surfaceWater > 0.0 && planet.ocean.oceanWet.size() == n;
    const bool hasMagma = planet.crust.magmaShare.size() == n;
    double totalArea = 0.0;
    for (size_t i = 0; i < n; ++i) {
        const double a = grid.area[i];
        totalArea += a;
        if (hasWet && planet.ocean.oceanWet[i] != 0) continue;
        const double h = std::max(0.0, double(planet.ice.thicknessM[i]));
        if (!(h > 0.0)) continue;
        const double solid = a * (1.0 - (hasMagma ? std::clamp(double(planet.crust.magmaShare[i]), 0.0, 1.0) : 0.0));
        const size_t bin = std::min(radiation::HeatContext::AlbedoBins - 1,
            size_t(std::clamp(std::abs(grid.centre[i].z), 0.0, 0.999999) * double(radiation::HeatContext::AlbedoBins)));
        out.iceAreaShare[bin] += solid * (h / (h + 100.0)); // macro-cell glacier cover over ~100 m margin scale
    }
    if (!(totalArea > 0.0)) return out;
    const double invA = 1.0 / totalArea;
    bool hasLand = false;
    for (size_t b = 0; b < radiation::HeatContext::AlbedoBins; ++b) {
        const double land = ctx.basaltShare[b] + ctx.felsicShare[b];
        if (land > 0.0) hasLand = true;
        out.landAreaShare[b] = land;
        out.iceAreaShare[b] = std::min(land, out.iceAreaShare[b] * invA);
        out.bareAlbedo[b] = land > 0.0 ? (0.159319 * ctx.basaltShare[b] + 0.225208 * ctx.felsicShare[b]) / land : 0.20;
    }
    out.active = hasLand;
    return out;
}

double continentalIceAlbedoDelta(const IceSheetAlbedoProfile& prof, double surfaceKelvin) {
    if (!prof.active) return 0.0;
    const double span = std::fma(heatSmooth01((surfaceKelvin - 270.0) / 100.0), -16.0, 36.0);
    double delta = 0.0;
    for (size_t b = 0; b < radiation::HeatContext::AlbedoBins; ++b) {
        if (!(prof.landAreaShare[b] > 0.0)) continue;
        const double s = (double(b) + 0.5) / double(radiation::HeatContext::AlbedoBins);
        const double tBin = surfaceKelvin + span * (std::max(0.0, 1.0 - s * s) - 2.0 / 3.0);
        const double proxySnow = prof.landAreaShare[b] * heatSmooth01((273.15 - tBin) / 10.0);
        // Replace temperature-only year-round land snow proxy with real grounded glacier cover plus
        // thin winter-only seasonal snow (~30% insolation-weighted) so glacial advance/retreat drives real Bond albedo swings.
        const double actualIce = std::max(prof.iceAreaShare[b], 0.30 * proxySnow);
        delta += (1.241 - 0.723 * s * s) * (actualIce - proxySnow) * 0.68 * std::max(0.0, 0.72 - prof.bareAlbedo[b]);
    }
    return delta;
}

} // namespace

PlanetHeatFlux stepPlanetHeat(Planet& planet, double midAge, double seconds,
                              const rheology::LidConductance& lid, const radiation::HeatContext* context,
                              const radiation::PlanetClouds* initialClouds,
                              radiation::PlanetClouds* initialCloudsOut) {
    return stepPlanetHeatWithPriorEnthalpy(planet, midAge, seconds, lid, context, initialClouds, initialCloudsOut, nullptr);
}

PlanetHeatFlux stepPlanetHeatWithPriorEnthalpy(Planet& planet, double midAge, double seconds,
                                               const rheology::LidConductance& lid, const radiation::HeatContext* context,
                                               const radiation::PlanetClouds* initialClouds,
                                               radiation::PlanetClouds* initialCloudsOut,
                                               const double* priorSurfaceEnthalpyJm2) {
    const SurfaceColumn column = surfaceColumn(planet);
    const radiation::HeatContext localCtx = context ? *context : planetHeatContext(planet);
    const bool hasIceSheet = planet.ledger.iceSheetWater > 0.0;
    const auto hasSurfaceWater = [hasIceSheet](const radiation::WaterPartition& w) {
        return w.vaporKgM2 > 0.0 || w.liquidKgM2 > 0.0 || hasIceSheet;
    };
    const double oldPotential = planet.state.mantlePotentialKelvin;
    const double oldSurfaceE = priorSurfaceEnthalpyJm2 ? *priorSurfaceEnthalpyJm2 : surfaceEnthalpyJm2(planet);
    const double oldMantleE = mantle::mantleEnthalpyJm2(oldPotential);
    const double mobileShare = localCtx.mobileLidShare;
    const double dtYears = (seconds > 0.0 && std::isfinite(seconds)) ? (seconds / astronomy::JulianYear) : 0.0;
    const astronomy::MilankovitchState mil = astronomy::milankovitchAveraged(planet.seed, midAge, dtYears);
    // Exact Keplerian global annual-mean TOA flux S_global = S_0 / (4 * sqrt(1 - e^2)) (Berger 1978);
    // obliquity and precession never alter global TOA incident solar energy.
    const double eccGain = 1.0 / std::sqrt(std::max(0.5, 1.0 - mil.eccentricity * mil.eccentricity));
    const double orbitalScale = localCtx.benchmark.fixedBondAlbedo >= 0.0 ? 1.0 : eccGain;
    const double incidentWm2 = incidentShortwaveWm2(midAge) * orbitalScale;
    const IceSheetAlbedoProfile iceAlbedo = buildIceSheetAlbedoProfile(planet, localCtx);

    const auto cloudsAt = [&](double refKelvin, double refPotential, double refInteriorWm2) {
        const auto mW = mantle::mantleWaterAt(planetMantleWaterInput(planet), refPotential);
        const auto mC = carbon::magmaCarbonAt(planetCarbonView(planet), mW.meltKgM2);
        const auto sP = surfacePartitionAt(column, mW, mC, refKelvin);
        return radiation::preparePlanetClouds(localCtx, sP.dry, sP.water.vaporKgM2, refKelvin, incidentWm2,
                                              std::max(0.0, refInteriorWm2), hasSurfaceWater(sP.water));
    };
    radiation::PlanetClouds clouds = initialClouds
        ? *initialClouds
        : cloudsAt(planet.climate.surfaceKelvin, oldPotential, planet.state.mantleHeatFlux);
    if (initialCloudsOut && !initialClouds) *initialCloudsOut = clouds;

    const double bseRad = bseRadiogenicFlux(midAge), crustalRad = bseRad * localCtx.crustalRadShare, mantleRad = bseRad - crustalRad;

    if (!(seconds > 0.0) || !std::isfinite(seconds)) {
        const double oldCoreK = planet.state.coreKelvin > 0.0 ? planet.state.coreKelvin : 5250.0;
        const double cmbFlux0 = mantle::cmbHeatFluxSurfaceWm2(oldCoreK, oldPotential);
        const auto mW = mantle::mantleWaterAt(planetMantleWaterInput(planet), oldPotential);
        const auto mC = carbon::magmaCarbonAt(planetCarbonView(planet), mW.meltKgM2);
        const auto sP = surfacePartitionAt(column, mW, mC, planet.climate.surfaceKelvin);
        const auto rad = radiation::evaluatePlanetRadiation(localCtx, clouds, sP.dry, sP.water.vaporKgM2,
            sP.water.liquidKgM2, planet.climate.surfaceKelvin, incidentWm2, hasSurfaceWater(sP.water));
        const double bondAlb0 = std::clamp(rad.bondAlbedo + continentalIceAlbedoDelta(iceAlbedo, planet.climate.surfaceKelvin), 0.04, 0.90);
        const double qInt = interiorFlux(oldPotential, planet.climate.surfaceKelvin, lid, mobileShare);
        const double cond = qInt > 0.0 ? std::max(0.0, qInt - 0.5 * crustalRad) : qInt;
        return {incidentWm2 * (1.0 - bondAlb0), rad.outgoingWm2, cond + crustalRad + planet.state.heatPipeFlux,
                bseRad + cmbFlux0, cond, mantle::mantleBoundaryDepth(oldPotential, planet.climate.surfaceKelvin, mobileShare)};
    }

    const double oldCoreK = planet.state.coreKelvin > 0.0 ? planet.state.coreKelvin : 5250.0;
    const double oldIcR = mantle::innerCoreRadiusM(oldCoreK);
    const mantle::CoreHeatExchange coreEx = mantle::exchangeCoreHeat(oldCoreK, oldPotential, seconds);
    const double newCoreK = coreEx.boundaryKelvin, cmbFlux = coreEx.toMantleJm2 / seconds;
    const double newIcR = mantle::innerCoreRadiusM(newCoreK);
    const double dIcMassKgS = mantle::CoreMassKg * std::max(0.0,
        (newIcR * newIcR * newIcR - oldIcR * oldIcR * oldIcR) / (mantle::CoreRadiusM * mantle::CoreRadiusM * mantle::CoreRadiusM)) / seconds;
    const double totalInteriorSource = bseRad + cmbFlux, advected = planet.state.heatPipeFlux;
    const double drivingEnergy = oldMantleE + seconds * (mantleRad + cmbFlux - planet.state.magmaExtractionFlux);
    const double drivingTemperature = mantle::mantlePotentialFromEnthalpy(drivingEnergy);

    struct Exchange {
        double potential, conductive, absorbed, albedo, skinKelvin, outgoing;
        mantle::MantleWaterPartition mantle;
        carbon::MagmaCarbonPartition carbon;
        double residual;
    };
    const double crustalBlanket = 0.5 * crustalRad;
    const auto stateWithBlend = [&](double kelvin, const radiation::PlanetClouds& cLo, const radiation::PlanetClouds& cHi, double blendW) {
        const auto mantleRes = [&](double t) {
            const double qInt = interiorFlux(t, kelvin, lid, mobileShare);
            return drivingEnergy - mantle::mantleEnthalpyJm2(t) - seconds * (qInt > 0.0 ? std::max(0.0, qInt - crustalBlanket) : qInt);
        };
        const double pLo = std::min(kelvin, drivingTemperature), pHi = std::max(kelvin, drivingTemperature);
        double potential;
        if (pHi - pLo <= 1.0e-9) {
            potential = std::midpoint(pLo, pHi);
        } else {
            const double tLo = std::clamp(oldPotential - 25.0, pLo, pHi), tHi = std::clamp(oldPotential + 25.0, pLo, pHi);
            const double ftLo = mantleRes(tLo), ftHi = (tHi > tLo) ? mantleRes(tHi) : ftLo;
            potential = (ftLo >= 0.0 && ftHi <= 0.0)
                ? ((tHi - tLo <= 1.0e-9) ? std::midpoint(tLo, tHi) : core::illinoisRoot(tLo, tHi, ftLo, ftHi, mantleRes, 60, 1.0e-12))
                : solveTemperature(pLo, pHi, mantleRes);
        }
        const double conductive = (drivingEnergy - mantle::mantleEnthalpyJm2(potential)) / seconds;
        const auto mantleWater = mantle::mantleWaterAt(planetMantleWaterInput(planet), potential);
        const auto carbon = carbon::magmaCarbonAt(planetCarbonView(planet), mantleWater.meltKgM2);
        const auto surface = surfacePartitionAt(column, mantleWater, carbon, kelvin);
        const auto rad = radiation::evaluatePlanetRadiationBlended(localCtx, cLo, cHi, blendW, surface.dry,
            surface.water.vaporKgM2, surface.water.liquidKgM2, kelvin, incidentWm2, hasSurfaceWater(surface.water));
        const double iceDelta = continentalIceAlbedoDelta(iceAlbedo, kelvin);
        const double bondAlb = iceDelta != 0.0 ? std::clamp(rad.bondAlbedo + iceDelta, 0.04, 0.90) : rad.bondAlbedo;
        const double absorbedWm2 = iceDelta != 0.0 ? incidentWm2 * (1.0 - bondAlb) : rad.absorbedWm2;
        const double skinK = iceDelta != 0.0 ? radiation::radiativeSkinKelvin(absorbedWm2) : rad.skinKelvin;
        const double energy = atmosphereEnthalpy(column, surface.dry, surface.water.vaporKgM2, surface.water.liquidKgM2,
            surface.water.dissolvedKgM2 + mantleWater.isolatedKgM2 + mantleWater.trappedKgM2, kelvin);
        return Exchange{potential, conductive, absorbedWm2, bondAlb, skinK, rad.outgoingWm2, mantleWater, carbon,
                        conductive + crustalRad + advected + absorbedWm2 - rad.outgoingWm2 - (energy - oldSurfaceE) / seconds};
    };

    const double maxSkinK = radiation::radiativeSkinKelvin(absorbedShortwave(midAge, 0.04));
    const double maxBracketK = std::max({planet.climate.surfaceKelvin, oldPotential, maxSkinK * 2.0}) + 600.0;
    constexpr double MinKelvin = 100.0;
    double near = std::clamp(planet.climate.surfaceKelvin, MinKelvin, maxBracketK), kelvin = near;
    radiation::PlanetClouds cloudsNear = clouds;
    auto exNear = stateWithBlend(near, cloudsNear, cloudsNear, 0.0), exchange = exNear;
    if (std::isfinite(exNear.residual) && exNear.residual != 0.0) {
        const double direction = exNear.residual > 0.0 ? 1.0 : -1.0;
        double subStepK = 5.0;
        for (;;) {
            const double far = std::clamp(near + direction * (near < 700.0 ? subStepK : 0.05 * near), MinKelvin, maxBracketK);
            if (far == near) { kelvin = near; clouds = cloudsNear; exchange = exNear; break; }
            radiation::PlanetClouds cloudsFar = cloudsAt(far, exNear.potential, exNear.conductive + crustalRad + advected);
            const auto exFar = stateWithBlend(far, cloudsFar, cloudsFar, 0.0);
            if (!std::isfinite(exFar.residual)) { kelvin = near; clouds = cloudsNear; exchange = exNear; break; }
            if (direction * exFar.residual <= 0.0) {
                const double lo = std::min(near, far), hi = std::max(near, far), span = hi - lo;
                const radiation::PlanetClouds& cLo = near < far ? cloudsNear : cloudsFar;
                const radiation::PlanetClouds& cHi = near < far ? cloudsFar : cloudsNear;
                const double fLo = near < far ? exNear.residual : exFar.residual, fHi = near < far ? exFar.residual : exNear.residual;
                kelvin = core::illinoisRoot(lo, hi, fLo, fHi, [&](double c) {
                    return stateWithBlend(c, cLo, cHi, span > 0.0 ? std::clamp((c - lo) / span, 0.0, 1.0) : 0.0).residual;
                }, 60, 1.0e-12);
                exchange = stateWithBlend(kelvin, cLo, cHi, span > 0.0 ? std::clamp((kelvin - lo) / span, 0.0, 1.0) : 0.0);
                clouds = cloudsAt(kelvin, exchange.potential, exchange.conductive + crustalRad + advected);
                break;
            }
            near = far; cloudsNear = std::move(cloudsFar); exNear = exFar;
            subStepK = std::min(20.0, subStepK * 1.6);
        }
    }
    planet.state.mantlePotentialKelvin = exchange.potential;
    planet.state.bondAlbedo = exchange.albedo;
    planet.state.milankovitchForcing = mil.orbitalForcingFactor;
    planet.state.milankovitch65NAnomalyWm2 = mil.insolation65NAnomalyWm2;
    planet.state.coreKelvin = newCoreK; planet.state.innerCoreRadiusM = newIcR; planet.state.cmbHeatFlux = cmbFlux;
    // Commit public magnetic fields at the step end epoch while escape integrates across [midAge - dt/2, midAge + dt/2].
    const GeodynamoState dynamo = evaluateGeodynamo(planet.seed, midAge + 0.5 * dtYears, newCoreK, cmbFlux, newIcR, dIcMassKgS);
    planet.state.magneticFieldMicroT = dynamo.dipoleFieldMicroT;
    planet.state.magneticPolarity = dynamo.magneticPolarity;
    planet.state.reversalFactor = dynamo.reversalFactor;
    planet.state.mantleHeatFlux = exchange.conductive + crustalRad + advected;
    setSurface(planet, column, lid, localCtx, clouds, exchange.mantle, exchange.carbon, kelvin,
               incidentWm2, hasIceSheet, mobileShare, localCtx.peakMantleAnomaly);
    updateSnowballState(planet, localCtx.freezeK);
    const double outgoingFlux = applyAtmosphericEscapeAndScrubbing(planet, midAge, seconds, exchange.skinKelvin, exchange.outgoing, dynamo);
    updateSurfaceBoilingPoint(planet);
    return {exchange.absorbed, outgoingFlux, planet.state.mantleHeatFlux, totalInteriorSource, exchange.conductive,
            mantle::mantleBoundaryDepth(exchange.potential, kelvin, mobileShare)};
}

} // namespace derivean::planet
