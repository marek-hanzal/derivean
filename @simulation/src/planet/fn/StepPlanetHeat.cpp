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
    const double eccGain = 1.0 / std::sqrt(std::max(0.5, 1.0 - mil.eccentricity * mil.eccentricity));
    const double coolMask = (planet.state.magmaOceanClosed && (planet.ocean.surfaceWater > 0.0 || hasIceSheet))
        ? heatSmooth01((320.0 - planet.climate.surfaceKelvin) / 30.0)
        : 0.0;
    const double orbitalScale = localCtx.benchmark.fixedBondAlbedo >= 0.0
        ? 1.0
        : std::lerp(eccGain, mil.orbitalForcingFactor, coolMask);
    const double incidentWm2 = incidentShortwaveWm2(midAge) * orbitalScale;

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

    const double bseRad = bseRadiogenicFlux(midAge);
    const double crustalRad = bseRad * localCtx.crustalRadShare;
    const double mantleRad = bseRad - crustalRad;

    if (!(seconds > 0.0) || !std::isfinite(seconds)) {
        const double oldCoreK = planet.state.coreKelvin > 0.0 ? planet.state.coreKelvin : 5250.0;
        const double cmbFlux0 = mantle::cmbHeatFluxSurfaceWm2(oldCoreK, oldPotential);
        const auto mW = mantle::mantleWaterAt(planetMantleWaterInput(planet), oldPotential);
        const auto mC = carbon::magmaCarbonAt(planetCarbonView(planet), mW.meltKgM2);
        const auto sP = surfacePartitionAt(column, mW, mC, planet.climate.surfaceKelvin);
        const auto rad = radiation::evaluatePlanetRadiation(localCtx, clouds, sP.dry, sP.water.vaporKgM2,
                                                            sP.water.liquidKgM2, planet.climate.surfaceKelvin, incidentWm2,
                                                            hasSurfaceWater(sP.water));
        const double qInt = interiorFlux(oldPotential, planet.climate.surfaceKelvin, lid, mobileShare);
        const double cond = qInt > 0.0 ? std::max(0.0, qInt - 0.5 * crustalRad) : qInt;
        return {rad.absorbedWm2, rad.outgoingWm2, cond + crustalRad + planet.state.heatPipeFlux,
                bseRad + cmbFlux0, cond, mantle::mantleBoundaryDepth(oldPotential, planet.climate.surfaceKelvin, mobileShare)};
    }

    const double oldCoreK = planet.state.coreKelvin > 0.0 ? planet.state.coreKelvin : 5250.0;
    const double oldIcR = mantle::innerCoreRadiusM(oldCoreK);
    const mantle::CoreHeatExchange coreEx = mantle::exchangeCoreHeat(oldCoreK, oldPotential, seconds);
    const double newCoreK = coreEx.boundaryKelvin;
    const double cmbFlux = seconds > 0.0 ? coreEx.toMantleJm2 / seconds : mantle::cmbHeatFluxSurfaceWm2(oldCoreK, oldPotential);
    const double newIcR = mantle::innerCoreRadiusM(newCoreK);
    const double dIcMassKgS = seconds > 0.0
        ? mantle::CoreMassKg * std::max(0.0, (newIcR * newIcR * newIcR - oldIcR * oldIcR * oldIcR)
                                     / (mantle::CoreRadiusM * mantle::CoreRadiusM * mantle::CoreRadiusM)) / seconds
        : 0.0;

    const double totalInteriorSource = bseRad + cmbFlux;
    const double drivingEnergy = oldMantleE + seconds * (mantleRad + cmbFlux - planet.state.magmaExtractionFlux);
    const double drivingTemperature = mantle::mantlePotentialFromEnthalpy(drivingEnergy);
    const double advected = planet.state.heatPipeFlux;

    struct Exchange {
        double potential, conductive, absorbed, albedo, skinKelvin, outgoing;
        mantle::MantleWaterPartition mantle;
        carbon::MagmaCarbonPartition carbon;
        double residual;
    };
    const double crustalBlanket = 0.5 * crustalRad;
    const auto stateWithBlend = [&](double kelvin, const radiation::PlanetClouds& cLo,
                                    const radiation::PlanetClouds& cHi, double blendW) {
        const auto mantleRes = [&](double t) {
            const double qInt = interiorFlux(t, kelvin, lid, mobileShare);
            const double mantleLoss = qInt > 0.0 ? std::max(0.0, qInt - crustalBlanket) : qInt;
            return drivingEnergy - mantle::mantleEnthalpyJm2(t) - seconds * mantleLoss;
        };
        const double pLo = std::min(kelvin, drivingTemperature);
        const double pHi = std::max(kelvin, drivingTemperature);
        double potential;
        if (pHi - pLo <= 1.0e-9) {
            potential = std::midpoint(pLo, pHi);
        } else {
            const double tLo = std::clamp(oldPotential - 25.0, pLo, pHi);
            const double tHi = std::clamp(oldPotential + 25.0, pLo, pHi);
            const double ftLo = mantleRes(tLo);
            const double ftHi = (tHi > tLo) ? mantleRes(tHi) : ftLo;
            if (ftLo >= 0.0 && ftHi <= 0.0) {
                potential = (tHi - tLo <= 1.0e-9) ? std::midpoint(tLo, tHi)
                    : core::illinoisRoot(tLo, tHi, ftLo, ftHi, mantleRes, 60, 1.0e-12);
            } else {
                potential = solveTemperature(pLo, pHi, mantleRes);
            }
        }
        const double conductive = (drivingEnergy - mantle::mantleEnthalpyJm2(potential)) / seconds;
        const auto mantleWater = mantle::mantleWaterAt(planetMantleWaterInput(planet), potential);
        const auto carbon = carbon::magmaCarbonAt(planetCarbonView(planet), mantleWater.meltKgM2);
        const auto surface = surfacePartitionAt(column, mantleWater, carbon, kelvin);
        const auto rad = radiation::evaluatePlanetRadiationBlended(localCtx, cLo, cHi, blendW, surface.dry,
                                                                   surface.water.vaporKgM2, surface.water.liquidKgM2,
                                                                   kelvin, incidentWm2, hasSurfaceWater(surface.water));
        const double dissolvedAndTrapped = surface.water.dissolvedKgM2 + mantleWater.isolatedKgM2 + mantleWater.trappedKgM2;
        const double energy = atmosphereEnthalpy(column, surface.dry, surface.water.vaporKgM2,
                                                 surface.water.liquidKgM2, dissolvedAndTrapped, kelvin);
        return Exchange{potential, conductive, rad.absorbedWm2, rad.bondAlbedo, rad.skinKelvin, rad.outgoingWm2,
                        mantleWater, carbon,
                        conductive + crustalRad + advected + rad.absorbedWm2 - rad.outgoingWm2
                            - (energy - oldSurfaceE) / seconds};
    };

    const double maxSkinK = radiation::radiativeSkinKelvin(absorbedShortwave(midAge, 0.04));
    const double maxBracketK = std::max({planet.climate.surfaceKelvin, oldPotential, maxSkinK * 2.0}) + 600.0;
    constexpr double MinKelvin = 100.0;

    double near = std::clamp(planet.climate.surfaceKelvin, MinKelvin, maxBracketK);
    radiation::PlanetClouds cloudsNear = clouds;
    auto exNear = stateWithBlend(near, cloudsNear, cloudsNear, 0.0);
    double kelvin = near;
    auto exchange = exNear;
    if (std::isfinite(exNear.residual) && exNear.residual != 0.0) {
        const double direction = exNear.residual > 0.0 ? 1.0 : -1.0;
        double subStepK = 5.0;
        for (;;) {
            const double spacing = near < 700.0 ? subStepK : 0.05 * near;
            const double far = std::clamp(near + direction * spacing, MinKelvin, maxBracketK);
            if (far == near) { kelvin = near; clouds = cloudsNear; exchange = exNear; break; }
            radiation::PlanetClouds cloudsFar = cloudsAt(far, exNear.potential, exNear.conductive + crustalRad + advected);
            const auto exFar = stateWithBlend(far, cloudsFar, cloudsFar, 0.0);
            if (!std::isfinite(exFar.residual)) { kelvin = near; clouds = cloudsNear; exchange = exNear; break; }
            if (direction * exFar.residual <= 0.0) {
                const double lo = std::min(near, far), hi = std::max(near, far);
                const radiation::PlanetClouds& cLo = near < far ? cloudsNear : cloudsFar;
                const radiation::PlanetClouds& cHi = near < far ? cloudsFar : cloudsNear;
                const double fLo = near < far ? exNear.residual : exFar.residual;
                const double fHi = near < far ? exFar.residual : exNear.residual;
                const double span = hi - lo;
                kelvin = core::illinoisRoot(lo, hi, fLo, fHi, [&](double candidate) {
                    const double w = span > 0.0 ? std::clamp((candidate - lo) / span, 0.0, 1.0) : 0.0;
                    return stateWithBlend(candidate, cLo, cHi, w).residual;
                }, 60, 1.0e-12);
                const double wFinal = span > 0.0 ? std::clamp((kelvin - lo) / span, 0.0, 1.0) : 0.0;
                exchange = stateWithBlend(kelvin, cLo, cHi, wFinal);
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
    planet.state.coreKelvin = newCoreK;
    planet.state.innerCoreRadiusM = newIcR;
    planet.state.cmbHeatFlux = cmbFlux;
    const GeodynamoState dynamo = evaluateGeodynamo(planet.seed, midAge, newCoreK, cmbFlux, newIcR, dIcMassKgS);
    planet.state.magneticFieldMicroT = dynamo.dipoleFieldMicroT;
    planet.state.magneticPolarity = dynamo.magneticPolarity;
    planet.state.reversalFactor = dynamo.reversalFactor;
    planet.state.mantleHeatFlux = exchange.conductive + crustalRad + advected;
    setSurface(planet, column, lid, localCtx, clouds, exchange.mantle, exchange.carbon, kelvin,
               incidentWm2, hasIceSheet, mobileShare, localCtx.peakMantleAnomaly);
    updateSnowballState(planet, localCtx.freezeK);
    const double outgoingFlux = applyAtmosphericEscapeAndScrubbing(planet, midAge, seconds, exchange.skinKelvin, exchange.outgoing);
    updateSurfaceBoilingPoint(planet);
    return {exchange.absorbed, outgoingFlux, planet.state.mantleHeatFlux, totalInteriorSource, exchange.conductive,
            mantle::mantleBoundaryDepth(exchange.potential, kelvin, mobileShare)};
}

} // namespace derivean::planet
