#include "planet/fn/SurfaceContext.hpp"
#include "planet/fn/PlanetHeatInternal.hpp"

#include "core/fn/RootFind.hpp"
#include "mantle/fn/CoreHeat.hpp"
#include "mantle/fn/SilicateThermal.hpp"
#include "planet/fn/PlanetWater.hpp"
#include "radiation/fn/PlanetRadiation.hpp"
#include "rheology/fn/LidConductance.hpp"

#include <algorithm>
#include <cmath>
#include <tuple>

namespace derivean::planet {
namespace {

template<class Residual>
double solveSurfaceKelvin(double previous, double maxKelvin, Residual residual) {
    constexpr double MinKelvin = 100.0;
    if (!std::isfinite(previous) || !std::isfinite(maxKelvin)) return MinKelvin;
    double near = std::clamp(previous, MinKelvin, maxKelvin);
    double fNear = residual(near);
    if (!std::isfinite(fNear) || fNear == 0.0) return near;
    const double direction = fNear > 0.0 ? 1.0 : -1.0;

    // The atmosphere can have multiple equilibria. Follow the direction of
    // the current heat imbalance to the first stable branch it reaches.
    for (;;) {
        const double spacing = near < 700.0 ? 5.0 : 0.05 * near;
        const double far = std::clamp(near + direction * spacing, MinKelvin, maxKelvin);
        if (far == near) return near;
        const double fFar = residual(far);
        if (direction * fFar <= 0.0) {
            if (near < far) return core::illinoisRoot(near, far, fNear, fFar, residual, 60, 1.0e-12);
            return core::illinoisRoot(far, near, fFar, fNear, residual, 60, 1.0e-12);
        }
        near = far;
        fNear = fFar;
    }
}

} // namespace

void initializePlanetHeat(Planet& planet) {
    const SurfaceColumn column = surfaceColumn(planet);
    const rheology::LidConductance lid = rheology::lidConductance(planet.grid.get(), planet.lid.solidLid, planet.state.lithosphereM);
    const radiation::HeatContext ctx = planetHeatContext(planet);
    // Gate surface snow, sea-ice, and cloud albedo strictly on actual surface + atmospheric
    // water (vapor + liquid + continental ice sheets), never mantle or crustal bound water.
    const bool hasIceSheet = planet.ledger.iceSheetWater > 0.0;
    const auto hasSurfaceWater = [hasIceSheet](const radiation::WaterPartition& w) {
        return w.vaporKgM2 > 0.0 || w.liquidKgM2 > 0.0 || hasIceSheet;
    };
    const double potentialK = planet.state.mantlePotentialKelvin;
    const double mobileShare = ctx.mobileLidShare;
    const double incidentWm2 = incidentShortwaveWm2(0.0);
    planet.state.equilibratingMeltKgM2 = mantle::mantleMeltMassKgM2(potentialK);
    const auto mantleWater = mantle::mantleWaterAt(planetMantleWaterInput(planet), potentialK);
    const auto carbon = carbon::magmaCarbonAt(planetCarbonView(planet), mantleWater.meltKgM2);

    radiation::PlanetClouds clouds;
    const auto evalInit = [&](double candidate) {
        const auto surface = surfacePartitionAt(column, mantleWater, carbon, candidate);
        const auto rad = radiation::evaluatePlanetRadiation(ctx, clouds, surface.dry,
                                                            surface.water.vaporKgM2, surface.water.liquidKgM2,
                                                            candidate, incidentWm2, hasSurfaceWater(surface.water));
        const double res = interiorFlux(potentialK, candidate, lid, mobileShare) + rad.absorbedWm2 - rad.outgoingWm2;
        return std::tuple{rad, res, surface};
    };
    double kelvin = solveSurfaceKelvin(potentialK, potentialK + 400.0, [&](double candidate) {
        return std::get<1>(evalInit(candidate));
    });
    const auto [clearRad, unusedClearRes, surf0] = evalInit(kelvin);
    (void)clearRad; (void)unusedClearRes;
    clouds = radiation::preparePlanetClouds(ctx, surf0.dry, surf0.water.vaporKgM2, kelvin, incidentWm2,
                                            std::max(0.0, interiorFlux(potentialK, kelvin, lid, mobileShare)),
                                            hasSurfaceWater(surf0.water));
    if (clouds.stock.massKgM2() > 0.0) {
        kelvin = solveSurfaceKelvin(kelvin, potentialK + 400.0, [&](double candidate) {
            return std::get<1>(evalInit(candidate));
        });
    }
    const auto [finalRad, unusedRes, unusedSurf] = evalInit(kelvin);
    (void)unusedRes; (void)unusedSurf;
    planet.state.bondAlbedo = finalRad.bondAlbedo;
    setSurface(planet, column, lid, ctx, clouds, mantleWater, carbon, kelvin, incidentWm2, hasIceSheet,
               mobileShare, ctx.peakMantleAnomaly);
    planet.state.mantleHeatFlux = interiorFlux(potentialK, kelvin, lid, mobileShare);
    planet.state.innerCoreRadiusM = mantle::innerCoreRadiusM(planet.state.coreKelvin);
    planet.state.cmbHeatFlux = mantle::cmbHeatFluxSurfaceWm2(planet.state.coreKelvin, potentialK);
    const GeodynamoState dynamo = evaluateGeodynamo(planet.seed, 0.0, planet.state.coreKelvin,
                                                    planet.state.cmbHeatFlux, planet.state.innerCoreRadiusM, 0.0);
    planet.state.magneticFieldMicroT = dynamo.dipoleFieldMicroT;
    planet.state.magneticPolarity = dynamo.magneticPolarity;
    planet.state.reversalFactor = dynamo.reversalFactor;
    updateSnowballState(planet, ctx.freezeK);
    updateSurfaceBoilingPoint(planet);
}

} // namespace derivean::planet
