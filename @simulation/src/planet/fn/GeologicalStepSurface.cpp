#include "planet/fn/GeologicalStepInternal.hpp"

#include "aeolian/fn/AeolianWind.hpp"
#include "astronomy/fn/DeepTime.hpp"
#include "coast/fn/CoastErosion.hpp"
#include "hydrology/fn/Rivers.hpp"
#include "ocean/fn/Marine.hpp"
#include "ocean/fn/Ocean.hpp"
#include "planet/fn/SurfaceContext.hpp"
#include "tectonics/fn/CrustWater.hpp"
#include "weather/fn/Climate.hpp"

#include <algorithm>

namespace derivean::planet::detail {

static bool wetEroded(const StepExec& e) noexcept {
    return (e.planet.ledger.eroded != e.ctx.priorEroded) || e.ctx.windMoved;
}
bool predWetLand(const StepExec& e) noexcept { return e.ctx.weathered && e.ctx.hasDryOrFresh; }
bool predWetLandEroded(const StepExec& e) noexcept { return predWetLand(e) && wetEroded(e); }
bool predWetLandEquil(const StepExec& e) noexcept {
    if (!predWetLand(e)) return false;
    return wetEroded(e) || e.ctx.priorFresh > 0.0
        || e.planet.hydrology.freshwaterVolume != e.ctx.priorFresh
        || e.planet.ocean.surfaceWater != e.ctx.priorSurf
        || e.ctx.hydrationMutated || e.planet.ocean.surfaceWater != e.ctx.beforeHydration;
}
bool predWetOcean(const StepExec& e) noexcept { return e.ctx.weathered && !e.ctx.hasDryOrFresh; }
bool predWetOceanEquil(const StepExec& e) noexcept {
    return predWetOcean(e) && (e.ctx.hydrationMutated || e.planet.ocean.surfaceWater != e.ctx.beforeHydration);
}
bool predDry(const StepExec& e) noexcept { return !e.ctx.weathered; }
bool predDryEquil(const StepExec& e) noexcept { return predDry(e) && e.ctx.windMoved; }

void execErodeSurface(StepExec& e) {
    e.stepRiverExchange.assign(size_t(e.planet.grid->cells), tectonics::SurfaceExchange{});
    {
        profile::ScopedTimer timer(e.prof ? &e.prof->riversUs : nullptr);
        auto hctx = planetHydrologyContext(e.planet);
        hydrology::erodeSurface(hctx, e.dtYears, e.stepRiverExchange);
    }
    applySurfaceStratigraphyStep(e.planet, e.stepRiverExchange, e.dtYears, StratigraphicProducer::Fluvial);
    e.ctx.hasStepRiverExchange = true;
}

void execErodeCoasts(StepExec& e) {
    profile::ScopedTimer timer(e.prof ? &e.prof->coastsUs : nullptr);
    coast::erodeCoasts({*e.planet.grid, e.planet.topography.elevation, e.planet.ocean,
                        {e.planet.hydrology.freshwaterCellM3, e.planet.hydrology.freshwaterLevel,
                         e.planet.hydrology.freshwaterVolume},
                        e.planet.crust, e.planet.tectonics.damage, e.planet.climate.temperature,
                        e.planet.climate.surfaceKelvin, e.planet.mantle.omega,
                        e.planet.ledger.boundWater, e.planet.ledger.eroded, e.planet.ledger.deposited},
                       e.dtYears, e.workers, e.planet.hydrology.landformExchange, e.planet.tectonics.fabric.cells);
}

void execAeolianWet(StepExec& e) {
    profile::ScopedTimer timer(e.prof ? &e.prof->windUs : nullptr);
    e.stepWindExchange.assign(size_t(e.planet.grid->cells), tectonics::SurfaceExchange{});
    auto actx = planetAeolianContext(e.planet);
    const aeolian::AeolianWindStep wind = aeolian::transportSand(
        actx, e.dtYears, true, e.workers, e.stepWindExchange, e.planet.tectonics.fabric.cells);
    e.ctx.windMoved = wind.moved;
    if (wind.moved) applySurfaceStratigraphyStep(e.planet, e.stepWindExchange, e.dtYears, StratigraphicProducer::Aeolian);
}

void execIsostasyPostErosion(StepExec& e) {
    profile::ScopedTimer timer(e.prof ? &e.prof->elevationUs : nullptr);
    if (e.checkFlex(isostasy::updateElevation(planetElevationContext(e.planet), e.workers)))
        e.ctx.postGeomChanged = true;
}

void execCrustWaterWet(StepExec& e) {
    e.ctx.beforeHydration = e.planet.ocean.surfaceWater;
    profile::ScopedTimer timer(e.prof ? &e.prof->crustWaterUs : nullptr);
    e.ctx.hydrationMutated = tectonics::stepCrustWater(planetCrustWaterContext(e.planet), e.dtYears, e.workers);
}

void execEquilibratePostErosion(StepExec& e) {
    const auto settleWater = [&](bool fast) { e.settleWater(fast); };
    const bool eroded = wetEroded(e);
    const bool hydrationChanged = e.ctx.hydrationMutated || (e.planet.ocean.surfaceWater != e.ctx.beforeHydration);
    // Only skip the initial flexure pass when `isostasy.postErosion` just solved for this exact crust & water state.
    const bool skipFirstElev = eroded && !hydrationChanged;
    if (e.checkFlex(equilibrateElevationAndWater(
            e.planet, e.prof, e.workers, true,
            !eroded && e.ctx.priorFresh == 0.0 && e.planet.hydrology.freshwaterVolume == 0.0,
            settleWater, skipFirstElev)) && hydrationChanged)
        e.ctx.postGeomChanged = true;
}

void execClearDryRivers(StepExec& e) {
    std::fill(e.planet.hydrology.riverDischarge.begin(), e.planet.hydrology.riverDischarge.end(), 0.0f);
    std::fill(e.planet.hydrology.riverLevel.begin(), e.planet.hydrology.riverLevel.end(), ocean::DryWaterLevel);
    e.ctx.beforeHydration = e.planet.ocean.surfaceWater;
}

void execCrustWaterOcean(StepExec& e) {
    e.ctx.beforeHydration = e.planet.ocean.surfaceWater;
    profile::ScopedTimer timer(e.prof ? &e.prof->crustWaterUs : nullptr);
    e.ctx.hydrationMutated = tectonics::stepCrustWater(planetCrustWaterContext(e.planet), e.dtYears, e.workers);
}

void execEquilibratePostOceanHydration(StepExec& e) {
    const auto settleWater = [&](bool fast) { e.settleWater(fast); };
    // Crust hydration altered pore/altered crust density and ocean mass: solve flexure against updated loads.
    if (e.checkFlex(equilibrateElevationAndWater(e.planet, e.prof, e.workers, true, true, settleWater, false)))
        e.ctx.postGeomChanged = true;
}

void execDryDatum(StepExec& e) {
    std::fill(e.planet.hydrology.riverDischarge.begin(), e.planet.hydrology.riverDischarge.end(), 0.0f);
    e.planet.hydrology.landformExchange.resize(size_t(e.planet.grid->cells));
    auto cctx = planetClimateContext(e.planet);
    weather::updateAtmosphericDatum(cctx, e.workers);
}

void execAeolianDry(StepExec& e) {
    profile::ScopedTimer timer(e.prof ? &e.prof->windUs : nullptr);
    e.stepWindExchange.assign(size_t(e.planet.grid->cells), tectonics::SurfaceExchange{});
    auto actx = planetAeolianContext(e.planet);
    const aeolian::AeolianWindStep wind = aeolian::transportSand(
        actx, e.dtYears, false, e.workers, e.stepWindExchange, e.planet.tectonics.fabric.cells);
    e.ctx.windMoved = wind.moved;
    if (wind.moved) applySurfaceStratigraphyStep(e.planet, e.stepWindExchange, e.dtYears, StratigraphicProducer::Aeolian);
}

void execEquilibratePostDryAeolian(StepExec& e) {
    const auto settleWater = [&](bool fast) { e.settleWater(fast); };
    if (e.checkFlex(equilibrateElevationAndWater(
            e.planet, e.prof, e.workers, e.planet.ocean.surfaceWater > 0.0 || e.ctx.wasWet, false, settleWater)))
        e.ctx.postGeomChanged = true;
}

bool predDepositBlackShale(const StepExec& e) noexcept {
    return e.planet.ocean.surfaceWater > 0.0 && e.dtYears > 0.0;
}

void execDepositBlackShale(StepExec& e) {
    std::vector<double> lavaM3;
    if (!e.planet.crust.magmaticCrust.empty()) {
        lavaM3.resize(e.planet.crust.magmaticCrust.size());
        for (size_t i = 0; i < lavaM3.size(); ++i) lavaM3[i] = e.planet.crust.magmaticCrust[i].lava.volume;
    }
    const double ledgerSalt = (e.planet.ledger.oceanSaltKg > 0.0 || e.planet.ocean.salinity <= 0.0)
        ? e.planet.ledger.oceanSaltKg : -1.0;
    const auto riverQ = e.ctx.hasStepRiverExchange
        ? std::span<const double>(e.planet.hydrology.mouthDischargeM3Yr) : std::span<const double>{};
    ocean::depositBlackShale({
        *e.planet.grid, e.planet.topography.elevation, e.planet.ocean, e.planet.hydrology.freshwaterLevel,
        e.planet.climate.precipitation, e.planet.crust.magmaShare, lavaM3,
        astronomy::planetaryRotationAt(e.planet.time).omegaRadPerSec,
        e.planet.climate.surfaceKelvin, e.planet.state.boilingKelvin, e.planet.state.surfacePressurePa,
        {e.planet.state.co2Bar * 1.0e5, e.planet.state.oxygenBar * 1.0e5},
        ledgerSalt, riverQ, e.planet.ice.ablationMeltM3Yr, e.dtYears,
    });
}

} // namespace derivean::planet::detail
