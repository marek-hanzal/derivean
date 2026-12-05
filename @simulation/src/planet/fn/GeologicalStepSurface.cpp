#include "planet/fn/GeologicalStepInternal.hpp"

#include "aeolian/fn/AeolianWind.hpp"
#include "coast/fn/CoastErosion.hpp"
#include "hydrology/fn/Rivers.hpp"
#include "ocean/fn/Marine.hpp"
#include "planet/fn/SurfaceContext.hpp"
#include "tectonics/fn/CrustWater.hpp"
#include "weather/fn/Climate.hpp"

#include <algorithm>

namespace derivean::planet::detail {

void runGeologicalSurfacePhase(const StepRunner& runner, GeologyStepContext& ctx,
                               std::vector<tectonics::SurfaceExchange>& stepRiverExchange,
                               std::vector<tectonics::SurfaceExchange>& stepWindExchange) {
    Planet& planet = runner.planet;
    const double dtYears = runner.dtYears;
    core::Workers* workers = runner.workers;
    profile::StepProfile* prof = runner.prof;
    const auto settleWater = [&](bool fastDrawdown) { runner.settleWater(fastDrawdown); };

    if (ctx.weathered) {
        planet.hydrology.landformExchange.resize(size_t(planet.grid->cells));
        ctx.hasDryOrFresh = planet.hydrology.freshwaterVolume > 0.0;
        for (size_t i = 0; !ctx.hasDryOrFresh && i < planet.topography.elevation.size(); ++i) {
            const double head = ocean::marineLevelAt(planet.ocean, planet.topography.elevation, i);
            if (head == ocean::DryWaterLevel || planet.topography.elevation[i] >= head) ctx.hasDryOrFresh = true;
        }
        if (ctx.hasDryOrFresh) {
            ctx.priorEroded = planet.ledger.eroded;
            ctx.priorFresh = planet.hydrology.freshwaterVolume;
            ctx.priorSurf = planet.ocean.surfaceWater;
            runner.run(NodeIdx::ErodeSurface, true, [&] {
                stepRiverExchange.assign(size_t(planet.grid->cells), tectonics::SurfaceExchange{});
                {
                    profile::ScopedTimer timer(prof ? &prof->riversUs : nullptr);
                    auto hctx = planetHydrologyContext(planet);
                    hydrology::erodeSurface(hctx, dtYears, stepRiverExchange);
                }
                applySurfaceStratigraphyStep(planet, stepRiverExchange, dtYears, StratigraphicProducer::Fluvial);
                ctx.hasStepRiverExchange = true;
            });
            runner.run(NodeIdx::ErodeCoasts, true, [&] {
                profile::ScopedTimer timer(prof ? &prof->coastsUs : nullptr);
                coast::erodeCoasts({*planet.grid, planet.topography.elevation, planet.ocean,
                                    {planet.hydrology.freshwaterCellM3, planet.hydrology.freshwaterLevel,
                                     planet.hydrology.freshwaterVolume},
                                    planet.crust, planet.tectonics.damage, planet.climate.temperature,
                                    planet.climate.surfaceKelvin, planet.mantle.omega,
                                    planet.ledger.boundWater, planet.ledger.eroded, planet.ledger.deposited},
                                   dtYears, workers, planet.hydrology.landformExchange, planet.tectonics.fabric.cells);
            });
            runner.run(NodeIdx::AeolianWet, true, [&] {
                profile::ScopedTimer timer(prof ? &prof->windUs : nullptr);
                stepWindExchange.assign(size_t(planet.grid->cells), tectonics::SurfaceExchange{});
                auto actx = planetAeolianContext(planet);
                const aeolian::AeolianWindStep wind = aeolian::transportSand(
                    actx, dtYears, true, workers, stepWindExchange, planet.tectonics.fabric.cells);
                ctx.windMoved = wind.moved;
                if (wind.moved) applySurfaceStratigraphyStep(planet, stepWindExchange, dtYears, StratigraphicProducer::Aeolian);
            });
            ctx.eroded = (planet.ledger.eroded != ctx.priorEroded) || ctx.windMoved;
            runner.run(NodeIdx::IsostasyPostErosion, ctx.eroded, [&] {
                profile::ScopedTimer timer(prof ? &prof->elevationUs : nullptr);
                if (runner.checkFlex(isostasy::updateElevation(planetElevationContext(planet), workers)))
                    ctx.postGeomChanged = true;
            });
            if (!runner.attempt.ok) return;
            ctx.beforeHydration = planet.ocean.surfaceWater;
            runner.run(NodeIdx::CrustWaterWet, true, [&] {
                profile::ScopedTimer timer(prof ? &prof->crustWaterUs : nullptr);
                tectonics::stepCrustWater(planetCrustWaterContext(planet), dtYears, workers);
            });
            const bool needEq = ctx.eroded || ctx.priorFresh > 0.0
                || planet.hydrology.freshwaterVolume != ctx.priorFresh
                || planet.ocean.surfaceWater != ctx.priorSurf
                || planet.ocean.surfaceWater != ctx.beforeHydration;
            runner.run(NodeIdx::EquilibratePostErosion, needEq, [&] {
                runner.checkFlex(equilibrateElevationAndWater(
                    planet, prof, workers, true,
                    !ctx.eroded && ctx.priorFresh == 0.0 && planet.hydrology.freshwaterVolume == 0.0,
                    settleWater, true));
            });
            return;
        }
        runner.run(NodeIdx::ClearDryRivers, true, [&] {
            std::fill(planet.hydrology.riverDischarge.begin(), planet.hydrology.riverDischarge.end(), 0.0f);
            std::fill(planet.hydrology.riverLevel.begin(), planet.hydrology.riverLevel.end(), ocean::DryWaterLevel);
        });
        ctx.beforeHydration = planet.ocean.surfaceWater;
        runner.run(NodeIdx::CrustWaterOcean, true, [&] {
            profile::ScopedTimer timer(prof ? &prof->crustWaterUs : nullptr);
            tectonics::stepCrustWater(planetCrustWaterContext(planet), dtYears, workers);
        });
        runner.run(NodeIdx::EquilibratePostOceanHydration, planet.ocean.surfaceWater != ctx.beforeHydration, [&] {
            runner.checkFlex(equilibrateElevationAndWater(planet, prof, workers, true, true, settleWater, true));
        });
        return;
    }

    std::fill(planet.hydrology.riverDischarge.begin(), planet.hydrology.riverDischarge.end(), 0.0f);
    planet.hydrology.landformExchange.resize(size_t(planet.grid->cells));
    { auto cctx = planetClimateContext(planet); weather::updateAtmosphericDatum(cctx, workers); }
    runner.run(NodeIdx::AeolianDry, true, [&] {
        profile::ScopedTimer timer(prof ? &prof->windUs : nullptr);
        stepWindExchange.assign(size_t(planet.grid->cells), tectonics::SurfaceExchange{});
        auto actx = planetAeolianContext(planet);
        const aeolian::AeolianWindStep wind = aeolian::transportSand(
            actx, dtYears, false, workers, stepWindExchange, planet.tectonics.fabric.cells);
        ctx.windMoved = wind.moved;
        if (wind.moved) applySurfaceStratigraphyStep(planet, stepWindExchange, dtYears, StratigraphicProducer::Aeolian);
    });
    runner.run(NodeIdx::EquilibratePostDryAeolian, ctx.windMoved, [&] {
        if (runner.checkFlex(equilibrateElevationAndWater(
                planet, prof, workers, planet.ocean.surfaceWater > 0.0 || ctx.wasWet, false, settleWater)))
            ctx.postGeomChanged = true;
    });
}

} // namespace derivean::planet::detail
