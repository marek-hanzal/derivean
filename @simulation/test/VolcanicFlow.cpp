// Cohesive near-field verification (313 lines): timing, transport, thermal contact,
// overlapping deposits and immutable terrain are exercised by the same eruption contract.
#include "carbon/fn/Carbon.hpp"
#include "planet/fn/SurfaceContext.hpp"
#include "planet/fn/PlanetWater.hpp"
#include "terrain/fn/Terrain.hpp"
#include "petrology/fn/MeltHeat.hpp"
#include "planet/fn/DeepEarthContext.hpp"
#include "planet/fn/Planet.hpp"
#include "planet/fn/WorldQuery.hpp"
#include "tectonics/fn/CrustCut.hpp"
#include "volcanism/fn/VolcanicAsh.hpp"
#include "volcanism/fn/VolcanicFlow.hpp"
#include "volcanism/fn/VolcanicFlowStep.hpp"
#include "volcanism/fn/VolcanicSource.hpp"
#include "volcanism/fn/VolcanicTerrain.hpp"
#include "weather/fn/SpectralAir.hpp"

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstdlib>

using namespace derivean;
using namespace derivean::planet;

namespace {

void require(bool condition, const char* description, double observed = 0.0) {
    if (condition) return;
    std::fprintf(stderr, "VolcanicFlow FAILED: %s (%.12g)\n", description, observed);
    std::exit(1);
}

double mobileVolume(const volcanism::VolcanicFlowRegion& region, volcanism::VolcanicFlowKind kind) {
    double total = 0.0;
    for (const auto& [cell, pile] : region.mobile[size_t(kind)]) total += pile.volumeM3;
    return total;
}

void checkStages() {
    seismology::GeoSite chamber{.unitDir = {1.0, 0.0, 0.0}, .kind = seismology::GeoEventKind::Eruption, .silicic = true,
                    .chamberM3 = 20e9, .magmaSupplyM3S = 100.0, .silicaMassFraction = 0.63};
    const auto prediction = volcanism::volcanicForecast(chamber, 1.0);
    require(prediction && !prediction->ongoing && !prediction->previous && prediction->pressurePa > 0.0,
            "chamber forecast exposes the upcoming phase before opening");
    const auto& event = prediction->event;
    const auto stages = volcanism::volcanicFlowStages(event);
    const double budget = event.ashRateKgS * event.durationSec / 2600.0
        + stages.lavaRateM3S * stages.lavaDurationSeconds + stages.pyroclastRateM3S * stages.pyroclastDurationSeconds
        + stages.proximalRateM3S * event.durationSec;
    require(std::abs(budget / event.releasedVolumeM3 - 1.0) < 1e-13, "chamber releases one material budget after lofting ash", budget);
    require(stages.pyroclastStartSeconds > event.startSeconds && stages.lavaStartSeconds == event.startSeconds + event.durationSec,
            "column collapse and effusive phases have their own physical starts");
    auto now = volcanism::volcanicForecast(chamber, event.startSeconds + 1.0);
    require(now && now->ongoing && now->event.id == event.id && now->pressurePa < now->thresholdPa,
            "operating chamber releases pressure from the same event");
    now = volcanism::volcanicForecast(chamber, stages.lavaStartSeconds + 1.0);
    require(now && !now->ongoing && now->previous && now->previous->id == event.id,
            "inspector can see effusion independently of the next chamber threshold");
}

void checkValley() {
    constexpr auto current = volcanism::VolcanicFlowKind::Pyroclastic;
    constexpr double initial = 480'000.0;
    const uint32_t source = volcanism::volcanicFlowCell(0, 0);
    volcanism::VolcanicFlowRegion region;
    volcanism::VolcanicDepositRegion deposits;
    region.mobile[1][source] = {initial, 985.0, 49.0};
    const auto terrain = [](uint32_t cell) {
        const auto [x, z] = volcanism::volcanicFlowCoordinates(cell);
        const double longitudinal = -14.0 * std::clamp(x, -1, 35) + 0.7 * std::max(0, x - 35);
        const double bank = std::abs(z) <= 1 ? 5.0 * std::abs(z) : 210.0 + 8.0 * std::abs(z);
        return volcanism::VolcanicFlowGround{longitudinal + bank};
    };
    volcanism::VolcanicFlowEdits edits;
    double volume = 0.0;
    auto update = volcanism::stepVolcanicMedium(region, deposits, current, 2.0, terrain, edits);
    require(update.boundaryM3 == 0.0, "closed boundary emits zero boundary loss", update.boundaryM3);
    volume += update.settledM3;
    require(!region.mobile[1].contains(volcanism::volcanicFlowCell(2, 0)), "a density current cannot appear two cells away after one interval");
    require(region.mobile[1].contains(volcanism::volcanicFlowCell(1, 0)), "the active current carries material into the downhill valley");
    for (int i = 1; i < 550 && !region.mobile[1].empty(); ++i) {
        update = volcanism::stepVolcanicMedium(region, deposits, current, 2.0, terrain, edits);
        require(update.boundaryM3 == 0.0, "closed boundary emits zero boundary loss", update.boundaryM3);
        volume += update.settledM3;
    }
    require(std::abs((volume + mobileVolume(region, current)) / initial - 1.0) < 1e-10,
            "PDC ledger closes across transport, deposition and domain boundaries", volume);
    const auto& valley = volcanism::volcanicDepositCell(deposits, volcanism::volcanicFlowCell(12, 0));
    const auto& ridge = volcanism::volcanicDepositCell(deposits, volcanism::volcanicFlowCell(12, 3));
    require(valley.pyroclastM > 0.08 && valley.pyroclastM > 40.0 * ridge.pyroclastM,
            "a density current leaves a valley deposit and does not paint across the ridge", valley.pyroclastM);
    const auto& uphill = volcanism::volcanicDepositCell(deposits, volcanism::volcanicFlowCell(-12, 0));
    require(edits.maxX >= 15 && valley.pyroclastM > 12.0 * uphill.pyroclastM,
            "settled footprint advances downvalley", uphill.pyroclastM);
    std::printf("  [VolcanicFlow] current reached %.1f km, valley %.3f m vs ridge %.3f m\n",
                edits.maxX * volcanism::VolcanicFlowCellM / 1000.0, valley.pyroclastM, ridge.pyroclastM);
}

void checkLava() {
    constexpr auto lava = volcanism::VolcanicFlowKind::Lava;
    volcanism::VolcanicMobile mixed;
    volcanism::mixVolcanicMobile(mixed, {.volumeM3 = 40.0, .kelvin = 1430.0, .silicaMassFraction = 0.49}, 40.0);
    volcanism::mixVolcanicMobile(mixed, {.volumeM3 = 60.0, .kelvin = 1300.0, .silicaMassFraction = 0.63}, 60.0);
    const double emittedEnergy = 40.0 * petrology::meltEnthalpy(1430.0, volcanism::volcanicLavaSolidus(0.49)) + 60.0 * petrology::meltEnthalpy(1300.0, volcanism::volcanicLavaSolidus(0.63));
    const double depth = volcanism::volcanicHydraulicDepth(lava, mixed.volumeM3);
    const double skin = petrology::meltSkinDepth(depth) / depth;
    const double solidus = volcanism::volcanicLavaSolidus(mixed.silicaMassFraction);
    const double mixedEnthalpy = (1.0 - 2.0 * skin) * petrology::meltEnthalpy(mixed.kelvin, solidus)
        + skin * (petrology::meltEnthalpy(mixed.surfaceKelvin, solidus) + petrology::meltEnthalpy(mixed.baseKelvin, solidus));
    require(mixed.volumeM3 == 100.0 && std::abs(mixed.silicaMassFraction - 0.574) < 1e-12
           && std::abs(emittedEnergy - mixed.volumeM3 * mixedEnthalpy) < 1e-6,
            "the mobile mixture conserves chemical tracer and layer enthalpy", emittedEnergy - mixed.volumeM3 * mixedEnthalpy);

    volcanism::VolcanicFlowRegion region;
    volcanism::VolcanicDepositRegion deposits;
    const uint32_t source = volcanism::volcanicFlowCell(0, 0);
    constexpr double initial = 52'000.0;
    region.mobile[0][source] = {.volumeM3 = initial, .kelvin = 1423.0, .silicaMassFraction = 0.54};
    const auto terrain = [](uint32_t cell) {
        const auto [x, z] = volcanism::volcanicFlowCoordinates(cell);
        const double floor = -10.0 * std::clamp(x, -1, 6) + std::max(0, x - 6) * 4.0 + std::abs(z) * 45.0;
        return volcanism::VolcanicFlowGround{floor, x > 0 ? -8.0 : -1e5};
    };
    volcanism::VolcanicFlowEdits edits;
    double volume = 0.0;
    bool quenchedSkin = false;
    for (int i = 0; i < 7 * 7200; ++i) {
        if (region.mobile[0].empty() && region.cooling.empty()) break;
        volcanism::coolVolcanicLava(region, deposits, 12.0, edits);
        const auto balance = volcanism::stepVolcanicMedium(region, deposits, lava, 12.0, terrain, edits);
        require(balance.boundaryM3 == 0.0, "closed boundary emits zero lava boundary loss", balance.boundaryM3);
        volume += balance.settledM3;
        for (const auto& [key, body] : region.mobile[0]) {
            if (volcanism::volcanicFlowCoordinates(key)[0] <= 0) continue;
            quenchedSkin |= body.surfaceKelvin > 0.0 && body.surfaceKelvin + 10.0 < body.kelvin;
        }
    }
    require(std::abs((volume + mobileVolume(region, lava)) / initial - 1.0) < 1e-10,
            "lava ledger closes through cooling and quenching", volume);
    const auto& onLand = volcanism::volcanicDepositCell(deposits, source);
    volcanism::VolcanicDepositCell inWater;
    for (const auto& [key, ground] : region.ground) {
        if (volcanism::volcanicFlowCoordinates(key)[0] <= 0 || ground.waterM <= ground.altitudeM) continue;
        const auto& stamp = volcanism::volcanicDepositCell(deposits, key);
        if (stamp.lavaMaterial == material::Material::Hyaloclastite && stamp.lavaM > inWater.lavaM) inWater = stamp;
    }
    require(quenchedSkin && inWater.lavaM > 0.05 && inWater.lavaMaterial == material::Material::Hyaloclastite && inWater.contactSeconds == 0.0,
            "water quenches entering lava without baking the wet floor", inWater.lavaM);
    require(inWater.lavaSilicaMassFraction > 0.53 && inWater.lavaSilicaMassFraction < 0.55,
            "quenched lava retains the composition of the material that made it", inWater.lavaSilicaMassFraction);
    require(onLand.contactSeconds > 600.0 && onLand.peakContactK > 710.0, "lava transfers heat to the dry original floor", onLand.contactSeconds);
    std::printf("  [VolcanicFlow] quench %.2f m, dry contact %.0f K for %.0f effective s\n",
                inWater.lavaM, onLand.peakContactK, onLand.contactSeconds);
}

void checkContact() {
    terrain::TerrainColumn column;
    column.ground = 13.0;
    column.volcanicDeposit.lavaM = 3.0;
    column.volcanicDeposit.contactSeconds = 36'000.0;
    column.volcanicDeposit.contactTemperatureK = 1105.0;
    require(terrain::volcanicContactMaterial(material::Material::Clay, 9.98, column) == material::Material::BakedEarth,
            "contact-metamorphic change occurs below the pre-flow soil surface");
    require(terrain::volcanicContactMaterial(material::Material::Shale, 9.99, column) == material::Material::Hornfels,
            "sustained hot contact changes a suitable shale substrate into hornfels");
    require(terrain::volcanicContactMaterial(material::Material::Sand, 9.98, column) == material::Material::Sand,
            "insufficient temperature for glass leaves quartz sand intact");
    require(terrain::volcanicContactMaterial(material::Material::Clay, 10.01, column) == material::Material::Clay
        && terrain::volcanicContactMaterial(material::Material::Clay, 8.0, column) == material::Material::Clay
        && terrain::volcanicContactMaterial(material::Material::Clay, 9.98, {}) == material::Material::Clay,
            "no alteration above the original ground, deep below contact, or outside the heated footprint");
    // W4-C4: Conductive contact never inflates contactSeconds beyond physical elapsed duration,
    // and multi-tick heating through >= 0.25 m tuff diffuses without a discrete Zeno trap.
    volcanism::VolcanicDepositCell hot;
    volcanism::conductVolcanicContact(hot, 1450.0, 1200.0, 0.0, 288.0, material::Material::Soil);
    require(hot.contactSeconds > 0.0f && hot.contactSeconds <= 1200.01f && hot.peakContactK > 710.0f,
            "analytical effusivity contact heats the floor without inflating physical contact duration",
            hot.contactSeconds);
    volcanism::VolcanicDepositCell insulated;
    for (int tick = 0; tick < 6000; ++tick)
        volcanism::conductVolcanicContact(insulated, 1450.0, 12.0, 0.25, 288.0, material::Material::Tuff);
    require(insulated.heatingSeconds > 70'000.0f && insulated.contactSeconds > 100.0f,
            "multi-tick conductive heating penetrates 0.25 m insulating tuff without a Zeno trap",
            insulated.contactSeconds);
}

void checkOverlap() {
    auto west = std::make_shared<volcanism::VolcanicDepositRegion>();
    west->anchor = geometry::anchorAt({1.0, 0.0, 0.0});
    const uint32_t offset = volcanism::volcanicFlowCell(20, 0);
    const auto dir = volcanism::volcanicFlowDirection(west->anchor, offset);
    auto east = std::make_shared<volcanism::VolcanicDepositRegion>();
    east->anchor = geometry::anchorAt(dir);
    auto& mud = volcanism::editVolcanicDepositCell(*east, volcanism::volcanicFlowCell(0, 0));
    mud.pyroclastM = 6.0f;
    mud.pyroclastMaterial = mud.surfaceMaterial = material::Material::LapilliTuff;
    mud.lastLayerSeconds = 40.0;
    volcanism::VolcanicDepositSnapshot snapshot{{west, east}};
    require(volcanism::sampleVolcanicDeposit(snapshot, dir, 0.0).pyroclastM == 6.0,
            "an empty overlapping chart does not hide another source's deposit");
    auto& lava = volcanism::editVolcanicDepositCell(*west, offset);
    lava.lavaM = 3.0f;
    lava.lavaMaterial = lava.surfaceMaterial = material::Material::Basalt;
    lava.lastLayerSeconds = 60.0;
    const auto combined = volcanism::sampleVolcanicDeposit(snapshot, dir, 0.0);
    std::reverse(snapshot.regions.begin(), snapshot.regions.end());
    const auto reversed = volcanism::sampleVolcanicDeposit(snapshot, dir, 0.0);
    require(combined.lavaM == 3.0 && combined.pyroclastM == 6.0 && reversed.surfaceMaterial == material::Material::Basalt
        && reversed.lavaM == combined.lavaM && reversed.pyroclastM == combined.pyroclastM,
        "overlapping source fields add thickness and preserve the newest exposed lithology independently of region order");
    require(volcanism::sampleVolcanicDeposit(snapshot, dir, 0.0, 1).lavaM == 0.0,
            "the current's fixed floor helper can read only the other source's deposits");
}

void checkLayeredWeather() {
    volcanism::VolcanicFlowRegion dry, rainy;
    const uint32_t cell = volcanism::volcanicFlowCell(0, 0);
    dry.ground[cell] = {0.0, -1e5, 289.0, 0.0};
    rainy.ground[cell] = {0.0, -1e5, 262.0, 0.020};
    rainy.weather = {278.0, 16.0, 25e-3 / 3600.0, 0.0};
    volcanism::VolcanicDepositRegion dryStamp, iceStamp;
    volcanism::VolcanicMobile dryBody{.volumeM3 = volcanism::VolcanicCellArea * 0.4, .kelvin = 1450.0, .silicaMassFraction = 0.49};
    auto wetBody = dryBody;
    volcanism::VolcanicFlowEdits edits;
    for (int i = 0; i < 50; ++i) {
        volcanism::coolVolcanicBody(dryBody, dry, dryStamp, edits, cell, 0.4, 0.0, 0.0, 12.0);
        volcanism::coolVolcanicBody(wetBody, rainy, iceStamp, edits, cell, 0.4, 0.0, 0.0, 12.0);
    }
    const auto& ice = volcanism::volcanicDepositCell(iceStamp, cell);
    require(wetBody.surfaceKelvin < dryBody.surfaceKelvin && wetBody.surfaceKelvin < wetBody.kelvin
           && wetBody.baseKelvin < wetBody.kelvin,
           "wind, rain and icy ground cool outer lava layers while the core stays hotter", wetBody.kelvin);
    require(ice.iceMeltM > 0.0 && ice.iceMeltM <= 0.02001, "heat consumed a finite amount of actual ground ice", ice.iceMeltM);
}

void checkFirstJump() {
    auto world = makeWorld(42, 4.6e9, grid::PlanetaryGridSpec::fromLevels(4, 4, 6), 8);
    require(world.volcanicFlows.initialized && world.volcanicFlows.solvedSeconds == world.instant.seconds,
            "a freshly evolved world owns a ground-flow clock before the first command");
    const auto ventSite = std::ranges::find_if(world.geoSites,
        [](const seismology::GeoSite& site) { return site.kind == seismology::GeoEventKind::Eruption && !site.submarine; });
    require(ventSite != world.geoSites.end(), "mature terrain supplies a dry vent datum");
    const auto naturalForecast = volcanism::volcanicForecast(*ventSite, world.instant.seconds);
    require(naturalForecast && naturalForecast->event.releasedVolumeM3 > 0.0,
            "a chamber supplied by the mature geology predicts a positive release");
    // Hold the chamber conditions fixed while exercising the evolved terrain
    // and its production clock, deposit snapshots and vent refresh.
    seismology::GeoSite source = *ventSite;
    source.silicic = true;
    source.silicaMassFraction = 0.63;
    source.chamberM3 = 20e9;
    source.magmaSupplyM3S = 10'000.0;
    source.chamberBirthSeconds = world.instant.seconds;
    const auto forecast = volcanism::volcanicForecast(source, world.instant.seconds);
    require(forecast && !forecast->ongoing, "the test chamber starts with a finite recharge interval");
    // Isolate the selected vent. Weather spin-up may already have emplaced
    // flows from other sites on this evolved planet.
    world.geoSites.assign(1, source);
    world.volcanicFlows = volcanism::VolcanicFlowState{.solvedSeconds = world.instant.seconds, .initialized = true};
    world.planet.volcanicDeposits.reset();
    const auto stages = volcanism::volcanicFlowStages(forecast->event);
    const double target = stages.pyroclastStartSeconds + 97.75;
    auto whole = world;
    const auto first = planet::advanceWorldVolcanicFlows(world, target, 5);
    require(!first.ready, "a first calendar jump publishes pending physical quanta");
    volcanism::VolcanicFlowUpdate result;
    do { result = planet::advanceWorldVolcanicFlows(world, target, 13); } while (!result.ready);
    const auto oneBatch = planet::advanceWorldVolcanicFlows(whole, target, 1 << 20);
    require(oneBatch.ready && result.solvedSeconds == oneBatch.solvedSeconds
           && world.volcanicFlows.emittedM3 == whole.volcanicFlows.emittedM3,
            "one jump and multiple budgeted updates solve the same complete intervals", result.solvedSeconds - oneBatch.solvedSeconds);
    const auto before = volcanism::volcanicFlowDepositAt((world.planet).volcanicDeposits.get(), source.unitDir);
    const auto single = volcanism::volcanicFlowDepositAt((whole.planet).volcanicDeposits.get(), source.unitDir);
    require(before.pyroclastM > 0.0 && before.pyroclastM == single.pyroclastM
           && !volcanism::volcanicFlowsNear((world).volcanicFlows, source.unitDir, 2500.0, 24).empty(),
           "first jump finds an active density current and publishes its real deposit", before.pyroclastM);
    const planet::Planet old = world.planet;
    const auto later = planet::advanceWorldVolcanicFlows(world, target + 120.0, 128);
    require(later.ready && !later.changedPatches.empty() && old.volcanicDeposits != world.planet.volcanicDeposits
           && volcanism::volcanicFlowDepositAt((old).volcanicDeposits.get(), source.unitDir).pyroclastM == before.pyroclastM
           && volcanism::volcanicFlowDepositAt((world.planet).volcanicDeposits.get(), source.unitDir).pyroclastM > before.pyroclastM,
           "later flow builds a new footprint while immutable terrain snapshots retain old strata");
    [&]() { auto _c = planet::planetVolcanicVentContext(world.planet); return volcanism::locateVolcanicVents(_c); }();
    const auto& vents = world.planet.volcanism.vents;
    const auto vent = std::ranges::find_if(vents, [&](const volcanism::VolcanicVent& v) { return v.site.cell == source.cell; });
    const auto column = terrain::sampleTerrain(planet::planetTerrainContext(world.planet), source.unitDir);
    require(vent != vents.end() && std::abs(vent->site.ventElevationM + column.volcanicDeposit.lavaM +
           column.volcanicDeposit.pyroclastM - column.volcanicDeposit.iceMeltM - column.ground) < 1e-6,
           "geology refresh keeps the vent datum beneath live deposits without double counting them");
    require(tectonics::rockBudgetError(planet::planetRockBudgetInput(world.planet)) < 1e-12 && waterBudgetError(world.planet) < 1e-12,
           "live volcanic flow emission strictly conserves planetary rock and water ledgers",
           tectonics::rockBudgetError(planet::planetRockBudgetInput(world.planet)));
    const double debitedLive = world.planet.ledger.liveVolcanicFelsic + world.planet.ledger.liveVolcanicBasalt;
    const double emittedSurface = world.volcanicFlows.emittedM3[0] + world.volcanicFlows.emittedM3[1];
    require(debitedLive > emittedSurface && world.planet.crust.felsic == old.crust.felsic && world.planet.crust.basalt == old.crust.basalt,
           "live volcanic debit tracks surface flows plus airborne ash without double-crediting macro planet crust",
           debitedLive - emittedSurface);

    // W4-C4: Stratospheric volcanic plume humidity uses sub-freezing ice q_sat (Murphy & Koop 2005)
    // rather than clamping to 273.16 K triple point (800x too low).
    weather::SpectralAir stratAir = world.air;
    std::fill(stratAir.temperature.begin(), stratAir.temperature.end(), 210.0);
    const auto stratFx = volcanism::volcanicEffectsAt(stratAir, forecast->event, source.unitDir,
                                           source.ventElevationM + 10'000.0,
                                           forecast->event.startSeconds + 600.0);
    require(stratFx.humidityDelta > 0.5,
            "stratospheric eruption plume reaches high relative humidity at 210 K using ice sublimation qSat",
            stratFx.humidityDelta);
}

volcanism::VolcanicSurfaceSample flatSurfaceSample(const void* user, geometry::Vec3, double) {
    const double ground = user ? *static_cast<const double*>(user) : 100.0;
    return {.ground = ground, .water = -1e5, .temperatureK = 288.0,
            .surface = material::Material::Basalt, .preVolcanicSurface = material::Material::Basalt};
}

double depositVolumeDRE(const volcanism::VolcanicDepositRegion& region, volcanism::VolcanicFlowKind kind) {
    constexpr double PyroToDRE = 1500.0 / 2600.0;
    double total = 0.0;
    for (const auto& [key, page] : region.pages) {
        (void)key;
        for (const auto& cell : page->cells) {
            total += (kind == volcanism::VolcanicFlowKind::Lava ? double(cell.lavaM) : double(cell.pyroclastM) * PyroToDRE)
                * volcanism::VolcanicCellArea;
        }
    }
    return total;
}

void checkSingleDebitedSourceAndAshOnlyWindow() {
    planet::Planet base = evolvePlanet(42, 0.0, grid::PlanetaryGridSpec::fromLevels(2, 2, 4));
    base.crust.magmaticCrust.assign(size_t(base.grid->cells), {});
    base.ledger.interiorFelsic = 0.0;
    base.ledger.interiorBasalt = 0.0;
    base.ledger.liveVolcanicFelsic = 0.0;
    base.ledger.liveVolcanicBasalt = 0.0;

    // 1. Dry basalt 3% initial ash-only phase must NOT be skipped by advanceVolcanicFlows.
    {
        planet::Planet p = base;
        const double groundM = 500.0;
        p.crust.magmaticCrust[0].lava = {.volume = 1.0e8, .enthalpy = 4.0e17, .water = 1.0e5, .carbonMol = 1.0e11};
        seismology::GeoSite basalt{.unitDir = p.grid->centre[0], .cell = 0, .kind = seismology::GeoEventKind::Eruption,
                                   .ventElevationM = groundM, .silicic = false, .chamberM3 = 1.0e9,
                                   .magmaSupplyM3S = 1000.0, .chamberBirthSeconds = 0.0, .silicaMassFraction = 0.49};
        const auto fc = volcanism::volcanicForecast(basalt, 0.0);
        require(fc.has_value() && fc->event.ashRateKgS > 0.0, "basalt forecast emits initial ash");
        const auto stages = volcanism::volcanicFlowStages(fc->event);
        require(stages.pyroclastRateM3S == 0.0 && stages.proximalRateM3S == 0.0
                && stages.lavaStartSeconds > fc->event.startSeconds + 600.0,
                "dry basalt initial window is strictly ash-only before lava onset");

        volcanism::VolcanicFlowState state{.solvedSeconds = fc->event.startSeconds - 12.0, .initialized = true};
        volcanism::VolcanicFlowContext ctx{p.grid.get(), p.crust, p.ledger.magmaticWater, p.ledger.interiorFelsic,
                                           p.ledger.interiorBasalt, p.ledger.liveVolcanicFelsic, p.ledger.liveVolcanicBasalt,
                                           p.climate.weatherDatumM, p.volcanicDeposits, {&flatSurfaceSample, &groundM}};
        const double target = fc->event.startSeconds + 120.0;
        const std::array sites{basalt};
        volcanism::advanceVolcanicFlows(state, ctx, sites, target, 1000);
        const double expectAshKg = fc->event.ashRateKgS * (state.solvedSeconds - fc->event.startSeconds);
        const double expectAshM3 = expectAshKg / 2600.0;
        require(state.emittedAshKg > 0.0 && std::abs(state.emittedAshKg - expectAshKg) <= 1e-12 * expectAshKg
                && std::abs(p.ledger.liveVolcanicBasalt - expectAshM3) <= 1e-12 * expectAshM3,
                "dry basalt ash-only phase is debited and never skipped", state.emittedAshKg);
    }

    // 2. Single debited source with scale s = 0, 0.5, 1.0: exact mass conservation in DRE m3 & kg
    //    between debited source and emitted(ash + lava + flow + proximal), and zero local plume
    //    effects when s == 0.
    const double groundM = 500.0;
    seismology::GeoSite silicic{.unitDir = base.grid->centre[0], .cell = 0, .kind = seismology::GeoEventKind::Eruption,
                                .ventElevationM = groundM, .silicic = true, .chamberM3 = 20.0e9,
                                .magmaSupplyM3S = 10'000.0, .chamberBirthSeconds = 0.0, .silicaMassFraction = 0.63};
    const auto fc = volcanism::volcanicForecast(silicic, 0.0);
    require(fc.has_value(), "silicic site forecasts eruption");
    const auto stages = volcanism::volcanicFlowStages(fc->event);
    const double t0 = std::floor(stages.pyroclastStartSeconds / 12.0) * 12.0;
    const double t1 = t0 + 120.0;
    const double nomCurrent = stages.pyroclastRateM3S * std::max(0.0, std::min(t1, stages.pyroclastStartSeconds + stages.pyroclastDurationSeconds) - std::max(t0, stages.pyroclastStartSeconds));
    const double nomProx = stages.proximalRateM3S * std::max(0.0, std::min(t1, fc->event.startSeconds + fc->event.durationSec) - std::max(t0, fc->event.startSeconds));
    const double nomAshM3 = (fc->event.ashRateKgS / 2600.0) * std::max(0.0, std::min(t1, fc->event.startSeconds + fc->event.durationSec) - std::max(t0, fc->event.startSeconds));
    const double nomLava = stages.lavaRateM3S * std::max(0.0, std::min(t1, stages.lavaStartSeconds + stages.lavaDurationSeconds) - std::max(t0, stages.lavaStartSeconds));
    const double nomTotalM3 = nomCurrent + nomProx + nomAshM3 + nomLava;

    const std::array sites{silicic};
    for (const double s : {0.0, 0.5, 1.0}) {
        planet::Planet p = base;
        const double stockVol = s * nomTotalM3;
        const double solidus = volcanism::volcanicLavaSolidus(0.63);
        const double stockE = stockVol * 2600.0 * (petrology::meltEnthalpy(1250.0, solidus) - petrology::meltEnthalpy(288.0, solidus));
        p.crust.magmaticCrust[0].felsic = {.volume = stockVol, .enthalpy = stockE, .water = 0.0, .carbonMol = 0.0};
        volcanism::VolcanicFlowState state{.solvedSeconds = t0, .initialized = true};
        volcanism::VolcanicFlowContext ctx{p.grid.get(), p.crust, p.ledger.magmaticWater, p.ledger.interiorFelsic,
                                           p.ledger.interiorBasalt, p.ledger.liveVolcanicFelsic, p.ledger.liveVolcanicBasalt,
                                           p.climate.weatherDatumM, p.volcanicDeposits, {&flatSurfaceSample, &groundM}};
        volcanism::advanceVolcanicFlows(state, ctx, sites, t1, 1000);

        weather::SpectralAir air = weather::makeSpectralAir(planet::planetSpectralAirContext(p), 8);
        air.storms.clear();
        volcanism::VolcanicAshContext ashCtx{p.climate.weatherDatumM, p.volcanicDeposits.get(),
                                             {&flatSurfaceSample, &groundM}, &state};
        volcanism::advanceVolcanicForcing(air, ashCtx, sites, t0, t1 - t0);

        const double debitedM3 = p.ledger.liveVolcanicFelsic + p.ledger.liveVolcanicBasalt;
        const double emittedSurfaceM3 = state.emittedM3[0] + state.emittedM3[1];
        const double emittedTotalM3 = emittedSurfaceM3 + air.volcanic.emittedKg / 2600.0;
        const double emittedTotalKg = emittedSurfaceM3 * 2600.0 + air.volcanic.emittedKg;
        require(std::abs(debitedM3 - s * nomTotalM3) <= 1e-10 * std::max(1.0, nomTotalM3),
                "debited volume matches exact s * R", debitedM3 - s * nomTotalM3);
        require(std::abs(emittedTotalM3 - debitedM3) <= 1e-10 * std::max(1.0, nomTotalM3)
                && std::abs(emittedTotalKg - debitedM3 * 2600.0) <= 1e-10 * std::max(1.0, nomTotalM3 * 2600.0),
                "emitted(ash + lava + flow + proximal) equals debited in DRE m3 and kg", emittedTotalM3 - debitedM3);
        require(std::abs(air.volcanic.emittedKg - state.emittedAshKg) <= 1e-10 * std::max(1.0, nomAshM3 * 2600.0),
                "atmospheric ash equals authoritative debited ash", air.volcanic.emittedKg - state.emittedAshKg);
        if (s == 0.0) {
            require(air.volcanic.emittedKg == 0.0 && air.volcanic.puffs.empty() && air.volcanic.sources.empty(),
                    "depleted source (s == 0) emits zero atmospheric ash and zero puffs");
            const std::array evs{fc->event};
            const auto amb = weather::sampleAmbientSpectralAir(air, silicic.unitDir, groundM - air.volcanic.datumM);
            const auto loc = volcanism::sampleVolcanicSpectralAir(air, silicic.unitDir, groundM - air.volcanic.datumM,
                                                                  evs, 0.5 * (t0 + t1), &state);
            require(loc.temperature == amb.temperature && loc.humidity == amb.humidity && loc.cloudCover == amb.cloudCover,
                    "depleted source (s == 0) adds zero local heat, vapour, or cloud cover");
        }
    }
    std::printf("  [VolcanicFlow] single-source debit (s=0,0.5,1) & dry-basalt ash-only window PASS\n");
}

void checkChamberEnthalpyAndCarbonDebit() {
    planet::Planet base = evolvePlanet(42, 0.0, grid::PlanetaryGridSpec::fromLevels(2, 2, 4));
    base.crust.magmaticCrust.assign(size_t(base.grid->cells), {});
    base.ledger.interiorFelsic = 0.0;
    base.ledger.interiorBasalt = 0.0;
    const double groundM = 400.0;

    seismology::GeoSite basalt{.unitDir = base.grid->centre[0], .cell = 0, .kind = seismology::GeoEventKind::Eruption,
                               .ventElevationM = groundM, .silicic = false, .chamberM3 = 1.0e9,
                               .magmaSupplyM3S = 1000.0, .chamberBirthSeconds = 0.0, .silicaMassFraction = 0.49};
    const auto fc = volcanism::volcanicForecast(basalt, 0.0);
    require(fc.has_value(), "basalt forecast exists for enthalpy/carbon test");
    const auto stages = volcanism::volcanicFlowStages(fc->event);
    const double tLava = std::ceil(stages.lavaStartSeconds / 12.0) * 12.0;
    const double stepVol = stages.lavaRateM3S * 12.0;
    require(stepVol > 0.0, "effusive lava step has positive volume");
    const std::array sites{basalt};

    // 1. Carbon debit on partial & full chamber depletion: zero stranded CO2 at V == 0 & exact carbon conservation.
    {
        planet::Planet p = base;
        const double chamberV = 1.5 * stepVol;
        const double chamberC = 1.0e14;
        const double solidus = volcanism::volcanicLavaSolidus(0.49);
        const double chamberE = chamberV * 2600.0 * (petrology::meltEnthalpy(1440.0, solidus) - petrology::meltEnthalpy(288.0, solidus));
        p.crust.magmaticCrust[0].lava = {.volume = chamberV, .enthalpy = chamberE, .water = 1.0e4, .carbonMol = chamberC};
        p.carbon.inventoryMol += chamberC;
        p.ledger.magmaticWater = 1.0e4;

        double outgassedC = 0.0;
        volcanism::VolcanicFlowState state{.solvedSeconds = tLava, .initialized = true};
        volcanism::VolcanicFlowContext ctx{p.grid.get(), p.crust, p.ledger.magmaticWater, p.ledger.interiorFelsic,
                                           p.ledger.interiorBasalt, p.ledger.liveVolcanicFelsic, p.ledger.liveVolcanicBasalt,
                                           p.climate.weatherDatumM, p.volcanicDeposits, {&flatSurfaceSample, &groundM},
                                           &p.state.co2Bar, &outgassedC};

        volcanism::advanceVolcanicFlows(state, ctx, sites, tLava + 12.0, 100);
        const double expectFrac = stepVol / chamberV;
        require(std::abs(outgassedC - expectFrac * chamberC) <= 1e-12 * chamberC
                && std::abs(p.crust.magmaticCrust[0].lava.carbonMol - (1.0 - expectFrac) * chamberC) <= 1e-12 * chamberC
                && carbon::carbonBudgetError(planet::planetCarbonView(p)) < 1e-12,
                "partial chamber debit outgasses exact f * C and conserves planetary carbon",
                carbon::carbonBudgetError(planet::planetCarbonView(p)));

        volcanism::advanceVolcanicFlows(state, ctx, sites, tLava + 24.0, 100);
        const auto& drained = p.crust.magmaticCrust[0].lava;
        require(drained.volume == 0.0 && drained.carbonMol == 0.0 && drained.enthalpy == 0.0 && drained.water == 0.0
                && std::abs(outgassedC - chamberC) <= 1e-12 * chamberC
                && carbon::carbonBudgetError(planet::planetCarbonView(p)) < 1e-12,
                "full chamber depletion leaves zero stranded CO2/water/enthalpy and conserves carbon",
                drained.carbonMol);
    }

    // 2. Two chambers with identical silica & volume but different enthalpy produce distinct erupted temperatures
    //    matching their exact debited f * E.
    const auto runChamberTemp = [&](double targetK) {
        planet::Planet p = base;
        const double chamberV = 10.0 * stepVol;
        const double solidus = volcanism::volcanicLavaSolidus(0.49);
        const double chamberE = chamberV * 2600.0 * (petrology::meltEnthalpy(targetK, solidus) - petrology::meltEnthalpy(288.0, solidus));
        p.crust.magmaticCrust[0].lava = {.volume = chamberV, .enthalpy = chamberE, .water = 0.0, .carbonMol = 0.0};
        volcanism::VolcanicFlowState state{.solvedSeconds = tLava, .initialized = true};
        volcanism::VolcanicFlowContext ctx{p.grid.get(), p.crust, p.ledger.magmaticWater, p.ledger.interiorFelsic,
                                           p.ledger.interiorBasalt, p.ledger.liveVolcanicFelsic, p.ledger.liveVolcanicBasalt,
                                           p.climate.weatherDatumM, p.volcanicDeposits, {&flatSurfaceSample, &groundM}};
        volcanism::advanceVolcanicFlows(state, ctx, sites, tLava + 12.0, 100);
        const double f = stepVol / chamberV;
        require(std::abs(state.debitedEnthalpyJ - f * chamberE) <= 1e-12 * (f * chamberE),
                "debited chamber enthalpy matches exact f * E", state.debitedEnthalpyJ - f * chamberE);
        double maxLavaK = 0.0;
        for (const auto& [cell, body] : state.regions.at(0).mobile[0]) maxLavaK = std::max(maxLavaK, body.kelvin);
        return std::pair{maxLavaK, state.debitedEnthalpyJ};
    };
    const auto [hotK, hotE] = runChamberTemp(1540.0);
    const auto [coolK, coolE] = runChamberTemp(1310.0);
    require(hotK > coolK + 180.0 && hotE > coolE,
            "identical silica/volume chambers with different E produce distinct erupted melt temperatures", hotK - coolK);
    std::printf("  [VolcanicFlow] chamber enthalpy T_hot=%.1f K vs T_cool=%.1f K & CO2 conservation PASS\n", hotK, coolK);
}

void checkIntervalSplittingInvariance() {
    planet::Planet base = evolvePlanet(42, 0.0, grid::PlanetaryGridSpec::fromLevels(2, 2, 4));
    base.crust.magmaticCrust.assign(size_t(base.grid->cells), {});
    const double groundM = 500.0;

    // Site 0: silicic eruption providing an active pyroclastic flow across [B, B+12] (2s substeps).
    seismology::GeoSite pyroSite{.unitDir = base.grid->centre[0], .cell = 0, .kind = seismology::GeoEventKind::Eruption,
                                 .ventElevationM = groundM, .silicic = true, .chamberM3 = 20.0e9,
                                 .magmaSupplyM3S = 10'000.0, .chamberBirthSeconds = 0.0, .silicaMassFraction = 0.63};
    const auto pyroFc = volcanism::volcanicForecast(pyroSite, 0.0);
    require(pyroFc.has_value(), "pyroclastic site forecasts eruption");
    const auto pyroStages = volcanism::volcanicFlowStages(pyroFc->event);
    const double B = std::ceil((pyroStages.pyroclastStartSeconds + 60.0) / 12.0) * 12.0;

    // Site 1: basalt eruption whose effusive lava phase ends strictly at B + 5.25 s.
    seismology::GeoSite lavaSite{.unitDir = base.grid->centre[1], .cell = 1, .kind = seismology::GeoEventKind::Eruption,
                                 .ventElevationM = groundM, .silicic = false, .chamberM3 = 1.0e9,
                                 .magmaSupplyM3S = 1.0, .chamberBirthSeconds = 0.0, .silicaMassFraction = 0.49};
    const auto probeLava = volcanism::volcanicForecast(lavaSite, 0.0);
    require(probeLava.has_value(), "lava site forecasts eruption");
    const auto probeStages = volcanism::volcanicFlowStages(probeLava->event);
    const double lavaSpanFromBirth = (probeStages.lavaStartSeconds + probeStages.lavaDurationSeconds) - lavaSite.chamberBirthSeconds;
    lavaSite.chamberBirthSeconds = (B + 5.25) - lavaSpanFromBirth;
    const auto checkLavaFc = volcanism::volcanicForecast(lavaSite, lavaSite.chamberBirthSeconds);
    require(checkLavaFc.has_value(), "aligned lava site forecasts eruption");
    const auto alignedStages = volcanism::volcanicFlowStages(checkLavaFc->event);
    require(std::abs((alignedStages.lavaStartSeconds + alignedStages.lavaDurationSeconds) - (B + 5.25)) < 1e-6,
            "aligned lava eruption ends at B + 5.25 s", (alignedStages.lavaStartSeconds + alignedStages.lavaDurationSeconds) - B);

    const std::array sites{pyroSite, lavaSite};
    auto runSplit = [&](std::initializer_list<double> targets) {
        planet::Planet p = base;
        volcanism::VolcanicFlowState state{.solvedSeconds = B, .initialized = true};
        volcanism::VolcanicFlowContext ctx{p.grid.get(), p.crust, p.ledger.magmaticWater, p.ledger.interiorFelsic,
                                           p.ledger.interiorBasalt, p.ledger.liveVolcanicFelsic, p.ledger.liveVolcanicBasalt,
                                           p.climate.weatherDatumM, p.volcanicDeposits, {&flatSurfaceSample, &groundM}};
        for (double t : targets) volcanism::advanceVolcanicFlows(state, ctx, sites, t, 1000);
        return std::pair{std::move(state), std::move(p)};
    };

    const auto [wholeState, wholePlanet] = runSplit({B + 12.0});
    const auto [halfState, halfPlanet] = runSplit({B + 6.0, B + 12.0});
    const auto [fineState, finePlanet] = runSplit({B + 2.0, B + 4.0, B + 6.0, B + 8.0, B + 10.0, B + 12.0});

    const double expectLavaM3 = alignedStages.lavaRateM3S * 5.25;
    require(wholeState.emittedM3[0] > 0.0 && std::abs(wholeState.emittedM3[0] - expectLavaM3) <= 1e-10 * expectLavaM3,
            "B -> B+12 emits exact 5.25 * lavaRate", wholeState.emittedM3[0]);
    const auto compareRuns = [&](const volcanism::VolcanicFlowState& other, const planet::Planet& otherP, const char* label) {
        require(std::abs(other.emittedM3[0] - wholeState.emittedM3[0]) <= 1e-12 * wholeState.emittedM3[0]
                && std::abs(other.emittedM3[1] - wholeState.emittedM3[1]) <= 1e-12 * std::max(1.0, wholeState.emittedM3[1])
                && std::abs(other.emittedAshM3 - wholeState.emittedAshM3) <= 1e-12 * std::max(1.0, wholeState.emittedAshM3)
                && std::abs(otherP.ledger.liveVolcanicBasalt - wholePlanet.ledger.liveVolcanicBasalt) <= 1e-12 * std::max(1.0, wholePlanet.ledger.liveVolcanicBasalt)
                && std::abs(otherP.ledger.liveVolcanicFelsic - wholePlanet.ledger.liveVolcanicFelsic) <= 1e-12 * std::max(1.0, wholePlanet.ledger.liveVolcanicFelsic)
                && std::abs(mobileVolume(other.regions.at(1), volcanism::VolcanicFlowKind::Lava)
                            - mobileVolume(wholeState.regions.at(1), volcanism::VolcanicFlowKind::Lava)) <= 1e-10,
                label, other.emittedM3[0] - wholeState.emittedM3[0]);
        const auto dWhole = volcanism::volcanicFlowDepositAt(wholePlanet.volcanicDeposits.get(), pyroSite.unitDir);
        const auto dOther = volcanism::volcanicFlowDepositAt(otherP.volcanicDeposits.get(), pyroSite.unitDir);
        require(std::abs(dOther.pyroclastM - dWhole.pyroclastM) <= 1e-6, label, dOther.pyroclastM - dWhole.pyroclastM);
    };
    compareRuns(halfState, halfPlanet, "B -> B+6 -> B+12 matches B -> B+12 bit-consistently");
    compareRuns(fineState, finePlanet, "6x 2s substeps match B -> B+12 bit-consistently");
    std::printf("  [VolcanicFlow] interval-splitting invariance (5.25s lava=%.1f m3) PASS\n", wholeState.emittedM3[0]);
}

void checkClosedBoundaryAndWaterIceHeat() {
    // 1. Closed reflective boundary: zero rock lost across local patch rim for both lava & pyroclastic flows.
    const uint32_t rimCell = volcanism::volcanicFlowCell(volcanism::VolcanicFlowHalfCells, 0);
    const auto steepOutward = [](uint32_t cell) {
        const auto [x, z] = volcanism::volcanicFlowCoordinates(cell);
        return volcanism::VolcanicFlowGround{-20.0 * double(x) + 15.0 * std::abs(z)};
    };
    {
        volcanism::VolcanicFlowRegion region;
        volcanism::VolcanicDepositRegion deposits;
        constexpr double initial = 45'000.0;
        region.mobile[0][rimCell] = {.volumeM3 = initial, .kelvin = 1440.0, .silicaMassFraction = 0.49};
        volcanism::VolcanicFlowEdits edits;
        double boundary = 0.0;
        for (int i = 0; i < 600 && !region.mobile[0].empty(); ++i) {
            const auto bal = volcanism::stepVolcanicMedium(region, deposits, volcanism::VolcanicFlowKind::Lava, 12.0, steepOutward, edits);
            boundary += bal.boundaryM3;
        }
        const double inDeposits = depositVolumeDRE(deposits, volcanism::VolcanicFlowKind::Lava);
        const double inMobile = mobileVolume(region, volcanism::VolcanicFlowKind::Lava);
        require(boundary == 0.0 && std::abs((inDeposits + inMobile) / initial - 1.0) < 1e-6,
                "rim lava loses zero mass across boundary and stays 100% in mobile + deposited storage",
                (inDeposits + inMobile) / initial - 1.0);
    }
    {
        volcanism::VolcanicFlowRegion region;
        volcanism::VolcanicDepositRegion deposits;
        constexpr double initial = 180'000.0;
        region.mobile[1][rimCell] = {.volumeM3 = initial, .kelvin = 1020.0, .headM = 80.0, .velocityX = 25.0};
        volcanism::VolcanicFlowEdits edits;
        double boundary = 0.0;
        for (int i = 0; i < 300 && !region.mobile[1].empty(); ++i) {
            const auto bal = volcanism::stepVolcanicMedium(region, deposits, volcanism::VolcanicFlowKind::Pyroclastic, 2.0, steepOutward, edits);
            boundary += bal.boundaryM3;
        }
        const double inDeposits = depositVolumeDRE(deposits, volcanism::VolcanicFlowKind::Pyroclastic);
        const double inMobile = mobileVolume(region, volcanism::VolcanicFlowKind::Pyroclastic);
        require(boundary == 0.0 && std::abs((inDeposits + inMobile) / initial - 1.0) < 1e-5,
                "rim PDC loses zero mass across boundary and stays 100% in mobile + deposited storage",
                (inDeposits + inMobile) / initial - 1.0);
    }

    // 2. Explicit heat transferred to liquid water (waterHeatJ / steamMassKg) & glacier ice (iceHeatJ / meltWaterM3).
    {
        const uint32_t cell = volcanism::volcanicFlowCell(0, 0);
        volcanism::VolcanicFlowRegion wetRegion;
        wetRegion.ground[cell] = {.altitudeM = 0.0, .waterM = 5.0, .groundTemperatureK = 290.0, .iceM = 0.0};
        volcanism::VolcanicDepositRegion wetDeposits;
        volcanism::VolcanicFlowEdits edits;
        volcanism::VolcanicMobile body{.volumeM3 = volcanism::VolcanicCellArea * 0.5, .kelvin = 1420.0, .silicaMassFraction = 0.49};
        const auto cool = volcanism::coolVolcanicBody(body, wetRegion, wetDeposits, edits, cell, 0.5, 5.0, 0.0, 12.0);
        const double sumOut = cool.groundHeatJ + cool.airHeatJ + cool.waterHeatJ + cool.iceHeatJ;
        require(cool.lavaHeatLostJ > 0.0 && cool.waterHeatJ > 0.0 && cool.steamMassKg > 0.0
                && std::abs(sumOut - cool.lavaHeatLostJ) <= 1e-9 * cool.lavaHeatLostJ,
                "submerged lava cooling accounts explicitly for water heat and flashed steam with zero dropped heat",
                sumOut - cool.lavaHeatLostJ);
    }
    {
        const uint32_t cell = volcanism::volcanicFlowCell(0, 0);
        volcanism::VolcanicFlowRegion iceRegion;
        iceRegion.ground[cell] = {.altitudeM = 0.0, .waterM = -1e5, .groundTemperatureK = 263.15, .iceM = 2.0, .substrate = material::Material::Ice};
        volcanism::VolcanicDepositRegion iceDeposits;
        volcanism::VolcanicFlowEdits edits;
        volcanism::VolcanicMobile body{.volumeM3 = volcanism::VolcanicCellArea * 0.5, .kelvin = 1420.0, .silicaMassFraction = 0.49};
        const auto cool = volcanism::coolVolcanicBody(body, iceRegion, iceDeposits, edits, cell, 0.5, 0.0, 0.0, 12.0);
        const auto& stamp = volcanism::volcanicDepositCell(iceDeposits, cell);
        const double sumOut = cool.groundHeatJ + cool.airHeatJ + cool.waterHeatJ + cool.iceHeatJ;
        const double expectMeltWater = double(stamp.iceMeltM) * volcanism::VolcanicCellArea * 0.917;
        require(cool.iceHeatJ > 0.0 && cool.meltWaterM3 > 0.0
                && std::abs(cool.meltWaterM3 - expectMeltWater) <= 1e-6 * expectMeltWater
                && std::abs(sumOut - cool.lavaHeatLostJ) <= 1e-9 * cool.lavaHeatLostJ,
                "glacier lava cooling accounts explicitly for ice meltwater and closes heat balance",
                cool.meltWaterM3 - expectMeltWater);
    }
    std::printf("  [VolcanicFlow] closed boundary & explicit water/ice thermal-mass outputs PASS\n");
}

void checkGroundCacheInvalidationAndWeatherBatch() {
    planet::Planet base = evolvePlanet(42, 0.0, grid::PlanetaryGridSpec::fromLevels(2, 2, 4));
    base.crust.magmaticCrust.assign(size_t(base.grid->cells), {});
    double groundM = 100.0;
    seismology::GeoSite basalt{.unitDir = base.grid->centre[0], .cell = 0, .kind = seismology::GeoEventKind::Eruption,
                               .ventElevationM = groundM, .silicic = false, .chamberM3 = 1.0e9,
                               .magmaSupplyM3S = 1000.0, .chamberBirthSeconds = 0.0, .silicaMassFraction = 0.49};
    const auto fc = volcanism::volcanicForecast(basalt, 0.0);
    require(fc.has_value(), "basalt forecast exists for cache/weather test");
    const auto stages = volcanism::volcanicFlowStages(fc->event);
    const double t0 = std::ceil(stages.lavaStartSeconds / 12.0) * 12.0;
    const std::array sites{basalt};

    // 1. Ground cache invalidation on geologyRevision change.
    {
        planet::Planet p = base;
        volcanism::VolcanicFlowState state{.solvedSeconds = t0, .initialized = true};
        volcanism::VolcanicFlowContext ctx{p.grid.get(), p.crust, p.ledger.magmaticWater, p.ledger.interiorFelsic,
                                           p.ledger.interiorBasalt, p.ledger.liveVolcanicFelsic, p.ledger.liveVolcanicBasalt,
                                           p.climate.weatherDatumM, p.volcanicDeposits, {&flatSurfaceSample, &groundM}};
        ctx.geologyRevision = 1;
        volcanism::advanceVolcanicFlows(state, ctx, sites, t0 + 12.0, 100);
        const uint32_t center = volcanism::volcanicFlowCell(0, 0);
        require(state.regions.at(0).ground.at(center).altitudeM == 100.0, "ground cache records initial elevation");
        groundM = 165.0;
        ctx.geologyRevision = 2;
        volcanism::advanceVolcanicFlows(state, ctx, sites, t0 + 24.0, 100);
        for (const auto& [cell, g] : state.regions.at(0).ground) {
            (void)cell;
            require(g.altitudeM == 165.0, "geologyRevision invalidates all stale cached ground cells", g.altitudeM);
        }
    }

    // 2. Multi-step weather batch invariance & no stale 288 K fallback on fresh region.
    groundM = 100.0;
    weather::SpectralAir air0 = weather::makeSpectralAir(planet::planetSpectralAirContext(base), 8);
    air0.storms.clear();
    air0.timeSeconds = t0;
    std::fill(air0.temperature.begin(), air0.temperature.end(), 235.0);
    std::fill(air0.eastWind.begin(), air0.eastWind.end(), 3.0);
    std::fill(air0.northWind.begin(), air0.northWind.end(), 0.0);
    std::fill(air0.precipitation.begin(), air0.precipitation.end(), 0.0);

    weather::SpectralAir air1 = air0;
    air1.timeSeconds = t0 + 900.0;
    std::fill(air1.temperature.begin(), air1.temperature.end(), 315.0);
    std::fill(air1.eastWind.begin(), air1.eastWind.end(), 25.0);
    std::fill(air1.precipitation.begin(), air1.precipitation.end(), 20e-3 / 3600.0);

    auto makeCtx = [&](planet::Planet& p) {
        return volcanism::VolcanicFlowContext{p.grid.get(), p.crust, p.ledger.magmaticWater, p.ledger.interiorFelsic,
                                              p.ledger.interiorBasalt, p.ledger.liveVolcanicFelsic, p.ledger.liveVolcanicBasalt,
                                              p.climate.weatherDatumM, p.volcanicDeposits, {&flatSurfaceSample, &groundM}};
    };

    // Run A: interleaved single weather step per flow advance.
    planet::Planet pA = base;
    volcanism::VolcanicFlowState sA{.solvedSeconds = t0, .initialized = true};
    auto ctxA = makeCtx(pA);
    volcanism::advanceVolcanicFlows(sA, ctxA, sites, t0 + 900.0, 2000, &air0);
    volcanism::advanceVolcanicFlows(sA, ctxA, sites, t0 + 1800.0, 2000, &air1);

    // Run B: batched via recordVolcanicFlowWeather + single flow advance with final air1.
    planet::Planet pB = base;
    volcanism::VolcanicFlowState sB{.solvedSeconds = t0, .initialized = true};
    auto ctxB = makeCtx(pB);
    volcanism::recordVolcanicFlowWeather(sB, ctxB, sites, air0);
    volcanism::recordVolcanicFlowWeather(sB, ctxB, sites, air1);
    volcanism::advanceVolcanicFlows(sB, ctxB, sites, t0 + 1800.0, 4000, &air1);

    // Run C: batched via ctx.weatherBatch span + single flow advance with final air1.
    planet::Planet pC = base;
    volcanism::VolcanicFlowState sC{.solvedSeconds = t0, .initialized = true};
    auto ctxC = makeCtx(pC);
    const std::array<const weather::SpectralAir*, 2> batch{&air0, &air1};
    ctxC.weatherBatch = batch;
    volcanism::advanceVolcanicFlows(sC, ctxC, sites, t0 + 1800.0, 4000, &air1);

    require(sB.lavaHeatLostJ == sA.lavaHeatLostJ && sB.airHeatJ == sA.airHeatJ && sB.groundHeatJ == sA.groundHeatJ
            && sC.lavaHeatLostJ == sA.lavaHeatLostJ && sC.airHeatJ == sA.airHeatJ && sC.groundHeatJ == sA.groundHeatJ,
            "batched weather history matches interleaved weather bit-exact", sB.lavaHeatLostJ - sA.lavaHeatLostJ);

    // Run D: fresh region under future-timestamped air (no prior history) must sample real ambient air
    // instead of falling back to hardcoded 288 K / 0 wind / 0 rain defaults.
    weather::SpectralAir airFuture = air0;
    airFuture.timeSeconds = t0 + 900.0;
    std::fill(airFuture.eastWind.begin(), airFuture.eastWind.end(), 25.0);
    planet::Planet pD = base;
    volcanism::VolcanicFlowState sD{.solvedSeconds = t0, .initialized = true};
    auto ctxD = makeCtx(pD);
    volcanism::advanceVolcanicFlows(sD, ctxD, sites, t0 + 24.0, 100, &airFuture);
    const auto expectAmb = weather::sampleAmbientSpectralAir(airFuture, basalt.unitDir, groundM - pD.climate.weatherDatumM);
    require(std::abs(sD.regions.at(0).weather.airTemperatureK - expectAmb.temperature) < 1e-9
            && std::abs(sD.regions.at(0).weather.airTemperatureK - 288.0) > 20.0
            && sD.regions.at(0).weather.windMps > 10.0,
            "fresh region under batched future weather samples real ambient air instead of hardcoded 288 K default",
            sD.regions.at(0).weather.airTemperatureK);
    std::printf("  [VolcanicFlow] ground cache invalidation & multi-step weather batch parity PASS\n");
}

} // namespace

void testVolcanicFlow() {
    checkStages();
    checkValley();
    checkLava();
    checkContact();
    checkOverlap();
    checkLayeredWeather();
    checkSingleDebitedSourceAndAshOnlyWindow();
    checkChamberEnthalpyAndCarbonDebit();
    checkIntervalSplittingInvariance();
    checkClosedBoundaryAndWaterIceHeat();
    checkGroundCacheInvalidationAndWeatherBatch();
    checkFirstJump();
}
