// Cohesive near-field verification (313 lines): timing, transport, thermal contact,
// overlapping deposits and immutable terrain are exercised by the same eruption contract.
#include "planet/fn/SurfaceContext.hpp"
#include "planet/fn/PlanetWater.hpp"
#include "terrain/fn/Terrain.hpp"
#include "petrology/fn/MeltHeat.hpp"
#include "planet/fn/DeepEarthContext.hpp"
#include "planet/fn/Planet.hpp"
#include "planet/fn/WorldQuery.hpp"
#include "tectonics/fn/CrustCut.hpp"
#include "volcanism/fn/VolcanicFlow.hpp"
#include "volcanism/fn/VolcanicFlowStep.hpp"
#include "volcanism/fn/VolcanicSource.hpp"
#include "volcanism/fn/VolcanicTerrain.hpp"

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
    volume += update.settledM3 + update.boundaryM3;
    require(!region.mobile[1].contains(volcanism::volcanicFlowCell(2, 0)), "a density current cannot appear two cells away after one interval");
    require(region.mobile[1].contains(volcanism::volcanicFlowCell(1, 0)), "the active current carries material into the downhill valley");
    for (int i = 1; i < 550 && !region.mobile[1].empty(); ++i) {
        update = volcanism::stepVolcanicMedium(region, deposits, current, 2.0, terrain, edits);
        volume += update.settledM3 + update.boundaryM3;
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
        volume += balance.settledM3 + balance.boundaryM3;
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

} // namespace

void testVolcanicFlow() {
    checkStages();
    checkValley();
    checkLava();
    checkContact();
    checkOverlap();
    checkLayeredWeather();
    checkFirstJump();
}
