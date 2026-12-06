// Shared spherical engine fixtures exercise boot, streaming, terrain, water and frame reanchoring (~940 lines).
#include "planet/fn/Planet.hpp"
#include "planet/fn/SurfaceContext.hpp"
#include "planet/fn/WorldSnapshot.hpp"
#include "game/fn/GameWater.hpp"
#include "terrain/fn/Terrain.hpp"
#include "game/fn/ImpactExcavation.hpp"
#include "tsunami/fn/Tsunami.hpp"
#include "weather/constant/Weather.hpp"
#include "weather/fn/SpectralAir.hpp"
#include "grid/fn/IcoGrid.hpp"
#include "game/type/Game.hpp"
#include "game/type/GameVolcano.hpp"
#include "game/type/Player.hpp"
#include "game/type/TerrainEdits.hpp"
#include "game/type/WorldProjection.hpp"
#include "volcanism/fn/VolcanicSource.hpp"
#include "water/type/WaterTransfer.hpp"
#include "Expect.hpp"

#include <chrono>
#include <cmath>
#include <cstdio>
#include <thread>

using namespace derivean;

namespace {

Command idleCommand(double dt = 1.0 / 60.0) {
    Command cmd{};
    cmd.elapsed = dt;
    cmd.active = true;
    cmd.direction = {0, 0, -1};
    return cmd;
}

const planet::Planet& sharedL5Planet() {
    static const planet::Planet planet = [] {
        core::Workers workers(std::max(1u, std::thread::hardware_concurrency()));
        return planet::evolveStandardPlanet(42, 4.6e9, &workers);
    }();
    return planet;
}

void testSphereBootAndStreaming() {
    const planet::Planet& shared = sharedL5Planet();
    const auto t0 = std::chrono::steady_clock::now();
    PlanetOptions opts{};
    opts.seed = 42;
    opts.age = 4.6e9;
    opts.cubeReach = 64;
    opts.checkpointPublished = true;
    Game game(opts, &shared);
    const double bootMs = std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - t0).count();

#if defined(__has_feature)
#if !__has_feature(address_sanitizer) && !__has_feature(thread_sanitizer)
    expect(bootMs < 5000.0, "Sphere-first Game must boot in < 5 s");
#endif
#elif !defined(__SANITIZE_ADDRESS__) && !defined(__SANITIZE_THREAD__)
    expect(bootMs < 5000.0, "Sphere-first Game must boot in < 5 s");
#endif
    expect(std::abs(geometry::length(game.anchor.up) - 1.0) < 1e-12, "Tangent anchor up must be unit");
    expect(std::abs(geometry::dot(game.anchor.east, game.anchor.up)) < 1e-12, "Tangent anchor east ⊥ up");
    expect(std::abs(geometry::dot(game.anchor.south, game.anchor.up)) < 1e-12, "Tangent anchor south ⊥ up");

    Frame frame{};
    for (int step = 0; step < 60; ++step) {
        frame = advance(game, idleCommand());
        if (frame.streamingReady && !frame.cubes.added.empty()) break;
        std::this_thread::sleep_for(std::chrono::milliseconds(5));
    }
    expect(frame.streamingReady, "Streaming must become ready quickly on sphere-first engine");
    expect(frame.ground.has_value(), "Frame must report simulated spherical ground height");
    expect(std::abs(std::hypot(frame.sun[0], frame.sun[1], frame.sun[2]) - 1.0) < 1e-6, "S2 Sun vector must be unit");
    expect(std::abs(std::hypot(frame.moon[0], frame.moon[1], frame.moon[2]) - 1.0) < 1e-6, "S2 Moon vector must be unit");
    expect(frame.sphere.radius == geometry::PlanetRadius, "Frame must report Earth radius");
    expect(frame.sphere.digFloor >= 2500.0, "Frame must report physical brittle-ductile dig floor");
    expect(frame.weather.pressure > 30000.0 && frame.weather.pressure < 120000.0, "Spectral pressure must be Earth-like");

    const Inspection info = inspect(game, 0.0, 0.0);
    expect(info.size() >= 18, "Sphere inspect must report geology, thermal, and spectral weather fields");

    // Real-time local oblique iron meteorite strike on loaded dry land carves directional gouge/cavity,
    // piles asymmetric rim, launches wind-drifted ballistic ejecta grains & Jolt boulders, and arrests iron core.
    {
        const Position feet = game.physics.feet();
        const Position strikeBase = {feet[0] + 6.0, feet[1], feet[2] + 6.0};
        impacts::ImpactEvent ironStrike{};
        ironStrike.id = 0x120A0001ULL;
        ironStrike.unitDir = game.anchor.up;
        ironStrike.entryDir = geometry::normalized(game.anchor.up * 0.21 - game.anchor.east * 0.978); // shallow ~12 deg
        ironStrike.startSeconds = game.nature.sphere.instant.seconds;
        ironStrike.durationSec = 1800.0;
        ironStrike.kind = impacts::ImpactorKind::Iron;
        ironStrike.diameterM = 1.6;
        ironStrike.angleDeg = 12.0;
        ironStrike.rockVelocityMs = 2400.0;
        ironStrike.impactorMassKg = 16000.0;
        ironStrike.energyJoules = 4.6e10;
        ironStrike.craterDiameterM = 4.2;
        ironStrike.ellipticity = 1.6;
        ironStrike.penetrationDepthM = 1.8;
        ironStrike.gougeLengthM = 2.6;
        ironStrike.survivingMassKg = 12000.0;
        Frame strikeFrame{};
        strikeFrame.eye = game.physics.eye();
        const size_t bodiesBefore = game.bodies.size();
        const size_t grainsBefore = game.sand.grains.size();
        const LocalImpactOutcome ironRes = applyLocalImpactStrike(game, strikeFrame, ironStrike, strikeBase);
        expect(ironRes.struck && ironRes.excavatedVoxels > 25 && ironRes.rimVoxels > 0
               && ironRes.ejectaGrains >= 16 && ironRes.ejectaBoulders >= 2 && ironRes.meteoriteVoxels > 0,
               "oblique low-velocity iron strike carves voxels, piles rim, launches ballistic grains/boulders, and arrests meteorite core");
        expect(game.bodies.size() >= bodiesBefore + size_t(ironRes.ejectaBoulders)
               && game.sand.grains.size() >= grainsBefore + size_t(ironRes.ejectaGrains),
               "impact ejecta spawns live Jolt debris bodies and airborne granular sand particles");
        // Verify airborne ejecta grain drifts downwind under strong horizontal wind in stepSand.
        {
            SandState windSand{};
            const Position grainStart{feet[0], feet[1] + 4.0, feet[2]};
            launchSandGrain(windSand, grainStart, {0.0, 6.0, 0.0}, Material::Sand);
            std::vector<Cell> dummyLanded;
            for (int st = 0; st < 20; ++st) {
                stepSand(windSand, game.world, game.water, 1.0 / 60.0, dummyLanded, nullptr, -1e9, {25.0, 0.0, 0.0});
            }
            expect(!windSand.grains.empty() && windSand.grains[0].position[0] > grainStart[0] + 0.35,
                   "airborne ejecta grain drifts downwind with local wind velocity");
        }
        // Hypervelocity strike vaporizes projectile and leaves shock-melted floor veneer instead of intact core.
        const Position meltBase = {feet[0] - 8.0, feet[1], feet[2] + 6.0};
        impacts::ImpactEvent hyperStrike = ironStrike;
        hyperStrike.id = 0x120A0002ULL;
        hyperStrike.angleDeg = 60.0;
        hyperStrike.ellipticity = 1.0;
        hyperStrike.rockVelocityMs = 15000.0;
        hyperStrike.survivingMassKg = 0.0;
        const LocalImpactOutcome hyperRes = applyLocalImpactStrike(game, strikeFrame, hyperStrike, meltBase);
        expect(hyperRes.struck && hyperRes.meltVoxels > 0 && hyperRes.meteoriteVoxels == 0,
               "hypervelocity strike leaves shock-melted floor veneer with no intact meteorite core");

        // Zero-excavation safety: strike whose cavity hits loaded Bedrock (surrounded by open rim air)
        // must NOT place any orphaned rim voxels and must return struck == false.
        const Position bedrockPos = {feet[0] + 2.0, feet[1], feet[2] - 8.0};
        const Cell bCell = cellAt(bedrockPos);
        for (int dy = -12; dy <= 12; ++dy)
            for (int dz = -10; dz <= 10; ++dz)
                for (int dx = -10; dx <= 10; ++dx) {
                    const Cell p{bCell.x + dx, bCell.y + dy, bCell.z + dz};
                    if (known(game.world, chunkOf(p)) && materialAt(game.world, p) != Material::Air) {
                        setVoxel(game.world, p, Material::Bedrock);
                    }
                }
        impacts::ImpactEvent smallBedrock = ironStrike;
        smallBedrock.id = 0x120A0003ULL;
        smallBedrock.angleDeg = 60.0;
        smallBedrock.ellipticity = 1.0;
        smallBedrock.craterDiameterM = 1.6;
        smallBedrock.gougeLengthM = 0.0;
        const LocalImpactOutcome noExcRes = applyLocalImpactStrike(game, strikeFrame, smallBedrock, bedrockPos);
        expect(!noExcRes.struck && noExcRes.excavatedVoxels == 0 && noExcRes.rimVoxels == 0,
               "strike with zero excavated voxels leaves zero orphaned rim edits");
    }

    // Verify floating-origin ENU recentering when teleporting > 98.3 km across the sphere!
    const geometry::Vec3 upBefore = game.anchor.up;
    const uint64_t epochBefore = game.anchorEpoch;
    Command jump = idleCommand();
    jump.teleport = Position{105000.0, frame.eye[1] + 200.0, 10000.0};
    const Frame recentered = advance(game, jump);
    expect(recentered.sphere.recentered, "Moving > 98304 m must recenter floating-origin ENU anchor");
    expect(game.anchorEpoch == epochBefore + 1, "Recentering must increment anchor epoch");
    expect(std::hypot(recentered.eye[0], recentered.eye[2]) < 1.0, "Eye must snap back near local (0, *, 0) after recenter");
    expect(geometry::dot(upBefore, game.anchor.up) < 0.9999999, "Anchor radial normal must tilt along sphere curvature");

    // Verify global spherical teleport to the antipode and near the north pole re-anchors cleanly on the surface.
    const geometry::Vec3 antipode{-game.anchor.up.x, -game.anchor.up.y, -game.anchor.up.z};
    Command globeJump = idleCommand();
    globeJump.teleportSphere = antipode;
    const Frame antipodeFrame = advance(game, globeJump);
    expect(antipodeFrame.sphere.recentered, "Global sphere teleport must mark recentered");
    expect(geometry::dot(antipode, game.anchor.up) > 0.999999, "Global sphere teleport must re-anchor ENU to exact target direction");
    expect(std::hypot(antipodeFrame.eye[0], antipodeFrame.eye[2]) < 1.0, "Global sphere teleport must place player at local (0, *, 0)");
    expect(antipodeFrame.ground.has_value(), "Global sphere teleport must report surface ground height");

    // Verify epoch/age Instant alignment & seasonal pole illumination: Day ~175 must be Northern Summer Solstice
    // (North Pole +Z in 24h polar day, South Pole -Z in polar night) regardless of planet age (e.g., 4.6 or 5.0 Gyr)!
    expect(game.nature.sphere.instant.epoch == astronomy::J2000, "Instant epoch must stay anchored at J2000 (not planet age)");
    expect(game.nature.sphere.instant.age == opts.age, "Instant age must match planet age for deep-time physics");
    expect(frame.calendarEpoch == astronomy::J2000, "Frame calendarEpoch must report J2000");
    expect(frame.utcHour >= 0.0 && frame.utcHour < 24.0, "Frame utcHour must be valid mean solar UTC [0, 24)");
    expect(std::abs(frame.equationOfTime) < 1200.0, "Frame equationOfTime must be within ±20 min");
    expect(std::abs(frame.solarDay - astronomy::JulianDay) < 1.0, "Present-age solarDay must be ~86400 s");
    const geometry::Vec3 summerSun = geometry::normalized(game.nature.sphere.sky.sun);
    expect(summerSun.z > 0.35, "Mid-year (~Day 175) Sun must sit over Northern Hemisphere (+23° N, North Pole polar day)");

    // Verify time jump steps S2 Sun/Moon and spectral atmosphere without lag, and +182.6 days flips to Northern Winter.
    const Position sunBefore = recentered.sun;
    Command skip = idleCommand();
    skip.timeJump = 6.0 * 3600.0;
    const Frame later = advance(game, skip);
    const double sunMove = std::hypot(later.sun[0] - sunBefore[0], later.sun[1] - sunBefore[1], later.sun[2] - sunBefore[2]);
    expect(sunMove > 0.3, "6-hour time jump must move S2 Sun across the sky");

    const auto& planet = game.nature.sphere.planet;
    geometry::Vec3 offshore{};
    for (const geometry::Vec3 u : planet.grid->centre) {
        const auto candidate = terrain::sampleTerrain(planet::planetTerrainContext(planet), u);
        if (candidate.oceanConnected && candidate.ground < planet.ocean.seaLevel - 100.0) {
            offshore = u;
            break;
        }
    }
    expect(geometry::length(offshore) > 0.0, "Water publication fixture requires an open-ocean column");
    Command toSea{};
    toSea.teleportSphere = offshore;
    advance(game, toSea);
    const double playbackTime = game.clock;
    Command tideJump{};
    tideJump.timeJump = 22357.0;
    const Frame tideFrame = advance(game, tideJump);
    const auto water = footingAt(game, tideFrame.eye);

    // The new long-wave state is derived in the world. Publishing from two
    // viewpoint positions must leave the same geographic sample untouched.
    {
        auto& sphere = game.nature.sphere;
        auto priorTsunamis = std::move(sphere.tsunamis);
        const auto originalFeet = game.physics.feet();
        const int32_t receiver = grid::locateCell(*planet.grid, game.anchor.up);
        int32_t source = -1;
        for (uint8_t k = 0; k < planet.grid->degree[size_t(receiver)]; ++k) {
            const int32_t neighbor = planet.grid->neighbors[size_t(receiver)][k];
            if (planet.ocean.oceanWet[size_t(neighbor)]) { source = neighbor; break; }
        }
        expect(source >= 0, "source must be in the same wet region as the receiver");
        const auto route = tsunami::routeTsunami(planet.grid.get(), planet.ocean, planet.topography.elevation, source);
        const double arrival = route.arrival[size_t(receiver)].seconds;
        constexpr double period = 300.0;
        sphere.tsunamis.routes.push_back(route);
        sphere.tsunamis.sources.push_back({1, 0, sphere.instant.seconds - arrival - period * 2.0 / 3.0,
                                         period, 1.0, 4000.0, 25000.0});
        const auto col = terrain::sampleTerrain(planet::planetTerrainContext(planet), game.anchor.up);
        const auto dir = game.anchor.up;
        const auto before = tsunami::sampleTsunami(sphere.tsunamis, planet.grid.get(), planet.ocean,
                                                   planet.topography.elevation, dir, 10.0, sphere.instant.seconds);
        const auto surface = footingAt(game, originalFeet, &col);
        auto lake = col;
        lake.oceanConnected = false;
        lake.freshwaterLevel = lake.ground + 10.0;
        const auto lakeDuring = footingAt(game, originalFeet, &lake);
        const Position shifted{originalFeet[0] + 40.0, originalFeet[1], originalFeet[2]};
        game.physics.returnPlayer(shifted);
        Frame tmp{};
        projectWaterState(game, tmp);
        const auto after = tsunami::sampleTsunami(sphere.tsunamis, planet.grid.get(), planet.ocean,
                                                  planet.topography.elevation, dir, 10.0, sphere.instant.seconds);
        expect(before.height > 0.0 && before.height == after.height && !tmp.waves.tsunamis.empty(),
               "Moving the eye does not move or relaunch the world tsunami; it updates its render projection");
        expect(game.waveImpulses.empty(), "The world tsunami must not consume a local mechanical impulse slot");
        game.physics.returnPlayer(originalFeet);
        sphere.tsunamis = std::move(priorTsunamis);
        const auto still = footingAt(game, originalFeet, &col);
        const auto lakeWithout = footingAt(game, originalFeet, &lake);
        expect(lakeDuring.water && lakeDuring.water == lakeWithout.water && !lakeDuring.overOcean,
               "A marine tsunami cannot raise isolated freshwater at the same coordinates");
        expect(surface.water && still.water && *surface.water > *still.water,
               "Marine footing must see the world-tsunami crest");

        // Nearby earthquake drives Joyner-Boore shaking in Frame::geodynamics and triggers seismic cliff rockfall.
        seismology::GeoEvent localQuake{};
        localQuake.id = 0x5348414b4501ULL;
        localQuake.kind = seismology::GeoEventKind::Earthquake;
        localQuake.unitDir = geometry::normalized(game.anchor.up + game.anchor.east * (8000.0 / geometry::PlanetRadius));
        localQuake.startSeconds = game.nature.sphere.instant.seconds - 6.0;
        localQuake.durationSec = 1800.0;
        localQuake.magnitude = 7.4;
        game.nature.sphere.activeEvents = {localQuake};
        Frame shakeFrame{};
        shakeFrame.eye = game.physics.eye();
        projectSky(game, shakeFrame, std::nullopt, false, nullptr);
        expect(shakeFrame.geodynamics.seismicPgaG > 0.15 && shakeFrame.geodynamics.shakeIntensity > 0.5,
               "nearby active earthquake projects strong Joyner-Boore PGA and shakeIntensity into Frame");
        game.seismicRockfallClock = -1e9;
        triggerSeismicRockfall(game, shakeFrame, shakeFrame.geodynamics.seismicPgaG);
        expect(!shakeFrame.impacts.empty() && shakeFrame.impacts.back().kind == ImpactKind::Collapse,
               "strong seismic shaking emits physical collapse/rumble impact");

        // A material source feeds the projected column and its opening wave.
        seismology::GeoEvent erupt{};
        erupt.id = 0x564f4c4301ULL;
        erupt.kind = seismology::GeoEventKind::Eruption;
        erupt.unitDir = geometry::normalized(game.anchor.up + game.anchor.east * (18000.0 / geometry::PlanetRadius));
        erupt.startSeconds = game.nature.sphere.instant.seconds - 600.0;
        erupt.durationSec = 18000.0;
        erupt.magnitude = 4.5;
        erupt.ventElevationM = 430.0;
        erupt.ventTemperatureK = 1173.0;
        erupt.eruptionRateKgS = 2.0e7;
        erupt.ashRateKgS = 2.0e6;
        erupt.heatWatts = 8.0e11;
        erupt.energyJoules = 8.0e11;
        erupt.openingDurationSec = 4.0;
        game.nature.sphere.activeEvents = {erupt};
        game.nature.sphere.visibleEruptions = {erupt};
        Frame volcFrame{};
        volcFrame.eye = game.physics.eye();
        projectSky(game, volcFrame, std::nullopt, false, nullptr);
        expect(volcFrame.geodynamics.eruptionVisible
               && std::abs(volcFrame.geodynamics.eruptionPos[1] - erupt.ventElevationM) < 1e-6
               && volcFrame.geodynamics.eruptionHeightM > 15000.0
               && volcFrame.geodynamics.eruptionRadiusM > 1000.0
               && volcFrame.geodynamics.eruptionUmbrellaTau > 0.0
               && volcFrame.storm.lightningRate >= 0.25,
               "eruption projects its grounded, mass-fed column, optically thick umbrella and lightning");
        auto weaker = erupt;
        weaker.eruptionRateKgS /= 16.0;
        expect(volcanism::plinianColumnOf(weaker).heightM < 0.6 * volcFrame.geodynamics.eruptionHeightM,
               "a sixteenfold drop in the erupting mass flux produces a substantially lower column");
        const auto wave = volcanoWave(erupt, 1000.0, 1000.0, 10.0, 288.0, 101325.0);
        const auto farWave = volcanoWave(erupt, 2000.0, 2000.0, 10.0, 288.0, 101325.0);
        expect(wave.groundTravelSeconds < wave.airTravelSeconds && wave.airTravelSeconds > 2.8
               && wave.airTravelSeconds < 3.1 && wave.peakOverpressurePa > 0.0
               && std::abs(farWave.peakOverpressurePa / wave.peakOverpressurePa - 0.5) < 1e-10,
               "the opening wave reaches rock first and air pressure follows hemispherical spreading");

        const double now = game.nature.sphere.instant.seconds;
        erupt.startSeconds = now;
        erupt.unitDir = geometry::normalized(game.anchor.up + game.anchor.east * (1000.0 / geometry::PlanetRadius));
        erupt.ventElevationM = game.physics.eye()[1];
        game.nature.sphere.activeEvents = {erupt};
        game.nature.sphere.visibleEruptions = {erupt};
        game.volcanicListener = {game.anchor.up, game.physics.eye()[1], now - 1.0, std::nullopt};
        Frame blastFrame{};
        blastFrame.eye = game.physics.eye();
        projectSky(game, blastFrame, std::nullopt, false, nullptr);
        expect(blastFrame.geodynamics.eruptionBlastStrength > 0.0
               && blastFrame.geodynamics.eruptionHeightM == 0.0 && !blastFrame.volcanicBlast,
               "the opening flash starts before the rising ash and the distant sound arrival");
        game.nature.sphere.instant.seconds = now + 5.0;
        Frame arrivalFrame{};
        arrivalFrame.eye = blastFrame.eye;
        projectSky(game, arrivalFrame, std::nullopt, false, nullptr);
        expect(arrivalFrame.volcanicBlast && arrivalFrame.volcanicBlast->eventId == erupt.id
               && arrivalFrame.geodynamics.eruptionHeightM > 0.0,
               "a frame crossing the local wavefront sends exactly one spatial blast arrival");
        game.nature.sphere.instant.seconds = now + 5.1;
        Frame nextFrame{};
        nextFrame.eye = blastFrame.eye;
        projectSky(game, nextFrame, std::nullopt, false, nullptr);
        expect(!nextFrame.volcanicBlast, "the eruption opening audio does not repeat after the front");

        const bool wasFlying = game.flying;
        game.flying = true;
        erupt.startSeconds = now - 600.0;
        erupt.unitDir = game.anchor.up;
        game.nature.sphere.activeEvents = {erupt};
        game.nature.sphere.visibleEruptions = {erupt};
        Frame hotAir{};
        hotAir.eye = {0.0, erupt.ventElevationM + 40.0, 0.0};
        projectSky(game, hotAir, erupt.ventElevationM - 250.0, false, nullptr);
        game.nature.sphere.activeEvents.clear();
        game.nature.sphere.visibleEruptions.clear();
        Frame ambientAir{};
        ambientAir.eye = hotAir.eye;
        projectSky(game, ambientAir, erupt.ventElevationM - 250.0, false, nullptr);
        expect(hotAir.weather.temperature > ambientAir.weather.temperature + 3.0,
               "an airborne player samples temperature inside the eruptive air at eye height");
        game.flying = wasFlying;
        game.nature.sphere.instant.seconds = now;

        const auto& air = sphere.air;
        const double weatherDatum = weather::weatherDatum((planet).climate);
        const auto ambient = weather::sampleAmbientSpectralAir(air, game.anchor.up, 0.0);
        auto coldLake = lake;
        coldLake.freshwaterLevel = weatherDatum + (ambient.temperature - 258.15) / weather::WeatherLapseRate;
        coldLake.ground = coldLake.freshwaterLevel - 1.0;
        coldLake.riverDischarge = 0.0;
        const Position lakePoint{0.0, coldLake.freshwaterLevel, 0.0};
        expect(footingAt(game, lakePoint, &coldLake).walkableIce, "cold lake supports a player before vent heating");
        erupt.ventElevationM = coldLake.freshwaterLevel;
        sphere.activeEvents = {erupt};
        expect(!footingAt(game, lakePoint, &coldLake).walkableIce,
               "vent-heated freshwater loses its walkable ice in the same calendar step");
        sphere.activeEvents.clear();

        // Walkable frozen freshwater lake (>= 0.10 m black ice) supports player feet on iceFloorY without swimming lift.
        Footing frozenFooting{};
        const Position iceFeet = game.physics.feet();
        frozenFooting.ground = iceFeet[1] - 6.0;
        frozenFooting.water = iceFeet[1];
        frozenFooting.overOcean = false;
        frozenFooting.freshwaterIceCover = 1.0;
        frozenFooting.freshwaterIceThicknessM = 0.34;
        frozenFooting.walkableIce = true;
        const PlayerMove iceMove = playerMove(game, idleCommand(), 1.0, frozenFooting);
        expect(iceMove.lift == 0.0f && std::abs(iceMove.iceFloorY - float(iceFeet[1])) < 1e-4f,
               "walkable frozen lake ice supports player via iceFloorY without swimming buoyancy or current drag");

        // Nearby live bolide airburst drives optical flash first, then delayed acoustic shockwave collapse rumble.
        impacts::ImpactEvent bolide{};
        bolide.id = 0xB011DE77ULL;
        bolide.unitDir = geometry::normalized(game.anchor.up + game.anchor.east * (25000.0 / geometry::PlanetRadius));
        bolide.entryDir = game.anchor.up;
        bolide.startSeconds = game.nature.sphere.instant.seconds - 0.8;
        bolide.durationSec = 2400.0;
        bolide.tntKilotons = 500.0;
        bolide.airburstAltM = 20000.0;
        game.nature.sphere.activeImpacts = {bolide};
        Frame flashFrame{};
        flashFrame.eye = game.physics.eye();
        projectSky(game, flashFrame, std::nullopt, false, nullptr);
        expect(flashFrame.geodynamics.impactFlash > 0.25 && flashFrame.geodynamics.impactBlastPa == 0.0,
               "live bolide projects immediate optical sky flash before acoustic arrival");
        const auto eye = geometry::localToEcef(game.anchor, flashFrame.eye[0], flashFrame.eye[1], flashFrame.eye[2]);
        const double slantM = geometry::length(bolide.unitDir * (geometry::PlanetRadius + bolide.airburstAltM) - eye);
        game.nature.sphere.activeImpacts[0].startSeconds = game.nature.sphere.instant.seconds - (slantM / 340.0 + 0.4);
        game.emittedImpactBooms.clear();
        Frame boomFrame{};
        boomFrame.eye = game.physics.eye();
        projectSky(game, boomFrame, std::nullopt, false, nullptr);
        expect(boomFrame.geodynamics.impactBlastPa > 250.0 && !boomFrame.impacts.empty()
               && boomFrame.impacts.back().kind == ImpactKind::Collapse,
               "delayed bolide sonic boom arrives at sound speed and emits physical collapse rumble");

        // Ocean-striking asteroid waits for physical wave travel time and deduplicates simultaneous hits without spam.
        game.waveImpulses.clear();
        game.emittedOceanImpacts.clear();
        impacts::ImpactEvent seaHitA{};
        seaHitA.id = 0x5EA10001ULL;
        seaHitA.unitDir = geometry::normalized(game.anchor.up + game.anchor.east * (9000.0 / geometry::PlanetRadius));
        seaHitA.entryDir = game.anchor.up;
        seaHitA.startSeconds = game.nature.sphere.instant.seconds - 5.0; // too early (arrival ~194 s)
        seaHitA.durationSec = 2400.0;
        seaHitA.energyJoules = 1.0e16;
        seaHitA.tntKilotons = 2390.0;
        seaHitA.waterCavityM = 1200.0;
        seaHitA.waterEnergyJoules = 8.0e15;
        seaHitA.overOcean = true;
        impacts::ImpactEvent seaHitB = seaHitA;
        seaHitB.id = 0x5EA10002ULL;
        seaHitB.startSeconds = game.nature.sphere.instant.seconds - 200.0; // arrived (~194 s travel)
        game.nature.sphere.activeImpacts = {seaHitA, seaHitB};
        const terrain::TerrainColumn seaCol = terrain::sampleTerrain(planet::planetTerrainContext(planet), game.anchor.up);
        Frame waveTmp{};
        prepareWater(game, waveTmp, seaCol);
        expect(game.waveImpulses.size() == 1 && game.waveImpulses[0].kind == water::WaveImpulseKind::Impact,
               "only the arrived ocean impact emits a causal Impact wave impulse");
        prepareWater(game, waveTmp, seaCol);
        expect(game.waveImpulses.size() == 1,
               "simultaneous ocean impacts deduplicate cleanly without ping-pong spam");
        game.nature.sphere.activeImpacts.clear();
        game.waveImpulses.clear();
    }
    expect(game.clock == playbackTime && tideFrame.waves.time == playbackTime && tideFrame.waterFlow.has_value(),
           "Calendar jump must refresh water without advancing wave playback time");
    expect(tideFrame.overOcean && tideFrame.waterLevel && water.water
               && std::abs(*tideFrame.waterLevel - *water.water) < 1e-8,
           "Frame water level and engine footing must use the same tide and wave state");


    Command halfYear = idleCommand();
    halfYear.timeJump = 182.62 * 86400.0;
    advance(game, halfYear);
    const geometry::Vec3 winterSun = geometry::normalized(game.nature.sphere.sky.sun);
    expect(winterSun.z < -0.35, "Half-year later (~Day 358) Sun must sit over Southern Hemisphere (-23° S, North Pole polar night)");

    // Verify a 5.0 Gyr deep-time sphere world ALSO keeps Instant.epoch = J2000 & North Pole in polar day at mid-year!
    const planet::World future = planet::makeWorld(1995, 5.0e9, grid::PlanetaryGridSpec::fromLevels(2, 2, 4), 16);
    expect(future.instant.epoch == astronomy::J2000, "5 Gyr world Instant.epoch must remain J2000");
    expect(future.instant.age == 5.0e9, "5 Gyr world Instant.age must preserve 5.0e9");
    expect(geometry::normalized(future.sky.sun).z > 0.35, "5 Gyr world mid-year Sun must illuminate North Pole (not inverted)");

    // Put the fixture away from the camera and test the actual Game::advance retry after arrival.
    const Cell chunk{1000, 1000, 1000};
    const Cell missing = chunk + Cell{1, 0, 0};
    const Cell seed = chunkBounds(chunk).min + Cell{ChunkSide - 1, 10, 10};
    const Cell brace = seed - Cell{1, 0, 0};
    game.world.streamed->loaded.insert(chunk);
    setVoxel(game.world, brace - Cell{1, 0, 0}, Material::Bedrock);
    setVoxel(game.world, brace, Material::Basalt);
    setVoxel(game.world, seed, Material::Basalt);
    auto cut = carve(game.world, brace, 1, BrushShape::Cube);
    expect(collapse(game.world, cut, &game.supportQueue).pieces.empty() && game.supportQueue.waiting.contains(seed),
           "A cut that reaches an unknown chunk awaits a support decision");
    markTerrainChanged(game, cut);
    loadChunk(game.world, ChunkVoxels{.key = missing});
    Command paused{};
    const Frame byArrival = advance(game, paused);
    expect(materialAt(game.world, seed) == Material::Air && byArrival.spawned.size() == 1 && !game.supportQueue.waiting.contains(seed),
           "Game publishes a newly unsupported body on chunk arrival without another edit");

    const Cell origin = chunkBounds(chunk).min + Cell{10, 10, 10};
    const Cell sandSupport = origin + Cell{0, 4, 0}, rock = origin + Cell{0, 5, 0};
    setVoxel(game.world, origin + Cell{0, 3, 0}, Material::Bedrock);
    setVoxel(game.world, sandSupport, Material::Till);
    setVoxel(game.world, rock, Material::Basalt);
    for (const Cell side : {Cell{-1, 4, 0}, Cell{0, 4, -1}, Cell{0, 4, 1}})
        setVoxel(game.world, origin + side, Material::Bedrock);
    for (const Cell floor : {Cell{1, 2, 0}, Cell{2, 1, 0}, Cell{3, 3, 0}, Cell{4, 3, 0}})
        setVoxel(game.world, origin + floor, Material::Bedrock);
    // The new deposit is retained by the mouth of the chute while it shortens the Till's slope ray.
    setVoxel(game.world, origin + Cell{3, 4, -1}, Material::Bedrock);
    setVoxel(game.world, origin + Cell{3, 4, 1}, Material::Bedrock);
    const Cell receiver = origin + Cell{3, 4, 0};
    game.sand.grains.push_back({cellCenter(receiver), {0.0, -1.0, 0.0}, Material::Sand});
    Frame byDeposition;
    advanceTerrainGrains(game, byDeposition, 1.0 / 120.0, 1e100);
    expect(materialAt(game.world, sandSupport) == Material::Air && materialAt(game.world, rock) == Material::Air
               && byDeposition.spawned.size() == 1,
           "A new deposit can wake a slope and transfer the newly unsupported rock into physics");

    std::printf("  [SphereEngine] boot %.1f ms | streamReady=%d | digFloor=%.0f m | T=%.1f C | recenter ok\n",
                bootMs, int(frame.streamingReady), frame.sphere.digFloor, frame.weather.temperature);
}

void testColumnDeterminism() {
    const planet::Planet& shared = sharedL5Planet();
    Nature nature(NatureOptions{42, 4.6e9, 2, 42, true}, &shared);
    const geometry::TangentAnchor anchor = geometry::anchorAt(planet::findSpawn(nature.sphere));
    const ColumnRequest req{0, 0, 1, 1, anchor, true, 0, -1, true, {}};
    const ColumnResult a = generateColumn(nature.sphere.planet, req);
    const ColumnResult b = generateColumn(nature.sphere.planet, req);
    expect(a.low == b.low && a.high == b.high && a.chunks.size() == b.chunks.size(),
           "Sphere column generation must be 100% deterministic");
    expect(!a.chunks.empty(), "Surface column must produce solid terrain chunks");

    const CubeColumn cubes = buildCubes(nature.sphere.planet, anchor, {FinestCubes, 0, 0});
    expect(!cubes.chunks.empty() && cubes.faces > 0, "Sphere FarCubes must build meshes directly without flat tiles");

    // Verify 3D terrain relief is C0-continuous across Voronoi cell boundaries and noise octaves (no straight-line cliff cuts).
    const grid::IcoGrid& grid = *nature.sphere.planet.grid;
    int32_t cellA = 0, cellB = grid.neighbors[0][0];
    for (int32_t c = 0; c < grid.cells; ++c) {
        const petrology::Basement ba = nature.sphere.planet.crust.basement[size_t(c)];
        for (uint8_t k = 0; k < grid.degree[size_t(c)]; ++k) {
            const int32_t nb = grid.neighbors[size_t(c)][k];
            const petrology::Basement bb = nature.sphere.planet.crust.basement[size_t(nb)];
            if ((ba == petrology::Basement::Orogen) != (bb == petrology::Basement::Orogen)) {
                cellA = c;
                cellB = nb;
                break;
            }
        }
    }
    const geometry::Vec3 mid = geometry::normalized(grid.centre[size_t(cellA)] + grid.centre[size_t(cellB)]);
    const geometry::Vec3 dir = geometry::normalized(grid.centre[size_t(cellB)] - grid.centre[size_t(cellA)]);
    double prevH = terrain::sampleTerrain(planet::planetTerrainContext(nature.sphere.planet), geometry::normalized(mid - dir * (200.0 / geometry::PlanetRadius))).ground;
    double maxStep = 0.0;
    for (int i = -199; i <= 200; ++i) {
        const geometry::Vec3 p = geometry::normalized(mid + dir * (double(i) / geometry::PlanetRadius));
        const double h = terrain::sampleTerrain(planet::planetTerrainContext(nature.sphere.planet), p).ground;
        maxStep = std::max(maxStep, std::abs(h - prevH));
        prevH = h;
    }
    expect(maxStep < 2.0, "Terrain ground height must stay C0-continuous across Voronoi/Orogen boundaries and 3D noise octaves");
}

void testPolarTransportAndEditPersistence() {
    // DREV-034: minimal-arc geodesic parallel transport stays smooth across |up.z| > 0.999 and directly over the pole.
    geometry::TangentAnchor cur = geometry::anchorAt(geometry::normalized(geometry::Vec3{0.0, 0.06, 0.9982}));
    for (int step = 1; step <= 12; ++step) {
        const double y = 0.06 - double(step) * 0.01;
        const geometry::Vec3 nextDir = geometry::normalized(geometry::Vec3{0.0, y, std::sqrt(std::max(0.0, 1.0 - y * y))});
        const geometry::TangentAnchor next = geometry::transportAnchor(cur, nextDir);
        const double eastCont = geometry::dot(cur.east, next.east);
        const double det = geometry::dot(geometry::cross(next.east, next.up), next.south);
        expect(eastCont > 0.99, "Parallel transport must keep East continuous across North Pole (no 90 deg jump)");
        expect(std::abs(det - 1.0) < 1e-12, "Parallel-transported TangentAnchor must stay right-handed orthonormal");
        cur = next;
    }

    // DREV-012: voxel edits, EditStore journal, and water budget survive teleportSphere away+back & recenter > 98.3 km.
    PlanetOptions opts{};
    opts.seed = 42;
    opts.age = 4.6e9;
    opts.cubeReach = 64;
    opts.checkpointPublished = true;
    Game game(opts, &sharedL5Planet());
    const geometry::Vec3 originUp = game.anchor.up;
    const auto streamUntilReady = [&](bool active = true) {
        Frame f{};
        Command idle = idleCommand();
        idle.active = active;
        for (int s = 0; s < 120; ++s) {
            f = advance(game, idle);
            if (f.streamingReady && game.world.chunks.size() > 0 && f.pendingChunks == 0) break;
            std::this_thread::sleep_for(std::chrono::milliseconds(5));
        }
        return f;
    };
    Frame ready = streamUntilReady();
    expect(ready.streamingReady && ready.ground.has_value(), "Initial stream ready before editing");

    // Pick a solid voxel directly under the player's feet and two adjacent air voxels above it to test dig + place
    // AND verify zero ECEF key collision for adjacent 0.125 m ENU voxels (DREV-012).
    const Position feet = game.physics.feet();
    const Cell solidCell = cellAt({feet[0] + 1.5, *ready.ground - 0.5, feet[2]});
    const Cell airCell = cellAt({feet[0] + 1.5, *ready.ground + 1.25, feet[2]});
    const Cell adjAirCell = airCell + Cell{0, 1, 0};
    expect(materialAt(game.world, solidCell) != Material::Air, "Probe cell below ground must be solid");
    expect(materialAt(game.world, airCell) == Material::Air && materialAt(game.world, adjAirCell) == Material::Air,
           "Adjacent probe cells above ground must be Air");

    setVoxel(game.world, solidCell, Material::Air);
    setVoxel(game.world, airCell, Material::Basalt);
    setVoxel(game.world, adjAirCell, Material::Granite);
    markTerrainChanged(game, std::array{solidCell, airCell, adjAirCell});
    expect(game.worldEdits.size() == 3, "Adjacent 0.125 m ENU edits must map to 3 distinct ECEF keys");
    // Spawn a tumbling 2x2x2 debris boulder with non-identity orientation & spin, then step briefly (DREV-012).
    const Cell debrisMin = cellAt({feet[0] + 3.0, *ready.ground + 6.0, feet[2]});
    VoxelPiece testPiece{Voxels({debrisMin, debrisMin + Cell{2, 2, 2}}), 20.0f, 0.7f};
    for (int y = debrisMin.y; y < debrisMin.y + 2; ++y)
        for (int z = debrisMin.z; z < debrisMin.z + 2; ++z)
            for (int x = debrisMin.x; x < debrisMin.x + 2; ++x)
                testPiece.voxels[{x, y, z}] = Material::Basalt;
    Frame spawnFrame{};
    const Pose initPose{
        {double(debrisMin.x) * VoxelSize, double(debrisMin.y) * VoxelSize, double(debrisMin.z) * VoxelSize},
        {0.258819f, 0.500000f, 0.149429f, 0.812817f},
    };
    spawnDebrisPiece(game, spawnFrame, testPiece, initPose, {0.4, -0.2, -0.3}, {1.2, -0.8, 0.6});
    expect(game.bodies.size() == 1, "Test debris boulder spawned");
    Command shortStep = idleCommand();
    shortStep.elapsed = 0.08;
    advance(game, shortStep);
    const Pose debrisPoseBefore = game.physics.pose(game.bodies[0].id);
    const auto [debrisVelBefore, debrisAngBefore] = game.physics.bodyVelocity(game.bodies[0].id);
    expect(debrisVelBefore[1] < -0.5, "Falling debris must acquire real downward velocity before teleport");

    // Seed a small water pocket right before teleporting so exact bulk/stashed round-trip is tested cleanly.
    const Cell waterCell = cellAt({feet[0] - 1.5, *ready.ground + 1.0, feet[2]});
    seedWater(game.water, game.world, {waterCell, waterCell + Cell{1, 1, 1}}, WaterUnits);
    constexpr int poreUnits = 8;
    const Cell moistCell = airCell;
    game.water.poreWater[moistCell] = poreUnits; // eight water quanta fit the placed basalt
    game.water.budget.infiltrated = poreUnits;
    game.water.budget.initial += poreUnits;
    const uint64_t waterInitialBefore = game.water.budget.initial;
    expect(waterInitialBefore == uint64_t(WaterUnits + poreUnits), "Seeded water initial budget recorded");

    // 1. Teleport to the antipode and confirm journal, stashed water accounting & zero fake debris loss.
    Command toAntipode = idleCommand();
    toAntipode.teleportSphere = geometry::Vec3{-originUp.x, -originUp.y, -originUp.z};
    advance(game, toAntipode);
    expect(!game.edits.log.empty(), "Edit journal must survive antipodal teleportSphere");
    expect(game.water.budget.initial == waterInitialBefore, "Water budget initial must survive antipodal teleportSphere");
    uint64_t awayBricks = 0;
    forEachWater(game.water, [&](Cell, int amt) { awayBricks += uint64_t(amt); });
    expect(awayBricks == game.water.budget.bulk && game.water.budget.bulk == 0 && game.water.budget.stashed == uint64_t(WaterUnits),
           "While away at antipode, active bulk == bricks == 0 and stashed accounts for distant water");
    expect(game.water.poreWater.empty() && game.stashedPoreWater.size() == 1 && game.water.budget.infiltrated == poreUnits,
           "Pore water stashes without changing the subsurface budget");
    expect(game.bodies.empty() && game.stashedDebris.size() == 1 && game.debrisEscapedKg == 0.0,
           "Teleport stashing must preserve debris in ECEF without inflating debrisEscapedKg");

    // 2. Teleport back to originUp, stream chunks back in, and verify dug Air, adjacent placed Basalt/Granite,
    //    water & exact sub-voxel debris position + velocity!
    Command backHome = idleCommand();
    backHome.active = false;
    backHome.teleportSphere = originUp;
    advance(game, backHome);
    expect(game.bodies.size() == 1, "Stashed debris must restore upon returning to original anchor");
    const Pose debrisPoseAfter = game.physics.pose(game.bodies[0].id);
    const auto [debrisVelAfter, debrisAngAfter] = game.physics.bodyVelocity(game.bodies[0].id);
    const double debrisShift = std::hypot(
        debrisPoseAfter.position[0] - debrisPoseBefore.position[0],
        debrisPoseAfter.position[1] - debrisPoseBefore.position[1],
        debrisPoseAfter.position[2] - debrisPoseBefore.position[2]);
    const double velShift = std::hypot(
        debrisVelAfter[0] - debrisVelBefore[0],
        debrisVelAfter[1] - debrisVelBefore[1],
        debrisVelAfter[2] - debrisVelBefore[2]);
    const double angShift = std::hypot(
        debrisAngAfter[0] - debrisAngBefore[0],
        debrisAngAfter[1] - debrisAngBefore[1],
        debrisAngAfter[2] - debrisAngBefore[2]);
    const double qDot = std::abs(
        double(debrisPoseAfter.rotation[0]) * double(debrisPoseBefore.rotation[0])
        + double(debrisPoseAfter.rotation[1]) * double(debrisPoseBefore.rotation[1])
        + double(debrisPoseAfter.rotation[2]) * double(debrisPoseBefore.rotation[2])
        + double(debrisPoseAfter.rotation[3]) * double(debrisPoseBefore.rotation[3]));
    expect(debrisShift < 0.005, "Restored falling debris must preserve exact sub-voxel position (zero grid snap)");
    expect(qDot > 0.9999, "Restored debris must preserve non-identity 3D quaternion orientation");
    expect(velShift < 0.05 && debrisVelAfter[1] < -0.5 && angShift < 0.05,
           "Restored falling debris must preserve linear and angular velocity");
    uint64_t homeBricks = 0;
    forEachWater(game.water, [&](Cell, int amt) { homeBricks += uint64_t(amt); });
    expect(homeBricks == game.water.budget.bulk && game.water.budget.bulk == uint64_t(WaterUnits) && game.water.budget.stashed == 0,
           "Returning home restores exact water bulk == bricks and drains stashed to 0");
    expect(waterAt(game.water, waterCell) == WaterUnits, "Stashed water voxel must restore at exact cell after teleport away and back");
    // This fixture tests restoration. Its floating water is deliberately free to fall once play resumes.
    streamUntilReady(false);
    expect(materialAt(game.world, solidCell) == Material::Air, "Dug voxel must remain Air after teleport away and back");
    expect(materialAt(game.world, airCell) == Material::Basalt, "Placed Basalt voxel must remain after teleport away and back");
    expect(materialAt(game.world, adjAirCell) == Material::Granite, "Adjacent placed Granite voxel must survive without ECEF key collision");
    expect(game.water.poreWater.contains(moistCell) && game.water.poreWater.at(moistCell) == poreUnits
               && game.stashedPoreWater.empty() && game.water.budget.infiltrated == poreUnits,
           "Returning restores pore water and its occupied capacity at the same voxel");

    // 2b. DREV-051: 1 m wide falling slab whose EDGE (not center!) intersects a local voxel water pool must emit Splash!
    {
        auto clearAirHeight = [&](double x, double z) {
            const geometry::Vec3 u = geometry::normalized(geometry::localToEcef(game.anchor, x, 0.0, z));
            return std::max(*ready.ground, terrain::sampleTerrain(planet::planetTerrainContext(game.nature.sphere.planet), u).ground) + 12.0;
        };
        const Cell poolOrigin = cellAt({feet[0] - 4.0, clearAirHeight(feet[0] - 4.0, feet[2] - 4.0), feet[2] - 4.0});
        for (int dz = -2; dz <= 2; ++dz)
            for (int dx = -2; dx <= 2; ++dx) {
                setVoxel(game.world, poolOrigin + Cell{dx, -1, dz}, Material::Granite);
                setVoxel(game.world, poolOrigin + Cell{dx, 0, dz}, Material::Air);
                setVoxel(game.world, poolOrigin + Cell{dx, 1, dz}, Material::Air);
            }
        // Seed water only at the western edge cell of the 1 m (8-voxel) slab while center lies over dry air.
        seedWater(game.water, game.world, {poolOrigin, poolOrigin + Cell{1, 1, 1}}, WaterUnits);
        const Cell dropMin = poolOrigin + Cell{0, 2, -4};
        VoxelPiece slab{Voxels({dropMin, dropMin + Cell{8, 2, 8}}), 40.0f, 0.7f};
        for (int y = dropMin.y; y < dropMin.y + 2; ++y)
            for (int z = dropMin.z; z < dropMin.z + 8; ++z)
                for (int x = dropMin.x; x < dropMin.x + 8; ++x)
                    slab.voxels[{x, y, z}] = Material::Basalt;
        const Pose slabPose{
            {double(dropMin.x) * VoxelSize, double(dropMin.y) * VoxelSize, double(dropMin.z) * VoxelSize},
            {0.0f, 0.0f, 0.0f, 1.0f},
        };
        Frame sf{};
        spawnDebrisPiece(game, sf, slab, slabPose, {0.0, -3.5, 0.0}, {});
        const size_t impulsesBefore = game.waveImpulses.size();
        Command fallCmd = idleCommand();
        fallCmd.elapsed = 0.05;
        for (int s = 0; s < 16 && game.waveImpulses.size() == impulsesBefore; ++s) advance(game, fallCmd);
        expect(game.waveImpulses.size() > impulsesBefore,
               "Falling 1 m slab hitting a local voxel water pool with its edge must emit a Splash impulse");

        // Also verify rotated thin 1 x 0.125 m slab does NOT trigger a false splash from an empty AABB corner!
        const Cell rotPool = cellAt({feet[0] - 8.0, clearAirHeight(feet[0] - 8.0, feet[2] - 8.0), feet[2] - 8.0});
        for (int dz = -2; dz <= 2; ++dz)
            for (int dx = -2; dx <= 2; ++dx) {
                setVoxel(game.world, rotPool + Cell{dx, -1, dz}, Material::Granite);
                if (std::abs(dx) == 2 || std::abs(dz) == 2) {
                    setVoxel(game.world, rotPool + Cell{dx, 0, dz}, Material::Granite);
                    setVoxel(game.world, rotPool + Cell{dx, 1, dz}, Material::Granite);
                } else {
                    setVoxel(game.world, rotPool + Cell{dx, 0, dz}, Material::Air);
                    setVoxel(game.world, rotPool + Cell{dx, 1, dz}, Material::Air);
                }
            }
        // Water at (0,0,0) inside 3x3 basin (X,Z in [-1, 2]), thin 8x1x1 bar rotated +45 deg around Y at (0, 14, 6):
        // empty AABB corner [0..2, 0.34..2] overlaps the wet pool while ALL 8 real voxels keep X + Z >= 6.0 (strictly outside pool & walls).
        seedWater(game.water, game.world, {rotPool, rotPool + Cell{1, 2, 1}}, WaterUnits);
        const Cell thinMin = rotPool + Cell{0, 14, 6};
        VoxelPiece thinBar{Voxels({thinMin, thinMin + Cell{8, 1, 1}}), 30.0f, 0.7f};
        for (int x = thinMin.x; x < thinMin.x + 8; ++x) thinBar.voxels[{x, thinMin.y, thinMin.z}] = Material::Basalt;
        const Pose rotPose{
            {double(thinMin.x) * VoxelSize, double(thinMin.y) * VoxelSize, double(thinMin.z) * VoxelSize},
            {0.0f, 0.38268343f, 0.0f, 0.92387953f}, // +45 deg around Y: bar extends toward (+X, -Z), X + Z >= 6
        };
        Frame rsf{};
        spawnDebrisPiece(game, rsf, thinBar, rotPose, {}, {});
        const size_t impulsesBeforeRot = game.waveImpulses.size();
        for (int s = 0; s < 16; ++s) advance(game, fallCmd);
        expect(game.waveImpulses.size() == impulsesBeforeRot,
               "Rotated thin slab must not emit a false Splash from an empty AABB corner");

        // DREV-051: partial horizontal overlap (3.75 cm) must STILL emit Splash via exact OBB-vs-AABB intersection!
        const Cell partialPool = cellAt({feet[0] - 12.0, clearAirHeight(feet[0] - 12.0, feet[2] - 8.0), feet[2] - 8.0});
        for (int dz = -2; dz <= 2; ++dz)
            for (int dx = -2; dx <= 2; ++dx) {
                setVoxel(game.world, partialPool + Cell{dx, -1, dz}, Material::Granite);
                setVoxel(game.world, partialPool + Cell{dx, 0, dz}, Material::Air);
                setVoxel(game.world, partialPool + Cell{dx, 1, dz}, Material::Air);
            }
        // Single wet cell at partialPool (surfaceY = (partialPool.y + 1) * VoxelSize); 1x1x1 cube overlaps X by only 3.75 cm!
        seedWater(game.water, game.world, {partialPool, partialPool + Cell{1, 1, 1}}, WaterUnits);
        const Cell partialMin = partialPool + Cell{0, 1, 0};
        VoxelPiece partialCube{Voxels({partialMin, partialMin + Cell{1, 1, 1}}), 20.0f, 0.7f};
        partialCube.voxels[partialMin] = Material::Basalt;
        const Pose partialPose{
            {(double(partialPool.x) + 0.70) * double(VoxelSize), (double(partialPool.y) + 1.05) * double(VoxelSize), double(partialPool.z) * double(VoxelSize)},
            {0.0f, 0.0f, 0.0f, 1.0f},
        };
        Frame psf{};
        spawnDebrisPiece(game, psf, partialCube, partialPose, {0.0, -2.5, 0.0}, {});
        const size_t impulsesBeforePartial = game.waveImpulses.size();
        Command shortCmd = idleCommand(1.0 / 60.0);
        advance(game, shortCmd);
        expect(game.waveImpulses.size() > impulsesBeforePartial,
               "3.75 cm partial horizontal overlap of a falling voxel with wet cell must emit Splash");

        // DREV-051: 45-deg tilted voxel whose rotated bottom corner (2.59 cm deeper) crosses a wet surface must emit Splash!
        const Cell tiltPool = cellAt({feet[0] - 14.0, clearAirHeight(feet[0] - 14.0, feet[2] - 8.0), feet[2] - 8.0});
        for (int dz = -2; dz <= 2; ++dz)
            for (int dx = -2; dx <= 2; ++dx) {
                setVoxel(game.world, tiltPool + Cell{dx, -1, dz}, Material::Granite);
                setVoxel(game.world, tiltPool + Cell{dx, 0, dz}, Material::Air);
                setVoxel(game.world, tiltPool + Cell{dx, 1, dz}, Material::Air);
            }
        seedWater(game.water, game.world, {tiltPool, tiltPool + Cell{1, 1, 1}}, WaterUnits);
        const Cell tiltMin = tiltPool + Cell{0, 2, 0};
        VoxelPiece tiltCube{Voxels({tiltMin, tiltMin + Cell{1, 1, 1}}), 20.0f, 0.7f};
        tiltCube.voxels[tiltMin] = Material::Basalt;
        // For +45 deg around X, local center (0.5, 0.5, 0.5)*VoxelSize maps to (0.5, 0, 0.7071)*VoxelSize and
        // halfWorldY = 0.7071*VoxelSize (~0.0884 m vs unrotated 0.0625 m -> 2.59 cm deeper!).
        // Start vBottom at surfY + 0.005 m so a 1.7 cm drop crosses surfY with the rotated corner while
        // the old unrotated bottom (vCenter.y - 0.5*VoxelSize) would still be +1.4 cm above surfY!
        const double surfY = double(tiltPool.y + 1) * double(VoxelSize);
        const Pose tiltPose{
            {double(tiltPool.x) * double(VoxelSize), surfY + 0.0934, (double(tiltPool.z) + 0.5 - 0.7071) * double(VoxelSize)},
            {0.38268343f, 0.0f, 0.0f, 0.92387953f}, // +45 deg around X
        };
        Frame tsf{};
        spawnDebrisPiece(game, tsf, tiltCube, tiltPose, {0.0, -2.0, 0.0}, {});
        const size_t impulsesBeforeTilt = game.waveImpulses.size();
        advance(game, shortCmd);
        expect(game.waveImpulses.size() > impulsesBeforeTilt,
               "45-degree tilted falling voxel crossing wet surface with its bottom corner must emit Splash");

        // DREV-051: fast vertical pitched cube whose WING (not tip!) sweeps through an adjacent wet cell mid-substep.
        const Cell wingPool = cellAt({feet[0] - 16.0, clearAirHeight(feet[0] - 16.0, feet[2] - 8.0), feet[2] - 8.0});
        for (int dz = -2; dz <= 2; ++dz)
            for (int dx = -2; dx <= 2; ++dx) {
                setVoxel(game.world, wingPool + Cell{dx, -3, dz}, Material::Granite);
                for (int dy = -2; dy <= 2; ++dy) setVoxel(game.world, wingPool + Cell{dx, dy, dz}, Material::Air);
            }
        // Wet cell at (wingPool.x, wingPool.y, wingPool.z + 1); cube's tip falls through dry wingPool.z while its
        // +Z tilted wing (extending +0.0884 m in Z) sweeps right through wingPool.z + 1 at mid-substep!
        seedWater(game.water, game.world, {wingPool + Cell{0, 0, 1}, wingPool + Cell{1, 1, 2}}, WaterUnits);
        const Cell wingMin = wingPool + Cell{0, 2, 0};
        VoxelPiece wingCube{Voxels({wingMin, wingMin + Cell{1, 1, 1}}), 20.0f, 0.7f};
        wingCube.voxels[wingMin] = Material::Basalt;
        const double wingSurfY = double(wingPool.y + 1) * double(VoxelSize);
        const Pose wingPose{
            {double(wingPool.x) * double(VoxelSize), wingSurfY + 0.10, double(wingPool.z) * double(VoxelSize)},
            {0.38268343f, 0.0f, 0.0f, 0.92387953f}, // +45 deg around X: center Z = wingPool.z + 0.0884, wing reaches z + 0.1768 > z + 0.125!
        };
        Frame wsf{};
        spawnDebrisPiece(game, wsf, wingCube, wingPose, {0.0, -40.0, 0.0}, {});
        const size_t impulsesBeforeWing = game.waveImpulses.size();
        advance(game, shortCmd);
        expect(game.waveImpulses.size() > impulsesBeforeWing,
               "Fast vertical pitched cube whose tilted wing sweeps a wet cell mid-substep must emit Splash");

        // DREV-051: fast diagonal cube starting before and ending past a wet cell in a single substep must emit Splash!
        const Cell diagPool = cellAt({feet[0] - 18.0, clearAirHeight(feet[0] - 18.0, feet[2] - 8.0), feet[2] - 8.0});
        for (int dz = -2; dz <= 2; ++dz)
            for (int dx = -2; dx <= 2; ++dx) {
                setVoxel(game.world, diagPool + Cell{dx, -2, dz}, Material::Granite);
                for (int dy = -1; dy <= 2; ++dy) setVoxel(game.world, diagPool + Cell{dx, dy, dz}, Material::Air);
            }
        seedWater(game.water, game.world, {diagPool, diagPool + Cell{1, 1, 1}}, WaterUnits);
        const Cell diagMin = diagPool + Cell{0, 2, 0};
        VoxelPiece diagCube{Voxels({diagMin, diagMin + Cell{1, 1, 1}}), 20.0f, 0.7f};
        diagCube.voxels[diagMin] = Material::Basalt;
        const double diagSurfY = double(diagPool.y + 1) * double(VoxelSize);
        const Pose diagPose{
            {double(diagPool.x) * double(VoxelSize) - 0.17, diagSurfY + 0.010, double(diagPool.z) * double(VoxelSize)},
            {0.0f, 0.0f, 0.0f, 1.0f},
        };
        Frame dsf{};
        spawnDebrisPiece(game, dsf, diagCube, diagPose, {42.0, -3.0, 0.0}, {});
        const size_t impulsesBeforeDiag = game.waveImpulses.size();
        advance(game, shortCmd);
        expect(game.waveImpulses.size() > impulsesBeforeDiag,
               "Fast diagonal cube sweeping through a wet cell mid-substep must emit Splash");
    }

    // 2d. DREV-012 sub-voxel anchor shift + dig & silent reanchor water loop (0 -> 0.05 -> 0.08 -> 0 m).
    {
        const geometry::Vec3 baseUp = game.anchor.up;
        const geometry::Vec3 east = game.anchor.east;
        const auto shiftUp = [&](double metersEast) {
            return geometry::normalized(baseUp * geometry::PlanetRadius + east * metersEast);
        };
        const geometry::Vec3 uEdit = geometry::normalized(geometry::localToEcef(game.anchor, feet[0] + 2.0, 0.0, feet[2] + 2.0));
        const double editAirY = std::max(*ready.ground, terrain::sampleTerrain(planet::planetTerrainContext(game.nature.sphere.planet), uEdit).ground) + 10.0;
        const Cell editCell = cellAt({feet[0] + 2.0, editAirY, feet[2] + 2.0});
        const Cell waterLoopCell = editCell + Cell{-1, 0, 0};
        setVoxel(game.world, editCell, Material::Basalt);
        markTerrainChanged(game, std::array{editCell});
        const size_t editsBeforeDig = game.worldEdits.size();

        // Shift +0.05 m, dig the reprojected basalt cell, then shift +0.03 m (+0.08 m total): must leave NO neighbor ghost!
        Command s1 = idleCommand();
        s1.teleportSphere = shiftUp(0.05);
        advance(game, s1);
        streamUntilReady();
        const geometry::Vec3 origEcef = geometry::localToEcef(
            geometry::anchorAt(baseUp),
            (editCell.x + 0.5) * double(VoxelSize),
            (editCell.y + 0.5) * double(VoxelSize),
            (editCell.z + 0.5) * double(VoxelSize));
        const geometry::Vec3 loc1 = geometry::ecefToLocal(game.anchor, origEcef);
        const Cell cell1 = cellAt({loc1.x, loc1.y, loc1.z});
        setVoxel(game.world, cell1, Material::Air);
        markTerrainChanged(game, std::array{cell1});
        expect(game.worldEdits.size() == editsBeforeDig,
               "Digging a reprojected voxel after 5 cm anchor shift must supersede its prior ECEF key (zero duplicate)");

        // Silent reanchor loop 0 -> 0.05 -> 0.08 -> 0 m (with non-mutating water ticks) must return exact water!
        Command s0 = idleCommand();
        s0.teleportSphere = baseUp;
        advance(game, s0);
        streamUntilReady();
        // Build sealed granite box around waterLoopCell so water ticks do not mutate its amount (100 -> 100).
        for (int dy = -1; dy <= 1; ++dy)
            for (int dz = -1; dz <= 1; ++dz)
                for (int dx = -1; dx <= 1; ++dx)
                    if (dx != 0 || dy != 0 || dz != 0)
                        setVoxel(game.world, waterLoopCell + Cell{dx, dy, dz}, Material::Granite);
        setVoxel(game.world, waterLoopCell, Material::Air);
        markTerrainChanged(game, std::array{waterLoopCell});
        seedWater(game.water, game.world, {waterLoopCell, waterLoopCell + Cell{1, 1, 1}}, 100);
        Command loopA = idleCommand(); loopA.teleportSphere = shiftUp(0.05); loopA.elapsed = 0.05; advance(game, loopA);
        Command loopB = idleCommand(); loopB.teleportSphere = shiftUp(0.08); loopB.elapsed = 0.05; advance(game, loopB);
        Command loopC = idleCommand(); loopC.teleportSphere = baseUp; advance(game, loopC);
        expect(waterAt(game.water, waterLoopCell) == 100 && waterAt(game.water, editCell) == 0,
               "Closed wet anchor loop with non-mutating water ticks must return 100 water units to exact original cell");
        expect(game.water.poreWater.contains(moistCell) && game.water.poreWater.at(moistCell) == poreUnits
                   && !game.water.poreWater.contains(moistCell + Cell{1, 0, 0}),
               "Silent sub-voxel reanchors must keep pore water attached to its original basalt voxel");

        // DREV-012: draining and refilling a cell via addWater (100 -> 0 -> 100) must invalidate its retained ECEF origin.
        expect(!game.water.origins.empty(), "Silent reanchor retained water origin before drain/refill");
        addWater(game.water, waterLoopCell, -100);
        expect(!game.water.origins.contains(waterLoopCell), "Draining via addWater must invalidate cell origin");
        addWater(game.water, waterLoopCell, 100);
        expect(!game.water.origins.contains(waterLoopCell), "Refilling via addWater must not revive stale cell origin");
    }

    // 2c. DREV-050: moving across a cloud cell within < 3 s updates mesoCloudCover immediately from cached latestClouds.
    {
        expect(game.latestClouds.has_value(), "Cloud projection is cached on Game");
        auto& cf = game.latestClouds->field;
        for (int b = 0; b < 3; ++b) std::fill(cf.band[b].cover.begin(), cf.band[b].cover.end(), 0.0f);
        const int targetCx = std::min(cf.size - 2, std::max(2, cf.size / 2 + 2));
        const int targetCz = std::min(cf.size - 2, std::max(2, cf.size / 2));
        cf.band[0].cover[size_t(targetCz) * size_t(cf.size) + size_t(targetCx)] = 0.85f;
        const double targetX = double(game.latestClouds->origin[0]) + (double(targetCx) + 0.5) * double(cf.cell);
        const double targetZ = double(game.latestClouds->origin[1]) + (double(targetCz) + 0.5) * double(cf.cell);
        Command hop = idleCommand();
        hop.elapsed = 1.0 / 60.0;
        hop.teleport = Position{targetX, *ready.ground + 50.0, targetZ};
        const Frame hopped = advance(game, hop);
        expect(std::abs(hopped.weather.cloudCover - 0.85) < 0.02,
               "Crossing a cloud cell boundary within < 3 s must update local cloudCover immediately");
    }

    // 3. Recenter > 98,304 m away and verify edits.log is still readable via takeEdits().
    Command farShift = idleCommand();
    farShift.teleport = Position{105000.0, *ready.ground + 100.0, 0.0};
    const Frame rec = advance(game, farShift);
    expect(rec.sphere.recentered, "Moving > 98304 m must recenter");
    const auto logged = takeEdits(game);
    expect(!logged.empty(), "takeEdits() must still return player edits after recenter");
    std::printf("  [SphereEngine] DREV-034 polar transport & DREV-012 persistent edits/water verified (%zu edits)\n",
                logged.size());
}

} // namespace

void testDayTimeRealTimeAccounting() {
    PlanetOptions opts{};
    opts.seed = 42;
    opts.age = 0.0;
    opts.threads = 1;
    opts.cubeReach = 64;
    Game game(opts);

    // 1. Ten 100 ms stalled frames (physics bounded at 50 ms, wall-clock calendarElapsed = 100 ms)
    //    must advance Day-Time by exact 1.0 s while keeping physics substeps bounded at 0.5 s.
    const double cal0 = game.calendar.seconds;
    const double clk0 = game.clock;
    for (int i = 0; i < 10; ++i) {
        Command cmd{};
        cmd.elapsed = 0.05;
        cmd.calendarElapsed = 0.10;
        cmd.active = true;
        cmd.timeRate = 1.0;
        cmd.direction = {0, 0, -1};
        const double clkBefore = game.clock;
        const Frame f = advance(game, cmd);
        expect(!f.timeJumped, "100 ms real-time frame does not trigger discrete timeJumped");
        expect((game.clock - clkBefore) <= 0.05 + 1e-6,
               "100 ms stalled frame keeps physics substeps bounded to <= 50 ms");
    }
    expect(std::abs((game.calendar.seconds - cal0) - 1.0) < 1e-6,
           "Ten 100 ms stalled frames advance 1x Day-Time by exact 1.0 s");
    expect(std::abs((game.clock - clk0) - 0.5) < 1.0 / 120.0 + 1e-6,
           "Ten 100 ms stalled frames advance bounded physics clock by ~0.5 s");

    // 2. Nonuniform intervals (including frames > 50 ms and > 100 ms) plus pause intervals (timeRate=0 and active=false).
    const double cal1 = game.calendar.seconds;
    const double nonuniformWall[] = {0.016, 0.120, 0.250, 0.008, 0.180, 0.033};
    double expectedWall = 0.0;
    for (double wallDt : nonuniformWall) {
        Command cmd{};
        cmd.elapsed = std::min(wallDt, 0.05);
        cmd.calendarElapsed = wallDt;
        cmd.active = true;
        cmd.timeRate = 1.0;
        cmd.direction = {0, 0, -1};
        const double clkBefore = game.clock;
        advance(game, cmd);
        expect((game.clock - clkBefore) <= 0.05 + 1.0 / 120.0 + 1e-6,
               "Nonuniform stalled frame keeps physics substeps bounded");
        expectedWall += wallDt;
    }
    // Pause via timeRate = 0 and via active = false (menu/globe): Day-Time must not move.
    advance(game, Command{.elapsed = 0.05, .calendarElapsed = 2.5, .active = true, .direction = {0, 0, -1}, .timeRate = 0.0});
    advance(game, Command{.elapsed = 0.05, .calendarElapsed = 3.5, .active = false, .direction = {0, 0, -1}, .timeRate = 1.0});
    expect(std::abs((game.calendar.seconds - cal1) - expectedWall) < 1e-6,
           "Nonuniform 1x frames advance Day-Time by exact wall sum while pauses add 0 s");

    // 3. Direct engine safety cap: elapsed > MaxPhysicsStepSeconds still bounds physics to <= 0.1 s.
    const double clk2 = game.clock;
    const double cal2 = game.calendar.seconds;
    advance(game, Command{.elapsed = 0.40, .active = true, .direction = {0, 0, -1}, .timeRate = 1.0});
    expect((game.clock - clk2) <= MaxPhysicsStepSeconds + 1.0 / 120.0 + 1e-6,
           "Oversized elapsed still caps physics substeps to MaxPhysicsStepSeconds (0.1 s)");
    expect(std::abs((game.calendar.seconds - cal2) - 0.40) < 1e-6,
           "Oversized ordinary elapsed preserves 1x Day-Time up to MaxCalendarStepSeconds");

    // 4. Pause-transition calendarCloseout preserves the final active slice for both inactive (menu/globe)
    //    and timeRate=0 transitions while keeping physics paused or strictly bounded and respecting the cap.
    const double cal3 = game.calendar.seconds;
    const double clk3 = game.clock;
    const Frame menuClose = advance(game, Command{
        .elapsed = 0.05, .calendarElapsed = 0.0, .calendarCloseout = 4.0,
        .active = false, .direction = {0, 0, -1}, .timeRate = 1.0});
    expect(!menuClose.timeJumped && std::abs((game.calendar.seconds - cal3) - 4.0) < 1e-6,
           "Menu/globe pause closeout preserves exact 4 s active Day-Time slice without timeJumped");
    expect(std::abs(game.clock - clk3) < 1e-12,
           "Menu/globe pause closeout keeps physics paused (0 s physics advance)");

    const double cal4 = game.calendar.seconds;
    const double clk4 = game.clock;
    const Frame rateClose = advance(game, Command{
        .elapsed = 0.05, .calendarElapsed = 0.0, .calendarCloseout = 4.0,
        .active = true, .direction = {0, 0, -1}, .timeRate = 0.0});
    expect(!rateClose.timeJumped && std::abs((game.calendar.seconds - cal4) - 4.0) < 1e-6,
           "timeRate=0 pause closeout preserves exact 4 s active Day-Time slice without timeJumped");
    expect((game.clock - clk4) <= 0.05 + 1.0 / 120.0 + 1e-6,
           "timeRate=0 pause closeout keeps physics substeps strictly bounded to <= 50 ms");

    const double cal5 = game.calendar.seconds;
    advance(game, Command{
        .elapsed = 0.05, .calendarElapsed = 0.0, .calendarCloseout = MaxCalendarStepSeconds + 15.0,
        .active = false, .direction = {0, 0, -1}, .timeRate = 1.0});
    expect(std::abs((game.calendar.seconds - cal5) - MaxCalendarStepSeconds) < 1e-6,
           "Direct engine calendarCloseout is capped to MaxCalendarStepSeconds");
    std::printf("  [SphereEngine] 1x Day-Time wall-clock & bounded physics substeps verified\n");
}

void testL5CheckpointReuse() {
    // Item 4a: Verify Game(opts, &l5Checkpoint) adopts the exact passed L5 checkpoint directly
    // (proven by shared IcoGrid pointer identity and zero evolution progress callbacks) instead
    // of rejecting it and recomputing from scratch.
    core::Workers workers(std::max(1u, std::thread::hardware_concurrency()));
    const planet::Planet l5 = planet::evolveStandardPlanet(77, 1.0e6, &workers);
    PlanetOptions opts{};
    opts.seed = 77;
    opts.age = l5.time + l5.pendingYears;
    opts.cubeReach = 64;
    opts.checkpointPublished = true;
    int evoProgressCount = 0;
    const auto t0 = std::chrono::steady_clock::now();
    Game game(opts, &l5, [&](const NatureProgress& p) {
        if (p.fraction > 0.015f && p.fraction < 0.89f) ++evoProgressCount;
    });
    const double ms = std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - t0).count();
    expect(game.nature.initialGeology != nullptr
               && game.nature.initialGeology->grid != nullptr
               && game.nature.initialGeology->grid.get() == l5.grid.get()
               && planet::matchesProductionProfile(*game.nature.initialGeology)
               && game.nature.initialGeology->seed == l5.seed
               && game.nature.initialGeology->time == l5.time
               && evoProgressCount == 0,
           "Game must adopt the exact passed standard-profile checkpoint (shared grid identity, zero evolution callbacks)");
    std::printf("  [SphereEngine] L5 checkpoint adoption verified (grid=%p, level=%d, evoCbs=%d, boot=%.1f ms)\n",
                static_cast<const void*>(game.nature.initialGeology->grid.get()),
                game.nature.initialGeology->grid->level, evoProgressCount, ms);
}

void testSphereEngine() {
    testL5CheckpointReuse();
    testSphereBootAndStreaming();
    testColumnDeterminism();
    testPolarTransportAndEditPersistence();
    testDayTimeRealTimeAccounting();
}
