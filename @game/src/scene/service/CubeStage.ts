// Cohesive 3D world stage coordinator (~385 lines): binds scene lighting, Sky-View LUT, celestial/aurora/lightning/
// tornado vaults, wave/underwater uniforms, weather precipitation, rainbows, and post-processing into one per-frame sync.
import { Color, DirectionalLight, Group, HemisphereLight, type PerspectiveCamera, type Scene, Vector2, Vector3, type WebGPURenderer } from "three/webgpu";
import { uniform } from "three/tsl";
import type { BrushShape, CelestialFrame, CloudField, Frame, Point, StormFrame, WaveFrame, WorldInfo } from "../../../contract/GameBridge";
import { createBrushIndicator } from "../../brush/service/BrushIndicator";
import { findWeather, type WeatherSought } from "../../clouds/fn/findWeather";
import { createCloudPass } from "../../clouds/service/CloudPass";
import { createClouds } from "../../clouds/service/Clouds";
import { createCloudShadow } from "../../clouds/service/CloudShadow";
import { cubeSurface } from "../../cubes/fn/cubeSurface";
import { createLevelTable } from "../../cubes/fn/levelTable";
import { createCubeTerrain } from "../../cubes/service/CubeTerrain";
import { createLevelHeights } from "../../cubes/service/LevelHeights";
import { createParticleScene } from "../../particles/service/ParticleScene";
import { cascadeOf } from "../../shadow/constant/cascades";
import { createSunShadow, type ShadowView } from "../../shadow/service/SunShadow";
import { FlashlightPresets } from "../../sky/fn/flashlight";
import { computeFogState } from "../../sky/fn/fogModel";
import { skyBackground } from "../../sky/fn/radiance";
import { getMilkyWayTexture } from "../../sky/fn/skyAssets";
import { createAuroraVault } from "../../sky/service/AuroraVault";
import { createCelestialVault } from "../../sky/service/CelestialVault";
import { createCometVault } from "../../sky/service/CometVault";
import { createDaylight } from "../../sky/service/Daylight";
import { createMeteorVault } from "../../sky/service/MeteorVault";
import { createMoonMesh } from "../../sky/service/MoonMesh";
import { createSkyLut } from "../../sky/service/SkyLut";
import { createSnowField } from "../../snow/service/SnowField";
import { createGlobeShell } from "../../sphere/service/GlobeShell";
import { sheetSurface } from "../../water/fn/sheetSurface";
import { voxelWaterSurface } from "../../water/fn/voxelWaterSurface";
import { createWaveField } from "../../water/service/WaveField";
import { createVoxelWater } from "../../water/service/VoxelWater";
import { Shelter } from "../../weather/constant/fall";
import { createLightningVault } from "../../weather/service/LightningVault";
import { createPrecipitation } from "../../weather/service/Precipitation";
import { createTornadoVault } from "../../weather/service/TornadoVault";
import { GroundRepeat } from "../constant/grain";
import { groundPalette } from "../fn/groundPalette";
import { renderOriginStep } from "../fn/renderOriginStep";

// A jump of the eye beyond this is a teleport or a respawn: cut to it instead of gliding.
const CutDistance = 250;

// Everything one world puts on screen. World positions are doubles and can be millions of metres from the world
// origin, so `content` is offset by a render origin near the camera: the matrices handed to the GPU and every
// shader's "world" position are then small render-space numbers. The origin moves in whole repeats of the cubes'
// grain.
export function createCubeStage(scene: Scene, camera: PerspectiveCamera, world: WorldInfo) {
  const step = renderOriginStep(world.voxelSize);
  const content = new Group();
  content.matrixAutoUpdate = false;
  scene.add(content);
  const viewDistance = world.cubes?.viewDistance ?? world.far.viewDistance;
  const sphereRadius = world.sphere?.radius ?? 0;
  // Reversed float depth keeps sub-millimetre precision at 0.055 m while reaching across the 6,371 km globe.
  camera.far = sphereRadius > 0 ? Math.max(viewDistance * 2, sphereRadius * 4) : viewDistance * 2;
  camera.updateProjectionMatrix();

  // A recording made before the clean air was part of the world cannot be drawn in it.
  if (!world.air) throw new Error("This world has no clean air (WorldInfo.air): its addon or recording predates it");
  // Oceanless Hadean worlds set seaLevel to -1e5; anchor atmospheric optics to mean crust height (-4 km) instead.
  const airSeaLevel = world.seaLevel > -50000 ? world.seaLevel : -4000;
  const daylight = createDaylight(viewDistance, world.air, sphereRadius);
  daylight.rebase(airSeaLevel);
  const sky = daylight.nodes;
  const skyLut = createSkyLut(sky);
  sky.skyLut = skyLut.texture;
  const globeShell = world.sphere ? createGlobeShell(scene, world.sphere, sky) : undefined;
  const { texture: milkyWay } = getMilkyWayTexture();
  scene.backgroundNode = skyBackground(sky, milkyWay);
  const celestialVault = createCelestialVault(scene, sky);
  const moonMesh = createMoonMesh(scene, sky);
  const cometVault = createCometVault(scene, sky);
  const meteorVault = createMeteorVault(scene, sky);
  const auroraVault = createAuroraVault(scene, sky);
  // three.js's own materials, which the particles and the brush use, are lit by these two; their sun takes the cloud
  // over the eye.
  const ambient = new HemisphereLight();
  const sun = new DirectionalLight();
  scene.add(ambient, sun);

  const anchor = uniform(new Vector3());
  const levels = createLevelTable();
  const palette = groundPalette(world);
  const clouds = createClouds();
  // Drive cloud shadows from active primary directional light (`sunDirection`: Sun by day, Moon by night!).
  const cloudShadow = createCloudShadow(clouds.nodes, sky.sunDirection);
  const shadow = createSunShadow(world, levels, cloudShadow.shade);
  const snow = createSnowField(world);
  const heights = createLevelHeights(world);
  const waves = createWaveField();
  const tornadoVault = createTornadoVault(scene, sky);
  const cloudPass = createCloudPass(clouds.nodes, sky, waves.nodes, shadow.nodes, levels, heights.nodes, viewDistance, tornadoVault.nodes);
  const magmaId = world.materials.findIndex(({ name }) => name === "Magma");
  const surface = cubeSurface({ sky, levels, palette, anchor, shadow: shadow.nodes, snow: snow.nodes, land: heights.nodes, magmaId, clip: true });
  const surfaceSolid = cubeSurface({ sky, levels, palette, anchor, shadow: shadow.nodes, snow: snow.nodes, land: heights.nodes, magmaId, clip: false });
  const sheet = sheetSurface(sky, levels, shadow.nodes, waves.nodes, auroraVault.nodes, heights.nodes);
  const terrain = createCubeTerrain(content, world, levels, surface, sheet, shadow.casting, heights, surfaceSolid);
  const liquid = world.materials.find(({ matter }) => matter === "liquid")?.color ?? 0x2f939b;
  const wet = voxelWaterSurface(sky, shadow.nodes, new Color(liquid), waves.nodes, auroraVault.nodes);
  const water = createVoxelWater(content, world, wet);
  const particles = createParticleScene(content);
  const brush = createBrushIndicator(content, world);
  const precipitation = createPrecipitation(scene, camera, sky);
  const lightningVault = createLightningVault(scene, sky);

  const origin = new Vector3();
  const eyeTarget = new Vector3();
  const eye = new Vector3();
  let field: CloudField | undefined;
  let lastSphere: Frame["sphere"] | undefined;
  let lastWeather: Frame["weather"] | undefined;
  let lastStorm: StormFrame | undefined;
  let lastCelestial: CelestialFrame | undefined;
  let lastWaves: WaveFrame | undefined;
  let recentRain = 0;
  const viewportSize = new Vector2(1440, 900);
  const camForward = new Vector3();
  let recentered = false;
  let lastCalendarSec: number | undefined;
  let cutExposure = false;
  let ground: number | null = null;
  let waterLevel: number | null = null;
  let waterDepth: number | null = null;
  let plain = false;
  let cloudy = true;
  let flashlightLevel = 0;
  let dt = 0;
  let squares: ReturnType<typeof terrain.place> = [];
  // What the shadows are cast from, kept from frame to frame: the cascade a stamp is asked for picks its levels.
  let stamped = 0;
  const ofStamped = (level: number) => cascadeOf(level) === stamped;
  const view: ShadowView = {
    origin, eye, ground, sun: sky.sunDirection.value, squares,
    stamp: (cascade) => { stamped = cascade; return terrain.stamp(ofStamped); },
  };
  let placed = false;

  function rebase(around: Vector3) {
    if (Math.max(Math.abs(around.x - origin.x), Math.abs(around.y - origin.y), Math.abs(around.z - origin.z)) <= step) return;
    origin.copy(around).divideScalar(step).round().multiplyScalar(step);
    content.position.copy(origin).negate();
    content.updateMatrix();
    const within = (value: number) => value - Math.floor(value / GroundRepeat) * GroundRepeat;
    anchor.value.set(within(origin.x), within(origin.y), within(origin.z));
    daylight.rebase(airSeaLevel - origin.y);
    snow.rebase(origin);
  }

  return {
    // Plain shading shows the ground alone: neutral light and thin air.
    shade(value: boolean) {
      plain = value;
      daylight.shade(value);
    },
    // False hides the clouds, their shadows and what falls from them; the weather itself goes on.
    veil(shown: boolean) { cloudy = shown; },
    // Cycles handheld flashlight intensity: 0 = Off, 1 = Pocket LED, 2 = Mega Searchlight, 3 = Overdrive Flood.
    setFlashlight(level: number) {
      flashlightLevel = ((level % FlashlightPresets.length) + FlashlightPresets.length) % FlashlightPresets.length;
    },
    // Stops the light's easing until the next pose: frames drawn without a pose (a bench) take no time.
    hold() { dt = 0; },
    get cloudsShown() { return cloudy; },
    findWeather: (sought: WeatherSought) => field ? findWeather(field, sought) : undefined,
    counts: terrain.counts,
    get exposure() { return daylight.exposure; },
    consumeExposureCut() {
      const cut = cutExposure;
      cutExposure = false;
      return cut;
    },
    get air() { return daylight.air; },
    apply(frame: Frame) {
      terrain.apply(frame);
      water.apply(frame);
      particles.apply(frame.particles, frame.particleOrigin);
      eyeTarget.set(...frame.eye);
      if (lastCalendarSec !== undefined && Math.abs(frame.calendar.seconds - lastCalendarSec) > 600) {
        // Large calendar skip (+1 day / +1 season): drop stale temporal clouds, cloud shadows, lightning & rain memory.
        cloudPass.forget();
        cloudShadow.invalidate();
        lightningVault.forget();
        recentRain = 0;
        cutExposure = true;
      }
      lastCalendarSec = frame.calendar.seconds;
      daylight.turnMoon(frame.moon);
      daylight.turn(frame.sun, frame.ground === null ? null : frame.ground - airSeaLevel);
      if (frame.celestial) lastCelestial = frame.celestial;
      if (frame.waves) lastWaves = frame.waves;
      if (frame.sphere) {
        lastSphere = frame.sphere;
        if (frame.sphere.recentered) recentered = true;
      }
      lastWeather = frame.weather;
      lastStorm = frame.storm;
      ground = frame.ground;
      waterLevel = frame.waterLevel;
      waterDepth = frame.waterDepth;
      clouds.apply(frame, performance.now());
      precipitation.apply(frame);
      if (frame.clouds && frame.clouds !== field) {
        field = frame.clouds;
        snow.apply(field);
        snow.rebase(origin);
      }
    },
    target(point: Point | undefined, shape: BrushShape, radius: number) {
      brush.show(point, shape, radius);
    },
    // Poses the camera and everything that follows it. Before the player has entered, the view pans slowly from
    // where they stand.
    pose(entered: boolean, yaw: number, pitch: number, elapsed: number, time: number) {
      dt = elapsed;
      if (!placed || recentered || eye.distanceTo(eyeTarget) > CutDistance) {
        eye.copy(eyeTarget);
        cloudPass.forget();
        lightningVault.forget();
        recentRain = 0;
        recentered = false;
      } else eye.lerp(eyeTarget, 1 - Math.exp(-32 * dt));
      placed = true;
      rebase(eye);
      camera.position.copy(eye).sub(origin);
      if (lastSphere) globeShell?.pose(lastSphere, origin, camera.position);
      if (entered) {
        // Visceral hurricane eyewall / violent gale wind buffeting (zero in shelter, underwater, calm eye, or plain mode).
        const aboveSurface = (ground === null || eye.y > ground - Shelter) && (waterLevel === null || eye.y > waterLevel + 0.1);
        const gale = !plain && aboveSurface ? (lastStorm?.hurricaneWind ?? 0) : 0;
        if (gale > 0.05) {
          const g = Math.min(1, gale);
          const gust = Math.sin(time * 2.1) * 0.55 + Math.sin(time * 5.3 + 1.4) * 0.30 + Math.cos(time * 9.7) * 0.15;
          const gust2 = Math.cos(time * 2.9 + 0.7) * 0.65 + Math.sin(time * 6.8) * 0.35;
          camera.rotation.set(pitch + gust2 * g * 0.0065, yaw + gust * g * 0.0055, gust * g * 0.017);
        } else {
          camera.rotation.set(pitch, yaw, 0);
        }
      } else {
        camera.rotation.set(-0.05, 0.6 + Math.sin(time * 0.05) * 0.4, 0);
      }
      squares = terrain.place(origin, camera, sphereRadius);
    },
    // Draws the view: the shadow maps that are due, the scene, then the clouds over it onto the screen. `counted`
    // runs straight after the scene is drawn, while the renderer's counts are the scene's. Call after pose.
    draw(renderer: WebGPURenderer, counted: () => void) {
      const now = performance.now();
      renderer.getDrawingBufferSize(viewportSize);
      const eyeAlt = lastSphere ? Math.max(0, lastSphere.altitude - airSeaLevel) : Math.max(0, eye.y - airSeaLevel);
      const fireball = meteorVault.update(lastCelestial, dt);
      const aboveWaterApprox = waterLevel === null || eye.y > waterLevel - 0.1;
      const lightning = lightningVault.update(lastStorm, eye, origin, ground, dt, !plain && cloudy && aboveWaterApprox);
      const transient = fireball && lightning.transient
        ? (lightning.transient.magnitude < fireball.magnitude ? lightning.transient : fireball)
        : (lightning.transient ?? fireball);
      const shown = clouds.update(renderer, origin, eye, now) && !plain && cloudy;
      const overhead: [number, number] = [0, 0];
      if (shown) clouds.field.overcast(eye.x, eye.z, overhead);

      // Estimate how directly the player is staring into the unoccluded bright Sun for iris adaptation.
      camera.updateMatrixWorld();
      camera.getWorldDirection(camForward);
      // Handheld flashlight beam anchored just right/below eye for natural close-range surface relief.
      const preset = FlashlightPresets[plain ? 0 : flashlightLevel];
      if (preset.power > 0) {
        const cm = camera.matrixWorld.elements;
        sky.flashOrigin.value.set(
          camera.position.x + cm[0] * 0.16 - cm[4] * 0.14,
          camera.position.y + cm[1] * 0.16 - cm[5] * 0.14,
          camera.position.z + cm[2] * 0.16 - cm[6] * 0.14,
          preset.range,
        );
        sky.flashDir.value.set(camForward.x, camForward.y, camForward.z, preset.power);
        sky.flashCone.value.set(preset.innerCos, preset.outerCos, preset.refDist, 0);
      } else {
        sky.flashDir.value.w = 0;
      }
      const sunAlign = Math.max(0, camForward.dot(sky.skySun.value));
      const sunBright = Math.min(1, (0.2126 * sky.sunDisc.value.r + 0.7152 * sky.sunDisc.value.g + 0.0722 * sky.sunDisc.value.b) * 0.5);
      const aboveGround = ground === null || eye.y > ground - 1.5;
      const sunStare = aboveGround && sky.skySun.value.y > 0.01
        ? Math.pow(Math.max(0, (sunAlign - 0.72) / 0.28), 1.6) * sunBright * (1 - 0.85 * overhead[0]) * (1 - sky.solarEclipse.value)
        : 0;

      daylight.turnCelestial(lastCelestial, eyeAlt, now / 1000, transient, sunStare);
      waves.update(lastWaves, origin, dt);
      celestialVault.update(lastCelestial?.planets, viewportSize.x, viewportSize.y);
      moonMesh.update(lastCelestial);
      cometVault.update(lastCelestial?.comets);
      auroraVault.update(camera, lastSphere, lastCelestial, now / 1000);

      // With the clouds hidden the light is the clear sky's.
      cloudShadow.update(renderer, origin, eye, ground ?? eye.y, shown, now, overhead, sky.sunDirection.value);
      daylight.cover(overhead[0], overhead[1], dt);
      daylight.haze(clouds.field.air(eye.x, eye.z), dt);
      // Sync Three.js built-in lights (particles & brush) AFTER daylight/cloudShadow finish updating so they are never 1 frame stale.
      ambient.color.copy(sky.skyLight.value);
      ambient.groundColor.copy(sky.groundLight.value);
      sun.color.copy(sky.sunLight.value).multiplyScalar(cloudShadow.shade.beyond.value);
      sun.position.copy(sky.sunDirection.value);
      skyLut.update(renderer);
      // Only evaluate full 6-component CPU wave surface height when within wave/dive reach of sea level.
      const oceanSurfaceY = waterLevel !== null && eye.y < waterLevel + 14
        ? waves.surfaceHeightAt(lastWaves, eye.x, eye.z, ground)
        : waterLevel;
      const voxelSurfaceY = waterDepth !== null && waterDepth > 0 ? (eye.y - 1.585 + waterDepth) : null;
      const waterSurfaceY = oceanSurfaceY !== null && voxelSurfaceY !== null
        ? Math.max(oceanSurfaceY, voxelSurfaceY)
        : (oceanSurfaceY ?? voxelSurfaceY);
      // Enable per-pixel near-plane waterline evaluation whenever the camera is within wave reach of the surface!
      const nearOcean = oceanSurfaceY !== null && eye.y < oceanSurfaceY + 2.2;
      const nearVoxel = voxelSurfaceY !== null && eye.y < voxelSurfaceY + 0.5;
      const waterMode = nearOcean ? 1 : (nearVoxel ? 2 : 0);
      const flatWaterY = voxelSurfaceY ?? -1e9;
      const eyeDepthCenter = waterSurfaceY !== null ? waterSurfaceY - eye.y : -10;
      waves.setEyeDepth(eyeDepthCenter);
      const isSubmerged = waterSurfaceY !== null && eye.y < waterSurfaceY - 0.01;
      const fxShown = !plain && cloudy && !isSubmerged;
      precipitation.update(eye, now / 1000, fxShown, lightning.fogFlash);
      tornadoVault.update(lastStorm, eye, origin, now / 1000, fxShown, lightning.fogFlash);
      const au = lastCelestial?.aurora;
      const darkSky = Math.max(0, Math.min(1, (0.26 - sky.skyBrightness.value * sky.atmosphereScale.value) / 0.24));
      const cloudAuroraPass = shown ? Math.max(0.02, 1 - overhead[0] * (1 - Math.exp(-overhead[1] * 0.35))) : 1;
      const auStrength = au && darkSky > 0.01
        ? Math.min(1.4, (au.localIntensity * 0.55 + au.intensity * 0.22) * darkSky) * cloudAuroraPass
        : 0;
      const auroraGlow: readonly [number, number, number, number] = au && auStrength > 0.01
        ? [
            0.18 * au.oxygenShare + 0.36 * au.nitrogenShare,
            0.98 * au.oxygenShare + 0.42 * au.nitrogenShare,
            0.48 * au.oxygenShare + 0.96 * au.nitrogenShare,
            auStrength,
          ]
        : [0, 0, 0, 0];

      view.ground = ground;
      view.squares = squares;
      shadow.cast(renderer, view);
      cloudPass.scene(renderer, scene, camera);
      counted();
      const w = lastWeather;
      const windX = w?.wind[0] ?? 0;
      const windZ = w?.wind[1] ?? 0;
      const windSpeed = Math.hypot(windX, windZ);
      const rainNow = w?.rain ?? 0;
      const dustStorm = lastStorm?.dustStorm ?? 0;
      const hurricaneWind = lastStorm?.hurricaneWind ?? 0;
      recentRain = Math.max(rainNow, recentRain * Math.exp(-dt * 0.035));

      // Physical atmospheric rainbow optics (primary + secondary + up to 3 stacked Airy supernumerary arcs):
      // Triggered by local rain, post-shower humid mist, OR a distant sunlit rain curtain in the antisolar direction!
      const sunY = sky.skySun.value.y;
      const sunRise = Math.max(0, Math.min(1, (sunY - 0.01) / 0.07));
      const sunCap = Math.max(0, Math.min(1, (0.80 - sunY) / 0.24));
      let distantRainMmH = 0;
      if (field && sunRise > 0.01 && sunCap > 0.01) {
        const horiz = Math.hypot(sky.skySun.value.x, sky.skySun.value.z);
        if (horiz > 0.05) {
          const ax = -sky.skySun.value.x / horiz;
          const az = -sky.skySun.value.z / horiz;
          const span = field.cell * field.cells;
          for (const distM of [2000, 5500, 11000, 18000]) {
            const wx = eye.x + ax * distM;
            const wz = eye.z + az * distM;
            const fx = (((wx - field.origin[0]) % span) + span) % span;
            const fz = (((wz - field.origin[1]) % span) + span) % span;
            const ix = Math.min(field.cells - 1, Math.floor(fx / field.cell));
            const iz = Math.min(field.cells - 1, Math.floor(fz / field.cell));
            const mmh = field.rain[iz * field.cells + ix] * 3600;
            if (mmh > distantRainMmH) distantRainMmH = mmh;
          }
        }
      }
      const effectiveRain = Math.max(rainNow, recentRain, distantRainMmH * 0.9);
      const warmLiquid = Math.max(0, Math.min(1, ((w?.temperature ?? 15) - 0.5) / 2.5));
      const tropospheric = Math.max(0, Math.min(1, (8500 - eyeAlt) / 2500));
      const outdoors = ground === null || eye.y > ground - Shelter;
      const rainCurtain = Math.min(
        1,
        Math.sqrt(effectiveRain / 3.8)
          + Math.max(0, (w?.humidity ?? 0) - 0.84) * 0.85 * Math.min(1, overhead[0] * 1.8) * (effectiveRain > 0.05 ? 1 : 0.35),
      );
      // Direct collimated sunlight MUST actually pierce the cloud deck behind the player (toward +skySun)
      // to form a rainbow: solid overcast / hurricane eyewall cloud deck blocks direct rays -> ZERO rainbow!
      const sunHoriz = Math.hypot(sky.skySun.value.x, sky.skySun.value.z);
      const pierceDist = Math.min(22000, 1800 / Math.max(sunY, 0.08));
      const sunBehind = shown && sunHoriz > 0.02
        ? clouds.field.overcast(
            eye.x + (sky.skySun.value.x / sunHoriz) * pierceDist,
            eye.z + (sky.skySun.value.z / sunHoriz) * pierceDist,
          )
        : overhead;
      const directTrans = (o: readonly [number, number]) => Math.max(0, 1 - o[0] * (1 - Math.exp(-o[1] * 0.35)));
      // Average sun transmittance behind the player and locally so sun-breaks & sunlit hurricane eyes shine cleanly.
      const sunPass = Math.max(directTrans(sunBehind), directTrans(overhead) * 0.75);
      const sunDirect = Math.max(0, Math.min(1, (sunPass - 0.16) / 0.52));
      const rainbowStrength = fxShown && outdoors
        ? sunRise * sunCap * (1 - sky.solarEclipse.value) * rainCurtain * sunDirect * warmLiquid * tropospheric * (1 - dustStorm)
        : 0;
      const supernumerary = Math.max(0, Math.min(1, (12 - effectiveRain) / 11.5)) * (0.45 + 0.55 * (1 - hurricaneWind));
      const rainbow: readonly [number, number, number, number] = [rainbowStrength, supernumerary, 1, 0];

      const activeLightLum = 0.2126 * sky.sunLight.value.r + 0.7152 * sky.sunLight.value.g + 0.0722 * sky.sunLight.value.b;
      const fogState = computeFogState({
        temperatureC: w?.temperature ?? 15,
        humidity: w?.humidity ?? 0.55,
        rainMmH: rainNow,
        snowMmH: w?.snow ?? 0,
        windSpeed,
        dust: Math.min(1, (lastSphere?.dust ?? 0) / 2.5e-5),
        dustStorm,
        hurricaneWind,
        airHaze: daylight.air?.haze.haze ?? 0.08,
        sunY,
        activeLightY: sky.sunDirection.value.y,
        activeLightLum,
        cloudCover: overhead[0],
        seaLevel: airSeaLevel,
        groundY: ground,
        eyeAltAboveSea: eyeAlt,
        plain,
      });
      cloudPass.finish(
        renderer, camera, eye, shown, waterMode, flatWaterY, eyeDepthCenter, waves.nodes.waveMeta.value.x, auroraGlow,
        {
          state: fogState,
          origin,
          windX,
          windZ,
          lightningFlash: lightning.fogFlash,
          cloudFlashPos: lightning.cloudFlashPos,
          rainbow,
          sunOpen: (aboveGround ? 1 : 0) * (1 - 0.85 * overhead[0]) * (1 - sky.solarEclipse.value),
        },
      );
    },
    // Profiles isolated GPU passes on the already-posed frame (called only from `CubeScene.bench`).
    async benchPasses(renderer: WebGPURenderer, device: { queue: { onSubmittedWorkDone(): Promise<void> } }, frames: number) {
      const time = async (fn: () => void) => {
        fn();
        await device.queue.onSubmittedWorkDone();
        const t0 = performance.now();
        for (let i = 0; i < frames; i++) fn();
        await device.queue.onSubmittedWorkDone();
        return Number(((performance.now() - t0) / frames).toFixed(3));
      };
      const sceneMs = await time(() => cloudPass.scene(renderer, scene, camera));
      // Sub-breakdown of sceneMs: isolate terrain+water (`content`) vs sky/vaults/MSAA overhead.
      const prevVis = content.visible;
      content.visible = false;
      const sceneSkyOnlyMs = await time(() => cloudPass.scene(renderer, scene, camera));
      content.visible = prevVis;
      const gtaoMs = await time(() => cloudPass.drawGtao(renderer));
      const fogMs = await time(() => cloudPass.drawFog(renderer));
      const cloudMarchMs = await time(() => cloudPass.drawCloudMarch(renderer));
      const composeCloudyMs = await time(() => cloudPass.drawCompose(renderer, true));
      const composeClearMs = await time(() => cloudPass.drawCompose(renderer, false));
      return { sceneMs, sceneSkyOnlyMs, gtaoMs, fogMs, cloudMarchMs, composeCloudyMs, composeClearMs };
    },
    dispose() {
      const parts = [
        terrain, water, particles, brush, surface, surfaceSolid, sheet, wet, palette, ambient, sun, shadow, snow, clouds,
        cloudShadow, cloudPass, celestialVault, moonMesh, cometVault, meteorVault, auroraVault, waves, skyLut,
      ];
      for (const part of [...parts, precipitation, lightningVault, tornadoVault]) {
        part.dispose();
      }
      heights.dispose();
      globeShell?.dispose();
      scene.backgroundNode = null;
      scene.remove(content, ambient, sun);
    },
  };
}
