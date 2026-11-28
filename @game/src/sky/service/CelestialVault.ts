import {
  AdditiveBlending, BufferGeometry, InstancedBufferAttribute, InstancedBufferGeometry, LessEqualDepth, Mesh,
  MeshBasicNodeMaterial, type Object3D, PlaneGeometry, Vector2,
} from "three/webgpu";
import {
  Fn, attribute, cameraProjectionMatrix, cameraViewMatrix, clamp, dot, exp, float, length, max, mix,
  positionLocal, pow, select, sin, smoothstep, uniform, uv, vec2, vec3, vec4,
} from "three/tsl";
import type { CelestialPlanet } from "../../../contract/GameBridge";
import { loadBsc5Catalogue } from "../fn/bsc5";
import { skyTransmittance } from "../fn/radiance";
import { bvToLinearRgb } from "../fn/starColor";
import type { SkyNodes } from "../type/SkyNodes";

const PlanetCount = 7;

// Renders the real Yale Bright Star Catalogue (BSC5: 9,096 J2000 stars to mag ~6.5) plus the 7 major planets
// (Mercury through Neptune, Standish JPL elements + Mallama & Hilton 2018 magnitudes) in a single instanced
// WebGPU draw call. Stars rotate with S2 sidereal rotation & axial precession, dim with atmospheric airmass
// extinction, twinkle gently near the horizon (zero twinkling in space or for planets), and vanish naturally
// against daylight/twilight sky brightness — while Venus shines cleanly as Evening/Morning Star in twilight!
export function createCelestialVault(parent: Object3D, sky: SkyNodes) {
  const cat = loadBsc5Catalogue();
  const total = cat.count + PlanetCount;

  const base = new PlaneGeometry(2, 2);
  const geom = new InstancedBufferGeometry();
  geom.index = base.index;
  geom.attributes.position = base.attributes.position;
  geom.attributes.uv = base.attributes.uv;
  geom.instanceCount = total;

  // Per-instance attributes (7 planets FIRST at indices 0..6, then 9,096 static BSC5 J2000 stars at 7..total-1):
  //   aStarDir: xyz = unit direction (local ENU for planets, J2000 for stars), w = 1 for planet, 0 for star
  //   aStarColor: rgb = Planckian linear colour from B-V, w = visual magnitude V
  // Storing planets first lets daytime frames draw only 7 instances AND restricts per-frame buffer uploads to 224 bytes!
  const dirData = new Float32Array(total * 4);
  const colorData = new Float32Array(total * 4);
  for (let p = 0; p < PlanetCount; p++) {
    dirData[p * 4 + 1] = -1;
    dirData[p * 4 + 3] = 1; // local ENU planet
    colorData[p * 4 + 3] = 20;
  }
  for (let i = 0; i < cat.count; i++) {
    const idx = PlanetCount + i;
    dirData[idx * 4 + 0] = cat.dirs[i * 3 + 0];
    dirData[idx * 4 + 1] = cat.dirs[i * 3 + 1];
    dirData[idx * 4 + 2] = cat.dirs[i * 3 + 2];
    dirData[idx * 4 + 3] = 0; // J2000 star
    colorData[idx * 4 + 0] = cat.colors[i * 3 + 0];
    colorData[idx * 4 + 1] = cat.colors[i * 3 + 1];
    colorData[idx * 4 + 2] = cat.colors[i * 3 + 2];
    colorData[idx * 4 + 3] = cat.mags[i];
  }

  const dirAttr = new InstancedBufferAttribute(dirData, 4);
  const colorAttr = new InstancedBufferAttribute(colorData, 4);
  geom.setAttribute("aStarDir", dirAttr);
  geom.setAttribute("aStarColor", colorAttr);

  const viewport = uniform(new Vector2(1440, 900));

  const material = new MeshBasicNodeMaterial({
    transparent: true,
    depthTest: true,
    depthWrite: false,
    depthFunc: LessEqualDepth,
    blending: AdditiveBlending,
    fog: false,
  });

  // Compute local ENU direction for each star/planet instance.
  const localDirNode = Fn(() => {
    const raw = attribute("aStarDir", "vec4");
    const rotated = sky.celestialX.mul(raw.x).add(sky.celestialY.mul(raw.y)).add(sky.celestialZ.mul(raw.z));
    return select(raw.w.greaterThan(0.5), raw.xyz, rotated).normalize();
  });

  // Place each star billboard on the exact infinite far plane (clip.z = 0.0 in reversed depth), sized in screen pixels.
  material.vertexNode = Fn(() => {
    const raw = attribute("aStarDir", "vec4");
    const col = attribute("aStarColor", "vec4");
    const mag = col.w;
    const dir = localDirNode();

    const viewDir = cameraViewMatrix.mul(vec4(dir, 0)).xyz;
    const clip = cameraProjectionMatrix.mul(vec4(viewDir, 1)).toVar();

    // Horizon dip from eye altitude on spherical planet.
    const dip = select(
      sky.sphereRadius.greaterThan(0),
      max(sky.eyeAltitude, 0).mul(2).div(max(sky.sphereRadius, 1)).sqrt().negate(),
      float(-0.02),
    );
    const visible = viewDir.z.lessThan(-0.001).and(dir.y.greaterThan(dip.sub(0.03)));

    // Crisp sub-pixel to multi-pixel halo radius by visual magnitude (generous quad room so radial falloff hits exact 0 before edges).
    const pxRadius = clamp(float(6.2).sub(mag.mul(0.62)), 2.0, 14.0).mul(select(raw.w.greaterThan(0.5), float(1.2), float(1.0)));
    const quad = positionLocal.xy;
    const offsetNdc = vec2(quad.x.mul(pxRadius).mul(2).div(viewport.x), quad.y.mul(pxRadius).mul(2).div(viewport.y));

    const outPos = vec4(clip.xy.add(offsetNdc.mul(clip.w)), float(0), clip.w);
    return select(visible, outPos, vec4(0, 0, -2, 1));
  })();

  material.colorNode = Fn(() => {
    const raw = attribute("aStarDir", "vec4");
    const col = attribute("aStarColor", "vec4");
    const mag = col.w;
    const isPlanet = raw.w.greaterThan(0.5);
    const dir = localDirNode();

    const p = uv().mul(2).sub(1);
    const r = length(p);
    // Strict circular window reaching exact 0 before the inscribed quad edge (r = 1) so even mag -4.6 Venus never clips to a square.
    const circleMask = smoothstep(1.0, 0.22, r);
    const core = exp(r.mul(r).mul(-24.0));
    const halo = exp(r.mul(-5.2)).mul(smoothstep(2.5, -3.5, mag)).mul(0.32);
    const psf = core.add(halo).mul(circleMask);

    // Physical Pogson flux 10^(-0.4 * mag) mapped perceptually across 8 magnitudes (mag -4.5 .. +6.5):
    // preserves clear visual hierarchy (dazzling Sirius/Venus & bright constellations vs delicate mag 5-6 pinpoints).
    const flux = pow(float(10), mag.mul(-0.4));
    const visualGain = pow(flux.mul(140), 0.62).mul(0.16);

    // Atmospheric spectral extinction (dims & reddens low stars, humid/dusty sea air & limb; zero extinction in space!).
    const trans = skyTransmittance(sky, dir);
    const hazeScale = exp(max(sky.eyeAltitude, 0).div(-1800));
    const hazeLoad = clamp(sky.airHaze.x.mul(2200).add(sky.airHaze.z), 0, 1.2).mul(hazeScale);

    // Subtle physical atmospheric scintillation near horizon (stronger in turbulent humid low air; zero in space or for planets).
    const lowHorizon = smoothstep(0.65, 0.04, max(dir.y, 0)).mul(sky.atmosphereScale).mul(float(0.65).add(hazeScale.mul(0.35)));
    const phase = dot(raw.xyz, vec3(127.1, 311.7, 74.7)).add(sky.skyTime.mul(6.8));
    const twinkle = select(isPlanet, float(1), float(1).add(sin(phase).mul(0.24).mul(lowHorizon)));

    // Horizon fade at Earth's curved limb.
    const dip = select(
      sky.sphereRadius.greaterThan(0),
      max(sky.eyeAltitude, 0).mul(2).div(max(sky.sphereRadius, 1)).sqrt().negate(),
      float(-0.02),
    );
    const above = smoothstep(dip.sub(0.008), dip.add(0.012), dir.y);

    // Sky brightness & atmospheric clarity contrast mask:
    // - Daylight hides all stars; twilight lets Venus & 1st-mag stars pierce through.
    // - Full Moon + directional lunar glare washes out faint mag 4..6.5 stars (restored during lunar eclipse!).
    // - Humid/dusty sea-level haze raises visual limiting magnitude vs razor-sharp Bortle-1 alpine peaks & space!
    const moonAbove = smoothstep(dip.sub(0.015), dip.add(0.03), sky.skyMoon.y);
    const moonPhase = pow(max(sky.moonState.x, 0), 1.35).mul(float(1).sub(sky.moonState.y.mul(0.95))).mul(moonAbove);
    const moonGlare = pow(max(dot(dir, sky.skyMoon), 0), 3.2).mul(moonPhase).mul(float(1).add(hazeLoad.mul(2.5))).mul(sky.atmosphereScale).mul(16);
    const hazeVeil = hazeLoad.mul(float(1.6).add(smoothstep(0.55, 0.05, max(dir.y, 0)).mul(3.2)));
    const glareBoost = pow(max(dot(dir, sky.skySun), 0), 8).mul(smoothstep(-0.02, 0.08, sky.skySun.y)).mul(160);
    const bright = max(sky.skyBrightness.mul(sky.atmosphereScale), 0);
    // Physical limiting-magnitude curve: moonless ~mag 6.5, Full Moon ~mag 3.8 (keeps constellations, hides faint
    // stars), civil twilight ~mag 1.0 + Venus, daylight hides all stars.
    const skyNoise = bright.mul(12).add(pow(bright, 2.4).mul(620)).add(moonGlare).add(hazeVeil).add(glareBoost);
    const contrast = smoothstep(skyNoise.mul(0.45), skyNoise.mul(2.1).add(0.008), flux.mul(120));

    // High-altitude / space clarity gently sharpens star brilliance above the atmosphere.
    const spaceBoost = mix(float(1.0), float(1.28), exp(max(sky.eyeAltitude, 0).div(-4500)).oneMinus());
    const radiance = col.rgb.mul(trans).mul(visualGain).mul(spaceBoost).mul(twinkle).mul(psf).mul(contrast).mul(above);
    return vec4(radiance, 1);
  })();

  const mesh = new Mesh(geom as unknown as BufferGeometry, material);
  mesh.frustumCulled = false;
  mesh.matrixAutoUpdate = false;
  mesh.renderOrder = -10;
  parent.add(mesh);

  let lastPlanets: readonly CelestialPlanet[] | undefined;

  return {
    update(planets: readonly CelestialPlanet[] | undefined, width: number, height: number) {
      viewport.value.set(Math.max(1, width), Math.max(1, height));
      const skyBright = sky.skyBrightness.value * sky.atmosphereScale.value;
      geom.instanceCount = skyBright > 0.32 ? PlanetCount : total;
      if (!planets || planets === lastPlanets) return;
      lastPlanets = planets;
      const count = Math.min(PlanetCount, planets.length);
      let changed = false;
      for (let i = 0; i < count; i++) {
        const p = planets[i];
        const o = i * 4;
        if (Math.abs(dirData[o + 0] - p.dir[0]) > 1e-5
          || Math.abs(dirData[o + 1] - p.dir[1]) > 1e-5
          || Math.abs(dirData[o + 2] - p.dir[2]) > 1e-5
          || Math.abs(colorData[o + 3] - p.magnitude) > 5e-3) {
          changed = true;
          dirData[o + 0] = p.dir[0];
          dirData[o + 1] = p.dir[1];
          dirData[o + 2] = p.dir[2];
          dirData[o + 3] = 1;
          const [r, g, b] = bvToLinearRgb(p.bv);
          colorData[o + 0] = r;
          colorData[o + 1] = g;
          colorData[o + 2] = b;
          colorData[o + 3] = p.magnitude;
        }
      }
      if (!changed) return;
      dirAttr.clearUpdateRanges();
      dirAttr.addUpdateRange(0, PlanetCount * 4);
      dirAttr.needsUpdate = true;
      colorAttr.clearUpdateRanges();
      colorAttr.addUpdateRange(0, PlanetCount * 4);
      colorAttr.needsUpdate = true;
    },
    dispose() {
      parent.remove(mesh);
      base.dispose();
      geom.dispose();
      material.dispose();
    },
  };
}
