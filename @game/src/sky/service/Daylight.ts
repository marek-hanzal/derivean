// Cohesive unified sky-lighting & exposure owner (~415 lines): manages physical Rayleigh/Mie/Ozone uniforms,
// single-rule Sun/Moon/Venus/fireball irradiance & shadow-caster selection, cloud veil easing, and eye adaptation.
import { Color, Vector2, Vector3, Vector4 } from "three/webgpu";
import { renderGroup, uniform } from "three/tsl";
import type { CelestialFrame, Point } from "../../../contract/GameBridge";
import { Adaptation, AirEnd, ExposedLight, Exposure, ExposureRange, GroundBounce, GroundTint, ReliefSun, StillAir } from "../constant/air";
import { sunThrough } from "../../clouds/fn/sunThrough";
import { eyeAir } from "../fn/aerial";
import { createSkyLight, NightIrradianceFloor, setSkyLight, SunStrength } from "../fn/skyLight";
import { bennettRefractionRad, bvToLinearRgb, irradianceRatioFromMag, skyTransmittanceCpu, sphericalHorizonSin } from "../fn/starColor";
import type { AirOptics } from "../type/AirOptics";
import type { HazeAir } from "../type/HazeAir";
import type { SeenAir } from "../type/SeenAir";
import type { SkyNodes } from "../type/SkyNodes";

const PlainAir = 0.35;
const AltitudeStep = 25;
const Setting = [0.005, 0.045] as const;
const luminance = (color: Color) => 0.2126 * color.r + 0.7152 * color.g + 0.0722 * color.b;
const smoothstep = (a: number, b: number, x: number) => {
  const t = Math.max(0, Math.min(1, (x - a) / (b - a)));
  return t * t * (3 - 2 * t);
};
const finite = (air: HazeAir) => Number.isFinite(air.haze) && Number.isFinite(air.top) && Number.isFinite(air.veil)
  && air.spectrum.every(Number.isFinite) && air.albedo.every(Number.isFinite);

export interface TransientSkyLight {
  dir: Point;
  magnitude: number;
  color: [number, number, number];
}

// Unified physical sky-light, atmosphere, J2000 celestial orientation, and exposure controller.
// Follows the single rule: every sky object (Sun, Moon, Venus, bright fireballs) delivers irradiance from its
// magnitude through the same atmospheric airmass extinction, and the brightest source above the horizon drives
// direct lighting and cast shadows.
export function createDaylight(viewDistance: number, optics: AirOptics, sphereRadius = 0) {
  const light = createSkyLight();
  // Unrefracted true Sun & Moon directions from S2 (kept separate so Bennett refraction never accumulates).
  const rawSun: Point = [0, 1, 0];
  const rawSunVec = new Vector3(0, 1, 0);
  const rawMoonVec = new Vector3(0, -1, 0);
  const nodes: SkyNodes = {
    skySun: uniform(light.skySun.value),
    skyMoon: uniform(new Vector3(0, -1, 0)),
    sphereRadius: uniform(sphereRadius),
    skyZenith: uniform(light.skyZenith.value),
    skyHorizon: uniform(light.skyHorizon.value),
    skyGlow: uniform(light.skyGlow.value),
    sunDisc: uniform(light.sunDisc.value),
    sunDirect: uniform(light.sunLight.value),
    sunDirection: uniform(new Vector3(0, 1, 0)),
    sunLight: uniform(new Color()),
    moonLight: uniform(new Color()),
    refLuminance: uniform(0.5),
    skyLight: uniform(new Color()),
    skySideLight: uniform(new Color()),
    skyAntiLight: uniform(new Color()),
    groundLight: uniform(new Color()),
    airSea: uniform(0),
    airHaze: uniform(new Vector3()),
    airHazeSpectrum: uniform(new Vector3(1, 1, 1)),
    airClean: uniform(new Vector4(optics.cleanAir[0], optics.cleanAir[1], optics.cleanAir[2], optics.cleanAirHeight)),
    airShare: uniform(1),
    airEnd: uniform(new Vector2(viewDistance * AirEnd, viewDistance)),
    airVeil: uniform(new Vector4()),
    airEye: uniform(new Vector4()),
    celestialX: uniform(new Vector3(1, 0, 0)),
    celestialY: uniform(new Vector3(0, 1, 0)),
    celestialZ: uniform(new Vector3(0, 0, 1)),
    eyeAltitude: uniform(0),
    atmosphereScale: uniform(1),
    skyBrightness: uniform(0),
    solarEclipse: uniform(0),
    moonState: uniform(new Vector3(0.5, 0, 0.0045)),
    skyTime: uniform(0),
    plain: uniform(0),
    flashOrigin: uniform(new Vector4(0, 0, 0, 1)),
    flashDir: uniform(new Vector4(0, 0, -1, 0)),
    flashCone: uniform(new Vector4(0.99, 0.95, 1, 0)),
  };
  nodes.airEye.setGroup(renderGroup).onRenderUpdate(({ camera }) => {
    if (camera) eyeAir(camera.matrixWorld.elements[13] - nodes.airSea.value, nodes.airHaze.value.y, nodes.airClean.value.w, nodes.airEye.value);
  });

  let exposure = Exposure;
  let sunStare = 0;
  let plain = false;
  let veil = 0;
  let veilDepth = 0;
  let altitude = 0;
  const air: HazeAir = { ...StillAir, spectrum: [...StillAir.spectrum], albedo: [...StillAir.albedo] };
  let weathered = false;
  let celestial: CelestialFrame | undefined;
  let transient: TransientSkyLight | undefined;
  const next = new Vector3();
  const drawn = () => (plain ? StillAir : air);

  function breathe() {
    const shown = drawn();
    nodes.airHaze.value.set(shown.haze / shown.thickness, shown.top, shown.veil);
    nodes.airHazeSpectrum.value.set(...shown.spectrum);
  }

  // Atmospheric extinction factor along elevation `elevY` sharing radiance.ts's exact dual-scale model (DREV-048).
  function transmit(elevY: number): [number, number, number] {
    const shown = drawn();
    const hazeTotal = (shown.haze / Math.max(shown.thickness, 1)) * shown.top + shown.veil;
    return skyTransmittanceCpu(elevY, altitude, sphereRadius, optics.cleanAir, optics.cleanAirHeight, hazeTotal, shown.spectrum);
  }

  // Converts a night celestial body's physical irradiance ratio (relative to noon Sun) into scotopic-adapted
  // scene linear light gated by actual eye dark adaptation (`adapt`), so the Moon never steals shadows during
  // Golden Hour while still lighting night terrain, clouds, and rain curtains under one continuous physical rule.
  function nightBodyRadiance(magnitude: number, elevY: number, tint: [number, number, number], adapt: number, out: Color) {
    const dip = Math.min(0, sphericalHorizonSin(altitude, sphereRadius));
    const cutoff = dip + 0.015;
    if (elevY <= cutoff) return out.setRGB(0, 0, 0);
    const ratio = irradianceRatioFromMag(magnitude);
    const solarLinear = ratio * SunStrength;
    const scotopic = Math.pow(ratio, 0.34) * 11.5 * adapt;
    const strength = Math.max(solarLinear, scotopic) * Math.min(1, (elevY - cutoff) / 0.06);
    const tr = transmit(elevY);
    return out.setRGB(tint[0] * tr[0] * strength, tint[1] * tr[1] * strength, tint[2] * tr[2] * strength);
  }

  const candidateColor = new Color();

  function relight() {
    nodes.plain.value = Number(plain);
    nodes.airShare.value = plain ? PlainAir : 1;
    nodes.airVeil.value.set(0, 0, 0, 0);
    exposure = Exposure;
    if (plain) {
      nodes.skyLight.value.setScalar(0.62);
      nodes.skySideLight.value.setScalar(0.62);
      nodes.skyAntiLight.value.setScalar(0.56);
      nodes.groundLight.value.set("#6f6f6f").multiplyScalar(0.62);
      nodes.sunLight.value.setScalar(3.3);
      nodes.moonLight.value.setScalar(0);
      nodes.refLuminance.value = 0.8;
      nodes.sunDirection.value.copy(ReliefSun);
      nodes.skyBrightness.value = 1;
      return;
    }

    const sunHeight = Math.max(light.skySun.value.y, 0);
    // Energy-conserving cloud-deck scattering: diffuse scatter scales with the actual fraction blocked out of
    // the direct beam (1 - sunThrough(veilDepth)), so thin cirrus never exceeds 100% solar energy while thick
    // overcast stays naturally bright and diffuse.
    const cloudBlock = 1 - sunThrough(veilDepth);
    const directPass = 1 - veil * cloudBlock;
    const overcastShare = veil * veil;
    const through = sunHeight * 0.95 * cloudBlock / (1 + 0.08 * veilDepth) * overcastShare;
    const sky = nodes.skyLight.value.copy(light.skyAmbient.value).multiplyScalar(1 - 0.65 * veil);
    sky.r += light.sunLight.value.r * through;
    sky.g += light.sunLight.value.g * through;
    sky.b += light.sunLight.value.b * through;
    // Preserve a legible dark-adapted scotopic floor even under moonless overcast (never crush terrain to sRGB 0.01).
    const minFloor = 1 - 0.28 * veil;
    sky.r = Math.max(sky.r, NightIrradianceFloor[0] * minFloor);
    sky.g = Math.max(sky.g, NightIrradianceFloor[1] * minFloor);
    sky.b = Math.max(sky.b, NightIrradianceFloor[2] * minFloor);

    nodes.skySideLight.value.copy(light.skySide.value).multiplyScalar(1 - 0.6 * veil);
    nodes.skySideLight.value.r = Math.max(nodes.skySideLight.value.r + light.sunLight.value.r * through * 0.9, NightIrradianceFloor[0] * 0.85 * minFloor);
    nodes.skySideLight.value.g = Math.max(nodes.skySideLight.value.g + light.sunLight.value.g * through * 0.9, NightIrradianceFloor[1] * 0.85 * minFloor);
    nodes.skySideLight.value.b = Math.max(nodes.skySideLight.value.b + light.sunLight.value.b * through * 0.9, NightIrradianceFloor[2] * 0.85 * minFloor);

    nodes.skyAntiLight.value.copy(light.skyAnti.value).multiplyScalar(1 - 0.6 * veil);
    nodes.skyAntiLight.value.r = Math.max(nodes.skyAntiLight.value.r + light.sunLight.value.r * through * 0.85, NightIrradianceFloor[0] * 0.78 * minFloor);
    nodes.skyAntiLight.value.g = Math.max(nodes.skyAntiLight.value.g + light.sunLight.value.g * through * 0.85, NightIrradianceFloor[1] * 0.78 * minFloor);
    nodes.skyAntiLight.value.b = Math.max(nodes.skyAntiLight.value.b + light.sunLight.value.b * through * 0.85, NightIrradianceFloor[2] * 0.78 * minFloor);

    // 1. Sun as primary directional light.
    const rising = Math.max(0, Math.min(1, (light.skySun.value.y - Setting[0]) / (Setting[1] - Setting[0])));
    const sunFade = rising * rising * (3 - 2 * rising);
    nodes.sunLight.value.copy(light.sunLight.value).multiplyScalar(sunFade);
    nodes.sunDirection.value.copy(light.skySun.value.y > Setting[0] ? light.skySun.value : next.set(0, 1, 0));
    let bestLum = luminance(nodes.sunLight.value) * Math.max(light.skySun.value.y, 0);
    let secondLum = 0;

    // Eye dark adaptation stays 0 while the Sun is visibly above the setting horizon (>= +0.7°), then ramps
    // smoothly to 1 through civil twilight (-3.4°), so a high Full Moon NEVER steals Golden-Hour shadows!
    const darkAdapt = smoothstep(0.012, -0.06, light.skySun.value.y);

    // 2. Unified sky-light rule: evaluate Moon, brightest Venus, and any active fireball.
    //    Whichever sky body delivers the most irradiance above the horizon lights the ground and casts shadows!
    let moonSkyWash = 0;
    nodes.moonLight.value.setRGB(0, 0, 0);
    const horizonCutoff = Math.min(0, sphericalHorizonSin(altitude, sphereRadius)) + 0.015;
    if (celestial && nodes.skyMoon.value.y > horizonCutoff) {
      const illum = Math.max(1e-4, celestial.moonIllumination);
      const eclipseDim = Math.max(4e-4, 1 - 0.9994 * celestial.lunarEclipseUmbra - 0.35 * Math.min(1, celestial.lunarEclipsePenumbra));
      const moonMag = -12.74 - 2.5 * Math.log10(Math.pow(illum, 1.35) * eclipseDim);
      const umbra = celestial.lunarEclipseUmbra;
      const moonTint: [number, number, number] = [
        0.78 + 0.22 * umbra,
        0.84 * (1 - 0.72 * umbra),
        0.96 * (1 - 0.88 * umbra),
      ];
      nightBodyRadiance(moonMag, nodes.skyMoon.value.y, moonTint, darkAdapt, candidateColor);
      nodes.moonLight.value.copy(candidateColor);
      const moonHeight = Math.max(nodes.skyMoon.value.y - Math.min(0, sphericalHorizonSin(altitude, sphereRadius)), 0);
      const moonThrough = moonHeight * 1.4 * cloudBlock / (1 + 0.08 * veilDepth) * overcastShare;
      const moonBounce = (0.20 * (1 - 0.45 * veil) + moonThrough * 0.65) * darkAdapt;
      const hazeBl = Math.exp(-Math.max(0, altitude) / 1800);
      const hazeFactor = 1 + 2.2 * (air.haze + air.veil) * hazeBl;
      moonSkyWash = Math.pow(illum, 1.35) * Math.max(0, 1 - 0.96 * umbra) * Math.pow(moonHeight, 0.68)
        * 0.13 * hazeFactor * darkAdapt * (1 - 0.5 * veil);
      sky.r += candidateColor.r * moonBounce;
      sky.g += candidateColor.g * moonBounce * 1.05;
      sky.b += candidateColor.b * moonBounce * 1.18;
      nodes.skySideLight.value.r += candidateColor.r * moonBounce * 0.90;
      nodes.skySideLight.value.g += candidateColor.g * moonBounce * 0.94;
      nodes.skySideLight.value.b += candidateColor.b * moonBounce * 1.05;
      nodes.skyAntiLight.value.r += candidateColor.r * moonBounce * 0.72;
      nodes.skyAntiLight.value.g += candidateColor.g * moonBounce * 0.76;
      nodes.skyAntiLight.value.b += candidateColor.b * moonBounce * 0.86;
      const rawCandLum = luminance(candidateColor) * moonHeight;
      const moonGate = smoothstep(0.0008, 0.004, rawCandLum);
      const candLum = rawCandLum * moonGate;
      if (candLum > bestLum && candLum > 0.0008) {
        secondLum = Math.max(secondLum, bestLum);
        bestLum = candLum;
        nodes.sunLight.value.copy(candidateColor).multiplyScalar(moonGate);
        nodes.sunDirection.value.copy(nodes.skyMoon.value);
      } else if (candLum > 0.0008) {
        secondLum = Math.max(secondLum, candLum);
      }
    }

    // Venus at greatest brilliance (mag ~ -4.6) casts faint shadows at a dark moonless site.
    if (celestial && bestLum < 0.015 && darkAdapt > 0.2) {
      const venus = celestial.planets[1];
      if (venus && venus.dir[1] > 0.04 && venus.magnitude < -3.8) {
        nightBodyRadiance(venus.magnitude, venus.dir[1], bvToLinearRgb(venus.bv), darkAdapt, candidateColor);
        const rawCandLum = luminance(candidateColor) * venus.dir[1];
        const vGate = smoothstep(0.0005, 0.0025, rawCandLum);
        const candLum = rawCandLum * vGate;
        if (candLum > bestLum && candLum > 0.0005) {
          secondLum = Math.max(secondLum, bestLum);
          bestLum = candLum;
          nodes.sunLight.value.copy(candidateColor).multiplyScalar(vGate);
          nodes.sunDirection.value.set(...venus.dir);
        } else if (candLum > 0.0005) {
          secondLum = Math.max(secondLum, candLum);
        }
      }
    }

    // Active bright fireball / superbolide (e.g. mag -10 lights land like near-full Moon and sweeps shadows!).
    if (transient && transient.dir[1] > 0.03) {
      nightBodyRadiance(transient.magnitude, transient.dir[1], transient.color, Math.max(darkAdapt, 0.25), candidateColor);
      const candLum = luminance(candidateColor) * transient.dir[1];
      if (candLum > bestLum && candLum > 0.003) {
        secondLum = Math.max(secondLum, bestLum);
        bestLum = candLum;
        nodes.sunLight.value.copy(candidateColor);
        nodes.sunDirection.value.set(...transient.dir);
      } else if (candLum > 0.002) {
        secondLum = Math.max(secondLum, candLum);
        sky.r += candidateColor.r * 0.18;
        sky.g += candidateColor.g * 0.18;
        sky.b += candidateColor.b * 0.18;
      }
    }

    // Smoothly dissolve directional light across any celestial handover (Sun <-> Moon <-> Venus <-> fireball)
    // so terrain shadows, Snell's window & underwater shafts cross-fade cleanly instead of popping in 1 frame.
    if (bestLum > 1e-6 && secondLum > 0) {
      const margin = Math.max(0, Math.min(1, (bestLum - secondLum) / (bestLum * 0.55)));
      const handover = margin * margin * (3 - 2 * margin);
      nodes.sunLight.value.multiplyScalar(handover);
    }

    // Active overhead geomagnetic aurora adds a gentle physical hemisphere glow onto snow & dark terrain,
    // attenuated physically by overhead cloud cover & optical depth so thick overcast blocks it,
    // and gently raises skyBrightness so a bright auroral storm softly dims faint stars & the Milky Way behind it.
    let auroraSkyWash = 0;
    const au = celestial?.aurora;
    if (au && au.localIntensity > 0.06 && light.skySun.value.y < 0.02) {
      const cloudPass = Math.max(0.02, 1 - veil * (1 - Math.exp(-veilDepth * 0.30)));
      const auScale = Math.min(0.42, au.localIntensity * 0.11) * cloudPass;
      auroraSkyWash = auScale * 0.16;
      const o2 = au.oxygenShare;
      const n2 = au.nitrogenShare;
      const ar = (0.14 * o2 + 0.28 * n2) * auScale;
      const ag = (0.92 * o2 + 0.36 * n2) * auScale;
      const ab = (0.40 * o2 + 0.92 * n2) * auScale;
      sky.r += ar; sky.g += ag; sky.b += ab;
      nodes.skySideLight.value.r += ar * 0.75; nodes.skySideLight.value.g += ag * 0.75; nodes.skySideLight.value.b += ab * 0.75;
      nodes.skyAntiLight.value.r += ar * 0.75; nodes.skyAntiLight.value.g += ag * 0.75; nodes.skyAntiLight.value.b += ab * 0.75;
    }

    nodes.skyBrightness.value = light.skyLuminance + moonSkyWash + auroraSkyWash;
    nodes.airVeil.value.set(sky.r / Math.PI, sky.g / Math.PI, sky.b / Math.PI, veil);

    const activeDirY = Math.max(nodes.sunDirection.value.y, 0);
    const fallen = luminance(sky) + luminance(nodes.sunLight.value) * activeDirY * directPass;
    nodes.refLuminance.value = Math.max(fallen / Math.PI, 0.004);
    const ground = nodes.groundLight.value.set(GroundTint);
    ground.multiplyScalar((fallen * GroundBounce) / Math.max(luminance(ground), 1e-5));
    const baseExposure = Math.min(Math.max(Exposure * (ExposedLight / Math.max(fallen, 0.015)) ** Adaptation, ExposureRange[0]), ExposureRange[1]);
    // Physiological iris constriction when staring directly into an unoccluded bright Sun (clamps cleanly, never pitch black).
    exposure = baseExposure * (1 - 0.62 * sunStare);
  }

  rawSunVec.copy(ReliefSun);
  rawSun[0] = ReliefSun.x; rawSun[1] = ReliefSun.y; rawSun[2] = ReliefSun.z;
  setSkyLight(light, rawSun, altitude, drawn(), optics, 0);
  breathe();
  relight();

  function refractMoon() {
    const m = nodes.skyMoon.value.copy(rawMoonVec);
    const trueElev = Math.asin(Math.max(-1, Math.min(1, m.y)));
    const refr = bennettRefractionRad(trueElev, Math.max(0, altitude));
    if (refr > 1e-6) {
      const appElev = Math.min(Math.PI * 0.5 - 1e-5, trueElev + refr);
      const horiz = Math.hypot(m.x, m.z);
      if (horiz > 1e-6) {
        const s = Math.cos(appElev) / horiz;
        m.set(m.x * s, Math.sin(appElev), m.z * s);
      }
    }
  }

  return {
    nodes,
    get exposure() { return exposure; },
    turn(direction: Point, ground: number | null) {
      const moved = ground !== null && Math.abs(ground - altitude) > AltitudeStep;
      const eclipsing = celestial ? celestial.solarEclipseCoverage : 0;
      if (!moved && Math.abs(eclipsing - nodes.solarEclipse.value) < 1e-3 && rawSunVec.distanceToSquared(next.set(...direction)) < 1e-9) return;
      rawSunVec.set(...direction).normalize();
      rawSun[0] = rawSunVec.x; rawSun[1] = rawSunVec.y; rawSun[2] = rawSunVec.z;
      if (ground !== null) altitude = ground;
      refractMoon();
      nodes.solarEclipse.value = eclipsing;
      setSkyLight(light, rawSun, altitude, drawn(), optics, eclipsing);
      relight();
    },
    turnMoon(direction: Point | undefined) {
      if (!direction) return;
      rawMoonVec.set(...direction).normalize();
      refractMoon();
    },
    turnCelestial(nextCelestial: CelestialFrame | undefined, eyeAlt: number, timeSeconds: number, fireball?: TransientSkyLight, stare = 0) {
      nodes.skyTime.value = timeSeconds;
      nodes.eyeAltitude.value = Math.max(0, eyeAlt);
      nodes.atmosphereScale.value = Math.exp(-Math.max(0, eyeAlt) / optics.cleanAirHeight);
      const nextStare = Math.max(0, Math.min(1, stare));
      const stareChanged = Math.abs(nextStare - sunStare) > 0.001;
      sunStare = nextStare;
      const fireballChanged = Boolean(fireball) !== Boolean(transient)
        || (fireball && transient && Math.abs(fireball.magnitude - transient.magnitude) > 0.15);
      transient = fireball;
      let eclipseChanged = false;
      if (nextCelestial) {
        celestial = nextCelestial;
        nodes.celestialX.value.set(...nextCelestial.j2000X);
        nodes.celestialY.value.set(...nextCelestial.j2000Y);
        nodes.celestialZ.value.set(...nextCelestial.j2000Z);
        nodes.moonState.value.set(nextCelestial.moonIllumination, nextCelestial.lunarEclipseUmbra, nextCelestial.moonAngularRadius);
        if (Math.abs(nextCelestial.solarEclipseCoverage - nodes.solarEclipse.value) > 1e-3) {
          eclipseChanged = true;
          nodes.solarEclipse.value = nextCelestial.solarEclipseCoverage;
          setSkyLight(light, rawSun, altitude, drawn(), optics, nextCelestial.solarEclipseCoverage);
        }
      }
      if (!plain && (fireballChanged || eclipseChanged || stareChanged || light.skySun.value.y < 0.06)) relight();
    },
    haze(seen: HazeAir | undefined, dt: number) {
      if (!seen || !finite(seen) || !(seen.thickness > 0)) return;
      weathered = true;
      let change = Math.abs(seen.haze - air.haze) + Math.abs(seen.veil - air.veil) + Math.abs(seen.top - air.top) / 1000;
      for (let colour = 0; colour < 3; colour++) {
        change += Math.abs(seen.spectrum[colour] - air.spectrum[colour]) + Math.abs(seen.albedo[colour] - air.albedo[colour]);
      }
      if (change < 0.0005 && seen.thickness === air.thickness) return;
      const ease = 1 - Math.exp(-2 * dt);
      air.haze += (seen.haze - air.haze) * ease;
      air.veil += (seen.veil - air.veil) * ease;
      air.top += (seen.top - air.top) * ease;
      for (let colour = 0; colour < 3; colour++) {
        air.spectrum[colour] += (seen.spectrum[colour] - air.spectrum[colour]) * ease;
        air.albedo[colour] += (seen.albedo[colour] - air.albedo[colour]) * ease;
      }
      air.thickness = seen.thickness;
      breathe();
      setSkyLight(light, rawSun, altitude, drawn(), optics, nodes.solarEclipse.value);
      relight();
    },
    shade(value: boolean) {
      plain = value;
      setSkyLight(light, rawSun, altitude, drawn(), optics, nodes.solarEclipse.value);
      breathe();
      relight();
    },
    cover(share: number, depth: number, dt: number) {
      if (!Number.isFinite(share + depth) || Math.abs(share - veil) + Math.abs(depth - veilDepth) < 0.002) return;
      const ease = 1 - Math.exp(-2 * dt);
      veil += (share - veil) * ease;
      veilDepth += (depth - veilDepth) * ease;
      if (!plain) relight();
    },
    get air(): SeenAir | null { return weathered ? { haze: air, optics } : null; },
    rebase(sea: number) { nodes.airSea.value = sea; },
  };
}

export type Daylight = ReturnType<typeof createDaylight>;
