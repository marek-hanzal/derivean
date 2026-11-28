import { Color, Vector3 } from "three/webgpu";
import type { Point } from "../../../contract/GameBridge";
import { VeilHeight } from "../constant/air";
import { clearSky, hazeAbove } from "./clearSky";
import { bennettRefractionRad, opticalAirMass } from "./starColor";
import type { AirOptics } from "../type/AirOptics";
import type { HazeAir } from "../type/HazeAir";
import type { SkyLight } from "../type/SkyLight";

// The sun's irradiance scale outside the atmosphere (calibrated with AgXToneMapping & Exposure).
export const SunStrength = 2.85;
// Chappuis ozone vertical optical depth at sRGB (R, G, B) ~ (650, 550, 450 nm) for ~300 DU Earth column:
// absorbs orange/green strongly, producing authentic deep cobalt-blue twilight zenith & Belt of Venus.
export const OzoneOpticalDepth: readonly [number, number, number] = [0.022, 0.036, 0.002];

// Night airglow (OI 557.7 nm / OH Meinel bands) + integrated starlight & Milky Way sky dome radiance.
const NightAirglow: readonly [number, number, number] = [0.0028, 0.0044, 0.0082];
// Dark-adapted scotopic floor for hemisphere irradiance (E = pi * L_dome, plus Purkinje blue-silver sensitivity
// so terrain relief remains legible on clear moonless starry nights while the sky itself stays deep black).
export const NightIrradianceFloor: readonly [number, number, number] = [0.036, 0.048, 0.072];

const smooth = (a: number, b: number, x: number) => {
  const t = Math.max(0, Math.min(1, (x - a) / (b - a)));
  return t * t * (3 - 2 * t);
};

export function createSkyLight(): SkyLight {
  return {
    skySun: { value: new Vector3(0, 1, 0) },
    skyZenith: { value: new Color() },
    skyHorizon: { value: new Color() },
    skyGlow: { value: new Color() },
    sunDisc: { value: new Color() },
    sunLight: { value: new Color() },
    skyAmbient: { value: new Color() },
    skySide: { value: new Color() },
    skyAnti: { value: new Color() },
    skyLuminance: 0,
  };
}

// What the haze and the clean air's green take from light per metre along a level line at a height.
function levelLoss(air: HazeAir, altitude: number, optics: AirOptics) {
  const haze = (altitude < air.top ? air.haze / air.thickness : 0) + air.veil / VeilHeight * Math.exp(-Math.max(altitude, 0) / VeilHeight);
  return { haze, clean: optics.cleanAir[1] * Math.exp(-Math.max(altitude, 0) / optics.cleanAirHeight) };
}

// Share of what the air takes from light along a level line at a height that the haze takes.
export function hazeShare(air: HazeAir, altitude: number, optics: AirOptics) {
  const { haze, clean } = levelLoss(air, altitude, optics);
  return haze / (haze + clean);
}

// Metres along a level line at a height at which a dark target fades to 2 % contrast in the drawn air (Koschmieder).
export function levelView(air: HazeAir, altitude: number, optics: AirOptics) {
  const { haze, clean } = levelLoss(air, altitude, optics);
  return -Math.log(0.02) / (haze + clean);
}

// Evaluates physical single + multiple-scattering Rayleigh + Mie + Chappuis Ozone radiance along a sky direction
// (viewY = sin elevation) for a Sun at `sunY` (sin elevation) and cosine angle `cosTheta` between view and Sun.
function samplePhysicalSky(
  viewY: number,
  sunY: number,
  cosTheta: number,
  altitude: number,
  air: HazeAir,
  optics: AirOptics,
  eclipseFactor: number,
): [number, number, number] {
  const above = Math.max(0, altitude);
  const density = Math.exp(-above / optics.cleanAirHeight);
  if (density < 1e-4) return [0, 0, 0];

  const sunDeg = (Math.asin(Math.max(-1, Math.min(1, sunY))) * 180) / Math.PI;
  // Physical twilight decay: below 0° solar depression, upper-atmosphere scattering falls smoothly through civil,
  // nautical (-6°..-12°), and astronomical twilight (-12°..-18°).
  const twilight = sunDeg >= 0 ? 1 : Math.exp(sunDeg * 0.34);
  if (twilight < 1e-5) {
    return [NightAirglow[0] * density, NightAirglow[1] * density, NightAirglow[2] * density];
  }

  const sunMass = opticalAirMass(Math.max(-0.012, Math.asin(Math.max(-0.012, sunY))), Math.max(above, 200), optics.cleanAirHeight);
  const viewMass = opticalAirMass(Math.asin(Math.max(0.015, viewY)), above, optics.cleanAirHeight);
  const hazeCol = hazeAbove(air, altitude);

  // Rayleigh phase function (3/16pi)*(1 + cos^2) and moderated Henyey-Greenstein Mie phase (g = 0.72)
  // so horizon glow stays golden-amber without squaring into a clipped white spike in SkyLut.
  const pRay = 0.75 * (1 + cosTheta * cosTheta);
  const g = 0.72;
  const pMie = ((1 - g * g) / Math.pow(Math.max(0.04, 1 + g * g - 2 * g * cosTheta), 1.5)) * 0.22;
  // Low-sun golden -> crimson tangent scattering through stratospheric ozone + dust/haze near -3°..+6° elevation.
  const lowSun = Math.exp(-Math.max(0, sunDeg) / 9);
  const crimsonWindow = smooth(4.2, -0.6, sunDeg) * smooth(-6.5, -1.8, sunDeg);
  const aeroRedden = Math.min(1.6, 0.35 + hazeCol * 4.5 + air.veil * 6.0);
  const scale = SunStrength * 0.44 * twilight * eclipseFactor;

  const ozWindow = smooth(5.0, -0.5, sunDeg) * smooth(-16.0, -7.0, sunDeg);
  const ozGauss = Math.exp(-Math.pow((sunDeg + 3.8) / 4.2, 2)) * ozWindow * Math.exp(-hazeCol * 0.5) * (0.38 + 0.62 * viewY);
  // Stratospheric purple-crimson afterglow arch ("červánky") on the solar horizon when Sun is -4.5°..+1.5°.
  const cervankyArch = crimsonWindow * aeroRedden * Math.pow(Math.max(0, cosTheta), 2.2) * Math.exp(-Math.max(0, viewY) * 4.8) * density * eclipseFactor;

  const out: [number, number, number] = [0, 0, 0];
  for (let c = 0; c < 3; c++) {
    const tauR = optics.cleanAir[c] * optics.cleanAirHeight * density;
    // Fine continental/volcanic aerosols follow Angstrom lambda^-1.3, stripping green/blue faster at grazing angles.
    const angstrom = c === 0 ? 0.78 : c === 1 ? 1.05 : 1.48;
    const tauM = hazeCol * air.spectrum[c] * (1 + crimsonWindow * (angstrom - 1));
    const tauO3 = OzoneOpticalDepth[c] * density;

    // Sunlight surviving to the scattering altitude (Rayleigh + Angstrom Mie + double-pass tangent Chappuis ozone).
    const sunTrans = Math.exp(-(tauR + tauM * 0.95 + tauO3 * (1 + lowSun * 2.1 + crimsonWindow * 1.4)) * sunMass);
    // Scattering along view ray (1 - exp(-tau * m_v)) weighted by single-scattering albedo.
    const rayScatter = (1 - Math.exp(-tauR * viewMass)) * pRay;
    const mieScatter = (1 - Math.exp(-tauM * viewMass)) * pMie * air.albedo[c] * (1 + lowSun * 0.65);
    // Multiple-scattering isotropic fill (keeps deep blue zenith & bright horizon natural without harsh darkness).
    const multiScatter = (1 - Math.exp(-(tauR * 0.65 + tauM * 0.45) * viewMass)) * 0.28 * Math.exp(-tauO3 * sunMass * 0.8);
    // Smooth Chappuis ozone stratospheric blue twilight (C1 continuous, balanced G/B so snow stays twilight-blue, not magenta).
    const ozoneTwilight = ozGauss * (c === 2 ? 0.026 : c === 0 ? 0.006 : 0.012) * density * eclipseFactor;
    const cervankyGlow = cervankyArch * (c === 0 ? 0.24 : c === 1 ? 0.032 : 0.055);

    out[c] = (sunTrans * (rayScatter + mieScatter) + multiScatter * Math.max(0.08, sunTrans)) * scale + ozoneTwilight + cervankyGlow + NightAirglow[c] * density;
  }
  return out;
}

// Sets the physically-based sky radiance and directional ambient light for a Sun direction over `altitude` m,
// under the weather's haze `air` and S2 clean air `optics` (plus optional S2 solar eclipse disc coverage [0,1]).
export function setSkyLight(
  light: SkyLight,
  sun: Point,
  altitude: number,
  air: HazeAir,
  optics: AirOptics,
  solarEclipseCoverage = 0,
) {
  // Apply Bennett (1982) atmospheric refraction to apparent Sun elevation near the horizon.
  const raw = light.skySun.value.fromArray(sun).normalize();
  const trueElev = Math.asin(Math.max(-1, Math.min(1, raw.y)));
  const refr = bennettRefractionRad(trueElev, Math.max(0, altitude));
  if (refr > 1e-6) {
    const appElev = Math.min(Math.PI * 0.5 - 1e-5, trueElev + refr);
    const horiz = Math.hypot(raw.x, raw.z);
    if (horiz > 1e-6) {
      const s = Math.cos(appElev) / horiz;
      raw.set(raw.x * s, Math.sin(appElev), raw.z * s);
    }
  }

  // Totality dims direct sunlight to ~0 and leaves ~0.3% twilight sky glow (revealing bright stars & Venus!).
  const eclipseDirect = Math.max(0, 1 - solarEclipseCoverage);
  const eclipseSky = 0.004 + 0.996 * eclipseDirect;
  const sunY = raw.y;

  // Sample physical Rayleigh + Mie + Chappuis Ozone sky at key hemisphere directions.
  // Sample both solar-side (`horizonSunWide`) and anti-solar (`horizonAntiWide`) at the EXACT same elevation band
  // (viewY = 0.14, ~8° above horizon, +-50° azimuth) so optical airmass is identical and solar-side ambient is
  // strictly warmer/brighter than anti-solar across every solar elevation without narrow 5° Mie spikes!
  const sunHoriz = Math.sqrt(Math.max(0, 1 - sunY * sunY));
  const zenith = samplePhysicalSky(1.0, sunY, Math.max(0, sunY), altitude, air, optics, eclipseSky);
  const horizonSun = samplePhysicalSky(0.05, sunY, sunHoriz * 0.92, altitude, air, optics, eclipseSky);
  const horizonSunWide = samplePhysicalSky(0.14, sunY, sunHoriz * 0.62 + sunY * 0.14, altitude, air, optics, eclipseSky);
  const horizonSide = samplePhysicalSky(0.08, sunY, 0.0, altitude, air, optics, eclipseSky);
  const horizonAntiWide = samplePhysicalSky(0.14, sunY, -sunHoriz * 0.62 + sunY * 0.14, altitude, air, optics, eclipseSky);

  light.skyZenith.value.setRGB(...zenith);
  // Mean horizon blends side + solar/anti-solar for aerial perspective and clouds.
  light.skyHorizon.value.setRGB(
    horizonSide[0] * 0.68 + horizonSunWide[0] * 0.22 + horizonAntiWide[0] * 0.10,
    horizonSide[1] * 0.68 + horizonSunWide[1] * 0.22 + horizonAntiWide[1] * 0.10,
    horizonSide[2] * 0.68 + horizonSunWide[2] * 0.22 + horizonAntiWide[2] * 0.10,
  );
  // Excess warm forward-scattered glow on the Sun's side of the horizon (capped so SkyLut stays rich, never clipped white).
  light.skyGlow.value.setRGB(
    Math.min(1.8, Math.max(0, horizonSun[0] - horizonSide[0] * 0.7)),
    Math.min(1.4, Math.max(0, horizonSun[1] - horizonSide[1] * 0.7)),
    Math.min(1.1, Math.max(0, horizonSun[2] - horizonSide[2] * 0.7)),
  );

  const sky = clearSky(sunY, altitude, air, optics);
  // True tangent optical airmass right down to -0.9° with a smooth C1 gate (eliminates any instant brightness jump
  // at dawn/dusk when the solar disc crosses the horizon).
  const sunElevRad = Math.asin(Math.max(-1, Math.min(1, sunY)));
  const discGate = Math.max(0, Math.min(1, (sunY + 0.016) / 0.024));
  const discSmooth = discGate * discGate * (3 - 2 * discGate);
  const sunMass = opticalAirMass(Math.max(-0.012, sunElevRad), Math.max(0, altitude), optics.cleanAirHeight);
  const above = Math.max(0, altitude);
  const density = Math.exp(-above / optics.cleanAirHeight);
  const hazeCol = hazeAbove(air, altitude);
  const sunDegNow = (sunElevRad * 180) / Math.PI;
  // Double-pass tangent Chappuis ozone & Angstrom aerosol reddening when the solar disc peeks over the horizon (-0.8°..+3°).
  const horizonRed = smooth(3.5, -0.5, sunDegNow);
  const o3Tangent = 1 + horizonRed * 1.45;
  const discR = Math.exp(-(optics.cleanAir[0] * optics.cleanAirHeight * density + hazeCol * air.spectrum[0] * (1 - 0.18 * horizonRed) + OzoneOpticalDepth[0] * density * o3Tangent) * sunMass) * discSmooth;
  const discG = Math.exp(-(optics.cleanAir[1] * optics.cleanAirHeight * density + hazeCol * air.spectrum[1] * (1 + 0.12 * horizonRed) + OzoneOpticalDepth[1] * density * o3Tangent) * sunMass) * discSmooth;
  const discB = Math.exp(-(optics.cleanAir[2] * optics.cleanAirHeight * density + hazeCol * air.spectrum[2] * (1 + 0.45 * horizonRed) + OzoneOpticalDepth[2] * density * o3Tangent) * sunMass) * discSmooth;
  const sunR = Math.max(sky.direct[0] * discSmooth, discR) * SunStrength;
  const sunG = Math.max(sky.direct[1] * Math.exp(-OzoneOpticalDepth[1] * o3Tangent * sunMass) * discSmooth, discG) * SunStrength;
  const sunB = Math.max(sky.direct[2] * Math.exp(-OzoneOpticalDepth[2] * o3Tangent * sunMass) * discSmooth, discB) * SunStrength;
  light.sunDisc.value.setRGB(sunR, sunG, sunB);
  light.sunLight.value.setRGB(sunR * eclipseDirect, sunG * eclipseDirect, sunB * eclipseDirect);

  // Physical Lambertian hemisphere irradiance from the visible sky dome: E = pi * L_dome.
  // Smooth luminance-aware night floor avoids per-channel green clipping (magenta twilight snow),
  // and `skySide` uses broad solar-side hemisphere radiance capped at 1.45x `skyAmbient`.
  const domeR = zenith[0] * 0.55 + light.skyHorizon.value.r * 0.45;
  const domeG = zenith[1] * 0.55 + light.skyHorizon.value.g * 0.45;
  const domeB = zenith[2] * 0.55 + light.skyHorizon.value.b * 0.45;
  const rawR = Math.max(sky.diffuse[0] * SunStrength * eclipseSky, domeR * Math.PI * 0.85);
  const rawG = Math.max(sky.diffuse[1] * SunStrength * eclipseSky, domeG * Math.PI * 0.85);
  const rawB = Math.max(sky.diffuse[2] * SunStrength * eclipseSky, domeB * Math.PI * 0.85);
  const rawLum = 0.2126 * rawR + 0.7152 * rawG + 0.0722 * rawB;
  const floorFade = Math.exp(-rawLum / 0.08);
  const diffR = rawR + NightIrradianceFloor[0] * floorFade;
  const diffG = rawG + NightIrradianceFloor[1] * floorFade;
  const diffB = rawB + NightIrradianceFloor[2] * floorFade;
  light.skyAmbient.value.setRGB(diffR, diffG, diffB);
  light.skySide.value.setRGB(
    Math.min(diffR * 1.45, Math.max(horizonSunWide[0] * Math.PI * 0.78, diffR * 0.82)) + NightIrradianceFloor[0] * 0.1 * floorFade,
    Math.min(diffG * 1.45, Math.max(horizonSunWide[1] * Math.PI * 0.78, diffG * 0.82)) + NightIrradianceFloor[1] * 0.1 * floorFade,
    Math.min(diffB * 1.45, Math.max(horizonSunWide[2] * Math.PI * 0.78, diffB * 0.82)) + NightIrradianceFloor[2] * 0.1 * floorFade,
  );
  light.skyAnti.value.setRGB(
    Math.min(diffR * 1.15, Math.max(horizonAntiWide[0] * Math.PI * 0.72, diffR * 0.70)) + NightIrradianceFloor[0] * 0.08 * floorFade,
    Math.min(diffG * 1.15, Math.max(horizonAntiWide[1] * Math.PI * 0.72, diffG * 0.70)) + NightIrradianceFloor[1] * 0.08 * floorFade,
    Math.min(diffB * 1.15, Math.max(horizonAntiWide[2] * Math.PI * 0.72, diffB * 0.70)) + NightIrradianceFloor[2] * 0.08 * floorFade,
  );

  const lum = (c: Color) => 0.2126 * c.r + 0.7152 * c.g + 0.0722 * c.b;
  light.skyLuminance = lum(light.skyZenith.value) * 0.5 + lum(light.skyHorizon.value) * 0.5;
}
