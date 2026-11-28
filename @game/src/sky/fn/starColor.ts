// Astronomical colour, irradiance and refraction helpers (Ballesteros 2012, Bennett 1982).

// Converts Johnson B-V colour index to linear sRGB via Ballesteros (2012) effective temperature
// and an analytic Planckian locus fit (sRGB D65 white at B-V ~ 0.65 -> T ~ 5800 K).
export function bvToLinearRgb(bv: number): [number, number, number] {
  const c = Math.max(-0.4, Math.min(2.2, bv));
  const t = 4600 * (1 / (0.92 * c + 1.7) + 1 / (0.92 * c + 0.62));
  // Analytic Planckian chromaticity -> linear sRGB normalized to max channel = 1.
  let r: number;
  let g: number;
  let b: number;
  const k = t / 100;
  if (k <= 66) {
    r = 1;
    g = Math.max(0, Math.min(1, (99.4708025861 * Math.log(Math.max(1, k)) - 161.1195681661) / 255));
    b = k <= 19 ? 0 : Math.max(0, Math.min(1, (138.5177312231 * Math.log(Math.max(1, k - 10)) - 305.0447927307) / 255));
  } else {
    r = Math.max(0, Math.min(1, 329.698727446 * ((k - 60) ** -0.1332047592) / 255));
    g = Math.max(0, Math.min(1, 288.1221695283 * ((k - 60) ** -0.0755148492) / 255));
    b = 1;
  }
  // Convert perceptual sRGB curve to linear radiance and gently preserve colour saturation.
  const lin = (v: number) => (v <= 0.04045 ? v / 12.92 : ((v + 0.055) / 1.055) ** 2.4);
  const lr = lin(r), lg = lin(g), lb = lin(b);
  const peak = Math.max(lr, lg, lb, 1e-4);
  return [lr / peak, lg / peak, lb / peak];
}

// Unified sky-object rule: apparent visual magnitude m -> illuminance relative to noon Sun (m_sun = -26.74).
// E(m) / E_sun = 10^(-0.4 * (m - (-26.74))).
//   Sun (-26.74)        -> 1.0
//   Full Moon (-12.74)  -> 2.5e-6  (perceptually boosted at night via auto-exposure & scotopic floor)
//   Fireball (-10.0)    -> 2.0e-7  (lights the ground like a near-full Moon!)
//   Superbolide (-27.0) -> 1.27    (brighter than the Sun!)
//   Venus max (-4.6)    -> 1.4e-9  (casts faint shadows at a dark moonless site)
export const SunVisualMagnitude = -26.74;

export function irradianceRatioFromMag(magnitude: number): number {
  return 10 ** (-0.4 * (magnitude - SunVisualMagnitude));
}

// Kasten & Young (1989) unscaled optical airmass at true elevation `elevRad` (1 at zenith, ~30 at 0° horizon).
export function rawOpticalAirMass(elevRad: number): number {
  const sinAlt = Math.max(Math.sin(elevRad), 0.015);
  const deg = (Math.asin(Math.min(1, sinAlt)) * 180) / Math.PI;
  return Math.min(38, 1 / Math.max(sinAlt + 0.50572 * ((deg + 6.07995) ** -1.6364), 1e-3));
}

// Kasten & Young (1989) optical airmass at true elevation `elevRad`, damped cleanly to 0 in space (`altitudeM` > 60 km).
export function opticalAirMass(elevRad: number, altitudeM: number, scaleHeightM = 8500): number {
  const density = Math.exp(-Math.max(0, altitudeM) / scaleHeightM);
  if (density < 1e-5) return 0;
  const deg = Math.max(-1.0, (elevRad * 180) / Math.PI);
  const denom = Math.sin(Math.max(0, deg) * Math.PI / 180) + 0.50572 * ((deg + 6.07995) ** -1.6364);
  return Math.min(38, 1 / Math.max(denom, 1e-3)) * density;
}

// Exact spherical horizon depression sin(dip) = -sqrt(h * (2*R + h)) / (R + h) matching radiance.ts (DREV-048).
export function sphericalHorizonSin(altitudeM: number, sphereRadiusM: number): number {
  if (sphereRadiusM <= 0) return -0.02;
  const h = Math.max(0, altitudeM);
  return -Math.sqrt(h * (2 * sphereRadiusM + h)) / (sphereRadiusM + h);
}

// Shared visibility test for MoonMesh CPU culling and horizon parity at high altitudes (DREV-048).
export function isMoonVisibleAboveHorizon(elevY: number, altitudeM: number, sphereRadiusM: number, angularRadius = 0.0046): boolean {
  const sinDip = sphericalHorizonSin(altitudeM, sphereRadiusM);
  const angR = Math.max(0.0038, angularRadius);
  return elevY >= sinDip - angR - 0.015;
}

// CPU dual-scale atmospheric transmittance matching `skyTransmittance()` in radiance.ts 1:1 (single density scaling,
// 1.8 km boundary-layer haze scale height, Chappuis ozone, and high-altitude tangent limb extinction; DREV-048).
export function skyTransmittanceCpu(
  elevY: number,
  altitudeM: number,
  sphereRadiusM: number,
  cleanAir: readonly number[],
  cleanAirHeight: number,
  hazeTotal: number,
  hazeSpectrum: readonly number[],
): [number, number, number] {
  const h = Math.max(0, altitudeM);
  const mRaw = rawOpticalAirMass(Math.asin(Math.max(-1, Math.min(1, elevY))));
  const mRay = mRaw * Math.exp(-h / Math.max(cleanAirHeight, 1));
  const mHaze = mRaw * Math.exp(-h / 1800);
  const o3 = [0.022, 0.036, 0.002] as const;

  let limbFactor = 0;
  if (sphereRadiusM > 1000 && h > 1000 && elevY < 0) {
    const rEye = sphereRadiusM + h;
    const hMin = rEye * Math.sqrt(Math.max(0, 1 - elevY * elevY)) - sphereRadiusM;
    limbFactor = Math.exp(-Math.max(hMin, 0) / 8400) * 6.5;
  }

  const out: [number, number, number] = [1, 1, 1];
  for (let c = 0; c < 3; c++) {
    const tauR = cleanAir[c] * cleanAirHeight;
    const tauHaze = hazeTotal * hazeSpectrum[c];
    const totalTau = (tauR + o3[c]) * (mRay + limbFactor) + tauHaze * mHaze;
    out[c] = Math.exp(-totalTau);
  }
  return out;
}

// Bennett (1982) atmospheric refraction (rad) lifting celestial bodies near the horizon, ramped smoothly below -0.5°.
export function bennettRefractionRad(elevRad: number, altitudeM: number): number {
  const deg = (elevRad * 180) / Math.PI;
  if (deg <= -2.5 || deg > 89.5) return 0;
  const pressureScale = Math.exp(-Math.max(0, altitudeM) / 8500);
  if (pressureScale < 1e-4) return 0;
  const clampedDeg = Math.max(-0.5, deg);
  const ramp = deg >= -0.5 ? 1 : (deg + 2.5) / 2.0;
  const smooth = ramp * ramp * (3 - 2 * ramp);
  const arcmin = 1.0 / Math.tan(((clampedDeg + 7.31 / (clampedDeg + 4.4)) * Math.PI) / 180);
  return ((arcmin / 60) * Math.PI / 180) * pressureScale * smooth;
}
