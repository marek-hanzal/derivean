import type { CloudField } from "../../../contract/GameBridge";

// Pure physical rainbow gating & rain-curtain distance solver (DREV-027; Met Office rainbow optics):
// Direct collimated sunlight MUST pierce the cloud deck behind the observer (+sunDir), and the
// depth gate starts at the actual nearest rain curtain so distant showers never paint foreground terrain.

export interface RainbowQuery {
  fxShown: boolean;
  outdoors: boolean;
  sunDir: readonly [number, number, number];
  solarEclipse: number;
  rainNow: number;
  recentRain: number;
  temperatureC: number;
  humidity: number;
  eyeX: number;
  eyeZ: number;
  eyeAlt: number;
  dustStorm: number;
  hurricaneWind: number;
  overhead: readonly [number, number];
  sunBehind: readonly [number, number];
  field?: CloudField;
}

export function directCloudTransmittance(overcast: readonly [number, number]): number {
  return Math.max(0, 1 - overcast[0] * (1 - Math.exp(-overcast[1] * 0.35)));
}

export function computeRainbowParams(q: RainbowQuery): readonly [number, number, number, number] {
  if (!q.fxShown || !q.outdoors) return [0, 0, 1, 22];
  const sunY = q.sunDir[1];
  const sunRise = Math.max(0, Math.min(1, (sunY - 0.01) / 0.07));
  const sunCap = Math.max(0, Math.min(1, (0.80 - sunY) / 0.24));
  if (sunRise <= 0.01 || sunCap <= 0.01) return [0, 0, 1, 22];

  let distantRainMmH = 0;
  let nearestDistantDistM = Infinity;
  if (q.field) {
    const horiz = Math.hypot(q.sunDir[0], q.sunDir[2]);
    if (horiz > 0.05) {
      const ax = -q.sunDir[0] / horiz;
      const az = -q.sunDir[2] / horiz;
      const span = q.field.cell * q.field.cells;
      for (const distM of [2000, 5500, 11000, 18000]) {
        const wx = q.eyeX + ax * distM;
        const wz = q.eyeZ + az * distM;
        const fx = (((wx - q.field.origin[0]) % span) + span) % span;
        const fz = (((wz - q.field.origin[1]) % span) + span) % span;
        const ix = Math.min(q.field.cells - 1, Math.floor(fx / q.field.cell));
        const iz = Math.min(q.field.cells - 1, Math.floor(fz / q.field.cell));
        const mmh = q.field.rain[iz * q.field.cells + ix] * 3600;
        if (mmh > 0.05 && distM < nearestDistantDistM) nearestDistantDistM = distM;
        if (mmh > distantRainMmH) distantRainMmH = mmh;
      }
    }
  }

  const localRain = Math.max(q.rainNow, q.recentRain);
  const effectiveRain = Math.max(localRain, distantRainMmH * 0.9);
  const warmLiquid = Math.max(0, Math.min(1, (q.temperatureC - 0.5) / 2.5));
  const tropospheric = Math.max(0, Math.min(1, (8500 - q.eyeAlt) / 2500));
  const rainCurtain = Math.min(
    1,
    Math.sqrt(effectiveRain / 3.8)
      + Math.max(0, q.humidity - 0.84) * 0.85 * Math.min(1, q.overhead[0] * 1.8) * (effectiveRain > 0.05 ? 1 : 0.35),
  );
  // Strictly require direct sunlight piercing behind the observer (no overhead-gap fallback; DREV-027).
  const sunPass = directCloudTransmittance(q.sunBehind);
  const sunDirect = Math.max(0, Math.min(1, (sunPass - 0.16) / 0.52));
  const strength = sunRise * sunCap * (1 - q.solarEclipse) * rainCurtain * sunDirect * warmLiquid * tropospheric * (1 - q.dustStorm);
  const supernumerary = Math.max(0, Math.min(1, (12 - effectiveRain) / 11.5)) * (0.45 + 0.55 * (1 - q.hurricaneWind));
  const rainStartDistM = localRain > 0.05 || (q.humidity > 0.86 && localRain > 0.01)
    ? 22
    : (Number.isFinite(nearestDistantDistM) ? nearestDistantDistM : 22);
  return [strength, supernumerary, 1, rainStartDistM];
}
