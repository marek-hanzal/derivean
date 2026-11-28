import type { GlobalStormMarker, GlobalWeatherMap, Point } from "../../../contract/GameBridge";
import { greatCircleKm, unitFromLatLon } from "./globeMath";

const Compass8 = ["N", "NE", "E", "SE", "S", "SW", "W", "NW"] as const;

export interface GlobalWeatherSample {
  cloudPct: number;
  precipMmH: number;
  presHpa: number;
  rhPct: number;
  tempC: number;
  speed: number;
  dir: (typeof Compass8)[number];
  system: "HURR" | "SUPER" | "STORM" | "CYCL" | "L" | "H" | "M";
}

// Samples the packed global weather atlas at (lat, lon) with:
// - authoritative storm kind from `gw.storms` (never mislabeling non-hurricane gales as HURR)
// - meteorological wind-from direction per NWS convention (atan2(-windE, -windN))
// - live atlas temperature decoded from `bot + 2` matching SpectralAir.cpp (DREV-043).
export function sampleGlobalWeather(
  gw: GlobalWeatherMap,
  lat: number,
  lon: number,
  radius = 6_371_000,
): GlobalWeatherSample | undefined {
  const w = gw.width;
  const h = gw.height >> 1;
  if (w < 1 || h < 1 || gw.data.length < w * gw.height * 4) return undefined;
  const u = (((lon + Math.PI) / (2 * Math.PI)) % 1 + 1) % 1;
  const v = Math.max(0, Math.min(0.9999, (Math.PI * 0.5 - lat) / Math.PI));
  const i = Math.min(w - 1, Math.floor(u * w));
  const j = Math.min(h - 1, Math.floor(v * h));
  const top = (j * w + i) * 4;
  const bot = ((j + h) * w + i) * 4;
  const cloudPct = Math.round((gw.data[top + 0] / 255) * 100);
  const precipNorm = gw.data[top + 1] / 255;
  const precipMmH = precipNorm * precipNorm * 24;
  const presHpa = Math.round(930 + (gw.data[top + 2] / 255) * 120);
  const rhPct = Math.round((gw.data[top + 3] / 255) * 100);
  const windE = ((gw.data[bot + 0] / 255) - 0.5) * 130;
  const windN = ((gw.data[bot + 1] / 255) - 0.5) * 130;
  const tempC = (gw.data[bot + 2] / 255) * 90 - 45;
  const speed = Math.hypot(windE, windN);
  // Meteorological wind direction (NWS): compass direction FROM which the wind blows.
  const bearing = ((Math.atan2(-windE, -windN) * 180) / Math.PI + 360) % 360;
  const dir = Compass8[Math.round(bearing / 45) % 8];

  let authSystem: GlobalWeatherSample["system"] | undefined;
  const storms = gw.storms ?? [];
  if (storms.length > 0) {
    const pos = unitFromLatLon(lat, lon);
    let bestKm = Infinity;
    for (const s of storms) {
      const km = greatCircleKm(pos, s.center, radius);
      if (km <= s.radiusOuterKm && km < bestKm) {
        bestKm = km;
        authSystem = s.kind === 1 ? "HURR" : s.kind === 3 ? "SUPER" : "STORM";
      }
    }
  }
  const system: GlobalWeatherSample["system"] = authSystem
    ?? ((speed >= 33 || (precipMmH >= 14 && speed >= 18)) ? "STORM"
      : presHpa <= 998 ? "CYCL"
      : presHpa <= 1005 ? "L"
      : presHpa >= 1020 ? "H"
      : "M");
  return { cloudPct, precipMmH, presHpa, rhPct, tempC, speed, dir, system };
}

// Summarizes live local weather phenomena & potential (storms, tornados, rainbows, dust, fog) at any point on the globe.
export function weatherOutlook(
  gw: GlobalWeatherMap,
  dir: Point,
  sunEcef: Point,
  radius: number,
  w: GlobalWeatherSample,
  liveTempC: number,
  isOcean: boolean,
): string {
  const storms = gw.storms ?? [];
  let nearest: GlobalStormMarker | undefined;
  let nearestDistKm = 1e9;
  for (const s of storms) {
    const km = greatCircleKm(dir, s.center, radius);
    if (km < s.radiusOuterKm * 1.1 && km < nearestDistKm) {
      nearestDistKm = km;
      nearest = s;
    }
  }
  if (nearest) {
    if (nearest.kind === 1) {
      if (nearestDistKm < nearest.radiusMaxKm * 0.34) return "Calm Hurricane Eye";
      if (nearestDistKm < nearest.radiusMaxKm * 1.8) return "Hurricane Eyewall · lightning";
      return "Hurricane outer bands";
    }
    if (nearest.kind === 3 && nearestDistKm < nearest.radiusOuterKm * 0.92) {
      return "Supercell · Tornado & lightning";
    }
  }
  const sunElev = dir[0] * sunEcef[0] + dir[1] * sunEcef[1] + dir[2] * sunEcef[2];
  const aridLand = !isOcean && liveTempC > 2 && w.rhPct < 48 && w.precipMmH < 0.3;
  if (aridLand && w.speed >= 4.2) return w.speed >= 7.5 ? "Dust / Sandstorm (Haboob)" : "Blowing desert dust";
  if (w.precipMmH >= 0.25 && liveTempC <= 0.5) return w.speed >= 10 ? "Blizzard / Snow squall" : "Snowfall";
  if (w.precipMmH >= 5.5 && liveTempC > 2) return "Thunderstorm · lightning";
  if (w.precipMmH >= 0.2 && sunElev > 0.02 && sunElev < 0.78 && w.cloudPct < 82) {
    return "Sun shower · Rainbow likely";
  }
  if (w.precipMmH >= 1.8) return "Steady rain";
  if (w.precipMmH >= 0.2) return "Light showers";
  if (!isOcean && w.rhPct >= 84 && w.speed < 5.5 && sunElev < 0.28) return "Valley fog / mist likely";
  if (w.presHpa <= 1004 && w.cloudPct >= 62) return "Front · rain building";
  if (w.speed >= 12) return "Strong gale winds";
  if (w.cloudPct >= 75) return "Overcast";
  if (w.cloudPct >= 30) return "Partly cloudy";
  return "Clear & calm";
}
