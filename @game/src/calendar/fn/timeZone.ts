import type { Frame } from "../../../contract/GameBridge";

export interface ZonedClock {
  utcHour: number;
  utcDay: number;
  offset: number;
  zone: string;
  localHour: number;
  localDay: number;
  localText: string;
  utcText: string;
}

const wrap24 = (h: number) => ((h % 24) + 24) % 24;

function formatHm(hour: number): string {
  const totalMinutes = Math.floor(wrap24(hour) * 60 + 1e-6);
  const hh = String(Math.floor(totalMinutes / 60) % 24).padStart(2, "0");
  const mm = String(totalMinutes % 60).padStart(2, "0");
  return `${hh}:${mm}`;
}

// Formats a standard planetary longitude time-zone offset (-12..+12) as "UTC", "UTC+2", or "UTC-5".
export function formatZone(offset: number): string {
  const clean = offset === 0 ? 0 : Math.trunc(offset);
  if (clean === 0) return "UTC";
  return clean > 0 ? `UTC+${clean}` : `UTC-${Math.abs(clean)}`;
}

// Standard 24-band planetary time zones (15° longitude each, UTC centered on the 0° Prime Meridian,
// International Date Line at ±180° where UTC+12 meets UTC-12).
export function timeZoneOffset(lonRad: number): number {
  const lonDeg = (lonRad * 180) / Math.PI;
  const clamped = Math.max(-180, Math.min(180, lonDeg));
  const raw = Math.round(clamped / 15);
  return raw === 0 ? 0 : Math.max(-12, Math.min(12, raw));
}

// Exact solar UTC hour [0, 24) at the 0° Prime Meridian derived from the live ECEF Sun longitude,
// so 12:00 UTC is always solar noon on the 0° meridian regardless of seed, epoch, or sidereal phase.
export function utcHourOf(frame: Frame): number {
  const s = frame.sphere;
  if (!s) return wrap24(frame.calendar.hour);
  const [sx, sy, sz] = frame.sun;
  const sunX = s.east[0] * sx + s.up[0] * sy + s.south[0] * sz;
  const sunY = s.east[1] * sx + s.up[1] * sy + s.south[1] * sz;
  const sunLon = Math.atan2(sunY, sunX);
  return wrap24((-sunLon / (Math.PI * 2)) * 24 + 12);
}

// Player's current ECEF longitude in radians [-π, π], or 0 when no sphere pose is present.
export function playerLongitudeRad(frame: Frame): number {
  const s = frame.sphere;
  if (!s) return 0;
  return Math.atan2(s.ecefEye[1], s.ecefEye[0]);
}

// Computes civil zone time and UTC at any longitude (defaults to the player's current position on S²).
export function zonedClockAt(frame: Frame, lonRad = playerLongitudeRad(frame)): ZonedClock {
  const utcHour = utcHourOf(frame);
  const utcDay0 = Math.floor(frame.calendar.dayOfYear);
  const offset = frame.sphere ? timeZoneOffset(lonRad) : 0;
  const shifted = utcHour + offset;
  const dayShift = Math.floor(shifted / 24);
  const localHour = wrap24(shifted);
  const utcDay = (((utcDay0 % 365) + 365) % 365) + 1;
  const localDay = ((((utcDay0 + dayShift) % 365) + 365) % 365) + 1;
  return {
    utcHour,
    utcDay,
    offset,
    zone: formatZone(offset),
    localHour,
    localDay,
    localText: formatHm(localHour),
    utcText: formatHm(utcHour),
  };
}

// Human-readable transition badge shown when crossing a time-zone meridian or teleporting across zones.
export function zoneTransitionText(fromOffset: number, toOffset: number): string {
  const from = formatZone(fromOffset);
  const to = formatZone(toOffset);
  const delta = toOffset - fromOffset;
  if (Math.abs(delta) === 24) {
    return delta > 0 ? `Date Line · ${from} → ${to} (+1 day)` : `Date Line · ${from} → ${to} (-1 day)`;
  }
  const sign = delta >= 0 ? "+" : "-";
  return `Time Zone · ${from} → ${to} (${sign}${Math.abs(delta)}h)`;
}
