import type { Frame } from "../../../contract/GameBridge";

export interface CivilDate {
  year: number;
  month: number;      // 1..12
  day: number;        // 1..31
  dayOfYear: number;  // 1..366
  isLeap: boolean;
}

export interface ZonedClock {
  utcHour: number;
  utcDay: number;
  utcDate: CivilDate;
  utcDateText: string;
  offset: number;
  zone: string;
  localHour: number;
  localDay: number;
  localDate: CivilDate;
  localDateText: string;
  localShortDateText: string;
  localText: string;
  utcText: string;
  equationOfTimeSec: number;
}

const Months = ["Jan", "Feb", "Mar", "Apr", "May", "Jun", "Jul", "Aug", "Sep", "Oct", "Nov", "Dec"] as const;
const UnixEpochJd = 2440587.5;    // 1970-01-01 00:00:00 UT
const J2000UnixDays = 10957;      // 2000-01-01 00:00:00 UT (2451544.5 - 2440587.5)
const DeltaT = 69.2;              // s, TT − UT1 (matches @simulation/src/astronomy/constant/Sky.hpp)
const DaySeconds = 86400;
const DayMinutes = 1440;

const wrap24 = (h: number) => ((h % 24) + 24) % 24;

function formatMinutes(minutesOfDay: number): string {
  const m = ((minutesOfDay % DayMinutes) + DayMinutes) % DayMinutes;
  const hh = String(Math.floor(m / 60)).padStart(2, "0");
  const mm = String(m % 60).padStart(2, "0");
  return `${hh}:${mm}`;
}

// Exact proleptic Gregorian civil calendar (Howard Hinnant algorithm, exact 4/100/400 leap-year cycle,
// 365.2425 d mean year so calendar dates stay locked to the tropical seasons over millennia).
export function civilFromDays(daysSince1970: number): CivilDate {
  const z = Math.floor(daysSince1970) + 719468;
  const era = Math.floor(z / 146097);
  const doe = z - era * 146097;
  const yoe = Math.floor((doe - Math.floor(doe / 1460) + Math.floor(doe / 36524) - Math.floor(doe / 146096)) / 365);
  const y = yoe + era * 400;
  const doy = doe - (365 * yoe + Math.floor(yoe / 4) - Math.floor(yoe / 100));
  const mp = Math.floor((5 * doy + 2) / 153);
  const day = doy - Math.floor((153 * mp + 2) / 5) + 1;
  const month = mp < 10 ? mp + 3 : mp - 9;
  const year = y + (month <= 2 ? 1 : 0);
  const isLeap = (year % 4 === 0 && year % 100 !== 0) || year % 400 === 0;
  const dayOfYear = doy >= 306 ? doy - 305 : doy + (isLeap ? 61 : 60);
  return { year, month, day, dayOfYear, isLeap };
}

export function daysFromCivil(year: number, month: number, day: number): number {
  const y = year - (month <= 2 ? 1 : 0);
  const era = Math.floor(y / 400);
  const yoe = y - era * 400;
  const doy = Math.floor((153 * (month + (month > 2 ? -3 : 9)) + 2) / 5) + day - 1;
  const doe = yoe * 365 + Math.floor(yoe / 4) - Math.floor(yoe / 100) + doy;
  return era * 146097 + doe - 719468;
}

// Fixed-width "24 Jun 2000" (always 2-digit day + 3-letter month so tabular HUD pills never jitter).
export function formatDate(date: CivilDate): string {
  return `${String(date.day).padStart(2, "0")} ${Months[date.month - 1]} ${date.year}`;
}

export function formatShortDate(date: CivilDate): string {
  return `${String(date.day).padStart(2, "0")} ${Months[date.month - 1]}`;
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

// Uniform mean solar UTC hour [0, 24) at the 0° Prime Meridian from C++ ephemeris (preserving the ±16 min
// equation of time between mean clock time and apparent sundial noon). Falls back to live ECEF Sun longitude
// only for synthetic frames that omit `calendar.utcHour`.
export function utcHourOf(frame: Frame): number {
  if (typeof frame.calendar.utcHour === "number" && Number.isFinite(frame.calendar.utcHour)) {
    return wrap24(frame.calendar.utcHour);
  }
  const s = frame.sphere;
  if (!s) return wrap24(frame.calendar.hour);
  const [sx, sy, sz] = frame.sun;
  const sunX = s.east[0] * sx + s.up[0] * sy + s.south[0] * sz;
  const sunY = s.east[1] * sx + s.up[1] * sy + s.south[1] * sz;
  const sunLon = Math.atan2(sunY, sunX);
  return wrap24((-sunLon / (Math.PI * 2)) * 24 + 12);
}

// Length of the planet's mean solar day in SI seconds (historical rotation rate from S2, 86400 s today; DREV-031).
export function solarDaySecondsOf(frame: Frame): number {
  const ds = frame.calendar.solarDay;
  return typeof ds === "number" && Number.isFinite(ds) && ds >= 3600 ? ds : DaySeconds;
}

// Player's current ECEF longitude in radians [-π, π], or 0 when no sphere pose is present.
export function playerLongitudeRad(frame: Frame): number {
  const s = frame.sphere;
  if (!s) return 0;
  return Math.atan2(s.ecefEye[1], s.ecefEye[0]);
}

// Computes physical Gregorian civil date, local zone time, and UTC at any longitude (defaults to the player on S²).
// Quantizes once into integer minutes so midnight and Date Line date/time rollovers are strictly atomic across all
// floating-point ULP boundaries. In deep-time eras where planetary `solarDay != 86400 s`, the orbital Gregorian date
// advances monotonically with Earth-standard SI UT days (`utDays + offset / 24`) so it stays locked to the seasons
// and never steps backwards when planetary spin wraps.
export function zonedClockAt(frame: Frame, lonRad = playerLongitudeRad(frame)): ZonedClock {
  const utcHour = utcHourOf(frame);
  const offset = frame.sphere ? timeZoneOffset(lonRad) : 0;
  const { epoch, seconds, solarDay, utcHour: meanUtc } = frame.calendar;
  const hasEpoch = typeof epoch === "number" && Number.isFinite(epoch);
  const isPresentDay = Math.abs((solarDay ?? DaySeconds) - DaySeconds) < 1.0;

  // Quantize UTC hour into integer minutes [0, 1439] with explicit midnight carry.
  let utcMin = Math.floor(utcHour * 60 + 1e-6);
  let midnightCarry = 0;
  if (utcMin >= DayMinutes) {
    midnightCarry = 1;
    utcMin -= DayMinutes;
  }

  let utcDayIdx: number;
  let localDayIdx: number;
  let localMin: number;
  if (hasEpoch && !isPresentDay) {
    // Deep-time era (e.g. 2 Gyr or 5 Gyr): keep astronomical Gregorian date locked monotonically to orbital UT days.
    const utDays = (epoch! - UnixEpochJd) + (seconds - DeltaT) / DaySeconds;
    utcDayIdx = Math.floor(utDays);
    localDayIdx = Math.floor(utDays + offset / 24);
    localMin = (((utcMin + offset * 60) % DayMinutes) + DayMinutes) % DayMinutes;
  } else {
    if (hasEpoch) {
      const utDays = (epoch! - UnixEpochJd) + (seconds - DeltaT) / DaySeconds;
      utcDayIdx = typeof meanUtc === "number" && Number.isFinite(meanUtc)
        ? Math.round(utDays - utcHour / 24) + midnightCarry
        : Math.floor(utDays) + midnightCarry;
    } else {
      utcDayIdx = J2000UnixDays + Math.floor(frame.calendar.dayOfYear) + midnightCarry;
    }
    const localTotalMin = utcDayIdx * DayMinutes + utcMin + offset * 60;
    localDayIdx = Math.floor(localTotalMin / DayMinutes);
    localMin = ((localTotalMin % DayMinutes) + DayMinutes) % DayMinutes;
  }

  const localHour = wrap24(utcHour + offset);
  const utcDate = civilFromDays(utcDayIdx);
  const localDate = civilFromDays(localDayIdx);
  return {
    utcHour,
    utcDay: utcDate.dayOfYear,
    utcDate,
    utcDateText: formatDate(utcDate),
    offset,
    zone: formatZone(offset),
    localHour,
    localDay: localDate.dayOfYear,
    localDate,
    localDateText: formatDate(localDate),
    localShortDateText: formatShortDate(localDate),
    localText: formatMinutes(localMin),
    utcText: formatMinutes(utcMin),
    equationOfTimeSec: frame.calendar.equationOfTime ?? 0,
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
