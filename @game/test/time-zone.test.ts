import assert from "node:assert/strict";
import test from "node:test";
import type { Frame } from "../contract/GameBridge";
import { readZonedClock } from "../src/calendar/fn/readClock";
import {
  civilFromDays,
  daysFromCivil,
  formatDate,
  formatZone,
  timeZoneOffset,
  zoneTransitionText,
  zonedClockAt,
} from "../src/calendar/fn/timeZone";

const deg = (d: number) => (d * Math.PI) / 180;
const J2000 = 2451545.0;
const DeltaT = 69.2;

// Builds a minimal Frame with ECEF sun at `sunLonDeg` and player at `playerLonDeg` on the equator.
function frameAt(sunLonDeg: number, playerLonDeg: number, dayOfYear = 175): Frame {
  const sLon = deg(sunLonDeg);
  const pLon = deg(playerLonDeg);
  const up: [number, number, number] = [Math.cos(pLon), Math.sin(pLon), 0];
  const east: [number, number, number] = [-Math.sin(pLon), Math.cos(pLon), 0];
  const south: [number, number, number] = [0, 0, -1];
  const sunEcef: [number, number, number] = [Math.cos(sLon), Math.sin(sLon), 0];
  const dot = (a: readonly number[], b: readonly number[]) => a[0] * b[0] + a[1] * b[1] + a[2] * b[2];
  return {
    sun: [dot(sunEcef, east), dot(sunEcef, up), dot(sunEcef, south)],
    calendar: { era: 4.6e9, seconds: 0, dayOfYear, hour: 0 },
    sphere: {
      radius: 6371000,
      ecefEye: [up[0] * 6371000, up[1] * 6371000, 0],
      east,
      up,
      south,
    },
  } as unknown as Frame;
}

// Builds a Frame with authoritative C++ J2000 calendar telemetry at an exact UT date/time.
function j2000FrameAt(
  year: number,
  month: number,
  day: number,
  utcHour: number,
  playerLonDeg = 0,
  equationOfTime = 0,
  solarDay = 86400,
): Frame {
  const daysSinceJ2000 = daysFromCivil(year, month, day) - daysFromCivil(2000, 1, 1);
  // J2000 is 2000-01-01 12:00:00 TT; UT = TT - DeltaT.
  const seconds = (daysSinceJ2000 + (utcHour - 12) / 24) * 86400 + DeltaT;
  // Offset the apparent Sun by Equation of Time so we verify mean solar UTC is NOT overridden by apparent Sun!
  const apparentUtcHour = utcHour + equationOfTime / 3600;
  const sunLonDeg = (12 - apparentUtcHour) * 15;
  const base = frameAt(sunLonDeg, playerLonDeg, 0);
  base.calendar = {
    era: 4.6e9,
    seconds,
    dayOfYear: 0,
    hour: utcHour,
    epoch: J2000,
    utcHour,
    equationOfTime,
    solarDay,
  };
  return base;
}

test("planetary 15-degree time zones map longitudes to UTC-12..UTC+12 with UTC on 0° prime meridian", () => {
  assert.equal(timeZoneOffset(deg(0)), 0);
  assert.equal(formatZone(timeZoneOffset(deg(0))), "UTC");
  assert.equal(timeZoneOffset(deg(7.4)), 0);
  assert.equal(timeZoneOffset(deg(7.6)), 1);
  assert.equal(timeZoneOffset(deg(-7.6)), -1);
  assert.equal(timeZoneOffset(deg(94.36)), 6);
  assert.equal(timeZoneOffset(deg(-74)), -5);
  assert.equal(timeZoneOffset(deg(179)), 12);
  assert.equal(timeZoneOffset(deg(-179)), -12);
});

test("proleptic Gregorian calendar honours 4/100/400 leap years with zero multi-century drift", () => {
  // 2000: divisible by 400 -> leap year (29 Feb exists, 366 days).
  const feb28_2000 = daysFromCivil(2000, 2, 28);
  assert.equal(formatDate(civilFromDays(feb28_2000 + 1)), "29 Feb 2000");
  assert.equal(civilFromDays(feb28_2000 + 1).isLeap, true);
  assert.equal(formatDate(civilFromDays(feb28_2000 + 2)), "01 Mar 2000");
  assert.equal(daysFromCivil(2001, 1, 1) - daysFromCivil(2000, 1, 1), 366);

  // 2001: common year (365 days).
  const feb28_2001 = daysFromCivil(2001, 2, 28);
  assert.equal(formatDate(civilFromDays(feb28_2001 + 1)), "01 Mar 2001");
  assert.equal(civilFromDays(feb28_2001 + 1).isLeap, false);
  assert.equal(daysFromCivil(2002, 1, 1) - daysFromCivil(2001, 1, 1), 365);

  // 2024: divisible by 4 -> leap year.
  assert.equal(formatDate(civilFromDays(daysFromCivil(2024, 2, 28) + 1)), "29 Feb 2024");

  // 2100: divisible by 100 but NOT 400 -> common year!
  const feb28_2100 = daysFromCivil(2100, 2, 28);
  assert.equal(formatDate(civilFromDays(feb28_2100 + 1)), "01 Mar 2100");
  assert.equal(civilFromDays(feb28_2100 + 1).isLeap, false);

  // 2400: divisible by 400 -> leap year!
  const feb28_2400 = daysFromCivil(2400, 2, 28);
  assert.equal(formatDate(civilFromDays(feb28_2400 + 1)), "29 Feb 2400");
  assert.equal(civilFromDays(feb28_2400 + 1).isLeap, true);

  // Exact 400-year Gregorian cycle = 146,097 days (365.2425 d/yr vs 365.24219 d tropical year).
  assert.equal(daysFromCivil(2400, 1, 1) - daysFromCivil(2000, 1, 1), 146097);
});

test("J2000 epoch maps astronomical seconds to physical solstice/equinox dates and preserves Equation of Time", () => {
  // J2000 + 172 d = 21 Jun 2000 (Northern Summer Solstice); +3 d spinup = 24 Jun 2000.
  const solstice = j2000FrameAt(2000, 6, 21, 12.0, 15.0, -90);
  const zSol = zonedClockAt(solstice);
  assert.equal(zSol.localDateText, "21 Jun 2000");
  assert.equal(zSol.utcText, "12:00");
  assert.equal(zSol.localText, "13:00");
  assert.equal(zSol.zone, "UTC+1");

  // Equation of Time (+16.4 min in early Nov): mean solar UTC must stay 12:00 even though apparent Sun is 4.1° west!
  const nov3 = j2000FrameAt(2024, 11, 3, 12.0, 0.0, 16.4 * 60);
  const zNov = zonedClockAt(nov3);
  assert.equal(zNov.utcDateText, "03 Nov 2024");
  assert.equal(zNov.utcText, "12:00");
  assert.equal(readZonedClock(nov3), "03 Nov 2024 · 12:00 UTC");

  // Leap-day midnight rollover across time zone: 28 Feb 2000 23:30 UTC at UTC+2 is already 29 Feb 2000 01:30!
  const leapRoll = j2000FrameAt(2000, 2, 28, 23.5, 30.0);
  assert.equal(zonedClockAt(leapRoll).localDateText, "29 Feb 2000");
  assert.equal(zonedClockAt(leapRoll).localText, "01:30");

  // New Year rollover across time zone: 31 Dec 2000 23:30 UTC at UTC+2 is 01 Jan 2001 01:30!
  const newYear = j2000FrameAt(2000, 12, 31, 23.5, 30.0);
  assert.equal(zonedClockAt(newYear).localDateText, "01 Jan 2001");
  assert.equal(readZonedClock(newYear), "01 Jan 2001 · 01:30 UTC+2 · 23:30 UTC");
  assert.equal(readZonedClock(newYear, true), "01 Jan 2001 · 01:30 UTC+2");

  // Atomic midnight rollover across float64 ULP boundaries (no 24-hour date/time mismatch!).
  const ulpBelowTwo = j2000FrameAt(2000, 6, 24, 2.0 - 1e-15, -30.0); // UTC-2 at 00:00:00
  const zUlp = zonedClockAt(ulpBelowTwo);
  assert.equal(zUlp.localText, "00:00");
  assert.equal(zUlp.localDateText, "24 Jun 2000");

  const epsBeforeMidnight = j2000FrameAt(2000, 6, 24, 23.99999999, 0.0);
  const zEps = zonedClockAt(epsBeforeMidnight);
  assert.equal(zEps.utcText, "00:00");
  assert.equal(zEps.utcDateText, "25 Jun 2000");
  assert.equal(zEps.localDateText, "25 Jun 2000");

  // Deep-time era (5 Gyr, ~26.5h planetary solarDay): orbital Gregorian date advances monotonically without
  // ever jumping backwards when planetary spin wraps midnight in non-zero time zones.
  const deepSolarDay = 95400;
  let prevDay = -Infinity;
  for (let h = 0; h < 72; h++) {
    const f = j2000FrameAt(2000, 6, 24, (h * 24 / (deepSolarDay / 3600)) % 24, 90.0, 0, deepSolarDay);
    f.calendar.seconds = (daysFromCivil(2000, 6, 24) - daysFromCivil(2000, 1, 1)) * 86400 + h * 3600 + DeltaT;
    const zDeep = zonedClockAt(f);
    const curDay = daysFromCivil(zDeep.localDate.year, zDeep.localDate.month, zDeep.localDate.day);
    assert.ok(curDay >= prevDay, `deep-time local date jumped backwards at h=${h}: ${curDay} < ${prevDay}`);
    prevDay = curDay;
  }
});

test("zonedClockAt derives solar UTC on 0° meridian, shifts local civil time & rolls calendar day across midnight and Date Line", () => {
  // Sun directly over 0° Prime Meridian => 12:00 UTC.
  const noonUtc = frameAt(0, 94.36, 175);
  const atPlayer = zonedClockAt(noonUtc);
  assert.equal(atPlayer.utcText, "12:00");
  assert.equal(atPlayer.zone, "UTC+6");
  assert.equal(atPlayer.localText, "18:00");
  assert.equal(atPlayer.localDay, 176);

  // Sun at 157.5°W => 22:30 UTC; at 30°E (UTC+2) local civil time rolls into the next day 00:30!
  const lateUtc = frameAt(-157.5, 30, 175);
  const rolled = zonedClockAt(lateUtc);
  assert.equal(rolled.utcText, "22:30");
  assert.equal(rolled.zone, "UTC+2");
  assert.equal(rolled.localText, "00:30");
  assert.equal(rolled.localDay, 177);

  // Sun at 90°E => 06:00 UTC: crossing the International Date Line (±180°) flips the date by 1 day.
  const morningUtc = frameAt(90, 179, 175);
  const westOfIdl = zonedClockAt(morningUtc, deg(179));
  const eastOfIdl = zonedClockAt(morningUtc, deg(-179));
  assert.equal(westOfIdl.zone, "UTC+12");
  assert.equal(westOfIdl.localText, "18:00");
  assert.equal(westOfIdl.localDay, 176);
  assert.equal(eastOfIdl.zone, "UTC-12");
  assert.equal(eastOfIdl.localText, "18:00");
  assert.equal(eastOfIdl.localDay, 175);
});

test("zoneTransitionText formats normal meridian crossings, teleports, and Date Line flips", () => {
  assert.equal(zoneTransitionText(6, 7), "Time Zone · UTC+6 → UTC+7 (+1h)");
  assert.equal(zoneTransitionText(6, 5), "Time Zone · UTC+6 → UTC+5 (-1h)");
  assert.equal(zoneTransitionText(0, -5), "Time Zone · UTC → UTC-5 (-5h)");
  assert.equal(zoneTransitionText(12, -12), "Date Line · UTC+12 → UTC-12 (-1 day)");
  assert.equal(zoneTransitionText(-12, 12), "Date Line · UTC-12 → UTC+12 (+1 day)");
});
