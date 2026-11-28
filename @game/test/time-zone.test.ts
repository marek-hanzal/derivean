import assert from "node:assert/strict";
import test from "node:test";
import type { Frame } from "../contract/GameBridge";
import { formatZone, timeZoneOffset, zoneTransitionText, zonedClockAt } from "../src/calendar/fn/timeZone";

const deg = (d: number) => (d * Math.PI) / 180;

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
