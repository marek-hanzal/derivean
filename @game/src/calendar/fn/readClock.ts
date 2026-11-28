import type { Frame } from "../../../contract/GameBridge";
import { zonedClockAt } from "./timeZone";

// "Day 173 · 10:30" for the calendar's day of the year and hour (fallback when no sphere pose is available).
export function readClock(calendar: Frame["calendar"]) {
  const minutes = Math.floor(calendar.hour * 60);
  const hour = String(Math.floor(minutes / 60) % 24).padStart(2, "0");
  return `Day ${Math.floor(calendar.dayOfYear) + 1} · ${hour}:${String(minutes % 60).padStart(2, "0")}`;
}

// Physical Gregorian calendar date + local civil time zone + UTC reference side-by-side:
//   full:    "24 Jun 2000 · 14:23 UTC+6 · 08:23 UTC" (or "24 Jun 2000 · 08:23 UTC" in UTC+0)
//   compact: "24 Jun 2000 · 14:23 UTC+6" (fits tight card headers cleanly)
export function readZonedClock(frame: Frame, compact = false) {
  const z = zonedClockAt(frame);
  if (compact) {
    return z.offset === 0 ? `${z.localDateText} · ${z.utcText} UTC` : `${z.localDateText} · ${z.localText} ${z.zone}`;
  }
  return z.offset === 0
    ? `${z.localDateText} · ${z.utcText} UTC`
    : `${z.localDateText} · ${z.localText} ${z.zone} · ${z.utcText} UTC`;
}

export function readRate(rate: number) {
  return rate === 0 ? "held" : `×${rate.toLocaleString("en-US")}`;
}
