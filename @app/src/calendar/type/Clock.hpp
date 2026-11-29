#pragma once

#include "game/type/Frame.hpp"

#include <string>

namespace derivean::app {

struct FormattedClock {
    int year{2000};
    int month{1};
    int day{1};
    int hour{12};
    int minute{0};
    int utcOffsetHours{0};
    std::string display;    // e.g. "21 Jun 2026 · 14:32 UTC+1"
    std::string zoneLabel;  // e.g. "UTC+1"
};

// Formats authoritative `@engine` J2000 calendar & longitude into proleptic Gregorian local date/time (4/100/400 leap years).
FormattedClock formatWorldClock(const derivean::Frame& frame);
FormattedClock formatWorldClock(double seconds, double epochJulianDay, double solarDay, double longitude);

// Formats a playback speed multiplier cleanly ("PAUSED", "1x", "60x", "1.0h/s", etc.).
std::string formatTimeRate(double rate);

} // namespace derivean::app
