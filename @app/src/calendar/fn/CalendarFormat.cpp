#include "calendar/type/Clock.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdio>

namespace derivean::app {
namespace {

constexpr std::array<const char*, 12> kMonths = {
    "Jan", "Feb", "Mar", "Apr", "May", "Jun",
    "Jul", "Aug", "Sep", "Oct", "Nov", "Dec"
};

// Howard Hinnant's exact proleptic Gregorian civil_from_days (days since 1970-01-01, 4/100/400 leap rules, zero drift).
void civilFromDays(int64_t z, int& y, int& m, int& d) {
    z += 719468;
    const int64_t era = (z >= 0 ? z : z - 146096) / 146097;
    const uint64_t doe = uint64_t(z - era * 146097);
    const uint64_t yoe = (doe - doe / 1460 + doe / 36524 - doe / 146096) / 365;
    const int64_t y0 = int64_t(yoe) + era * 400;
    const uint64_t doy = doe - (365 * yoe + yoe / 4 - yoe / 100);
    const uint64_t mp = (5 * doy + 2) / 153;
    d = int(doy - (153 * mp + 2) / 5 + 1);
    m = int(mp < 10 ? mp + 3 : mp - 9);
    y = int(y0 + (m <= 2 ? 1 : 0));
}

} // namespace

FormattedClock formatWorldClock(const derivean::Frame& frame) {
    return formatWorldClock(frame.calendar.seconds, frame.calendarEpoch, frame.solarDay, frame.sphere.longitude);
}

FormattedClock formatWorldClock(double seconds, double epochJulianDay, double solarDaySeconds, double longitude) {
    FormattedClock out{};
    constexpr double kRadToDeg = 180.0 / 3.14159265358979323846;
    const double lonDeg = longitude * kRadToDeg;
    out.utcOffsetHours = std::clamp(int(std::lround(lonDeg / 15.0)), -12, 12);

    // Authoritative J2000 days elapsed using planet mean solar day length (fallback to 86400 s; DREV-031).
    const double solarDay = (std::isfinite(solarDaySeconds) && solarDaySeconds >= 3600.0) ? solarDaySeconds : 86400.0;
    const double utcDaysSinceEpoch = seconds / solarDay;
    const double unixDaysUtc = (epochJulianDay - 2440587.5) + utcDaysSinceEpoch;
    const double localUnixDays = unixDaysUtc + double(out.utcOffsetHours) / 24.0;

    const int64_t wholeDay = int64_t(std::floor(localUnixDays));
    double dayFrac = localUnixDays - double(wholeDay);
    if (dayFrac < 0.0) dayFrac += 1.0;

    const int totalMinutes = int(std::floor(dayFrac * 1440.0 + 1e-6)) % 1440;
    out.hour = totalMinutes / 60;
    out.minute = totalMinutes % 60;
    civilFromDays(wholeDay, out.year, out.month, out.day);

    char zbuf[16];
    if (out.utcOffsetHours == 0) {
        std::snprintf(zbuf, sizeof(zbuf), "UTC");
    } else {
        std::snprintf(zbuf, sizeof(zbuf), "UTC%+d", out.utcOffsetHours);
    }
    out.zoneLabel = zbuf;

    char dbuf[64];
    const char* mon = kMonths[std::clamp(out.month - 1, 0, 11)];
    std::snprintf(dbuf, sizeof(dbuf), "%02d %s %d · %02d:%02d %s",
                  out.day, mon, out.year, out.hour, out.minute, zbuf);
    out.display = dbuf;
    return out;
}

std::string formatTimeRate(double rate) {
    if (rate <= 0.001) return "PAUSED";
    char buf[32];
    if (rate < 1000.0) {
        std::snprintf(buf, sizeof(buf), "%.0fx", rate);
    } else if (rate < 86400.0) {
        std::snprintf(buf, sizeof(buf), "%.1fh/s", rate / 3600.0);
    } else {
        std::snprintf(buf, sizeof(buf), "%.1fd/s", rate / 86400.0);
    }
    return buf;
}

} // namespace derivean::app
