#pragma once

namespace derivean::chronology {

// A session's clock. `era` is the geological date at which the session started (years since the
// hot initial body) and `seconds` is the calendar time that has passed since then. Second zero is
// midnight on day zero of a year, ten days after the northern winter solstice.
struct Calendar {
    double era{};
    double seconds{};
};

inline constexpr double DaySeconds = 86400.0;
inline constexpr double YearDays = 365.0;
inline constexpr double YearSeconds = YearDays * DaySeconds;

// Half the spring-tide range between high and low water when sun and moon pull together.
inline constexpr double SpringTide = 1.0;       // m

double yearFraction(const Calendar& calendar);   // [0, 1)
double dayOfYear(const Calendar& calendar);      // [0, 365), with the fraction of the running day
double hourOfDay(const Calendar& calendar);      // [0, 24)

} // namespace derivean::chronology
