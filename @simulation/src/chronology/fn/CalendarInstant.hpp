#pragma once

#include "astronomy/constant/Sky.hpp"
#include "astronomy/type/Instant.hpp"
#include "chronology/type/Calendar.hpp"

namespace derivean::sim {

// The Julian date (TT) of a session's second zero: midnight at the start of 1 January 2000, 9.7 days
// after the northern winter solstice of 22 December 1999, so the sky keeps the calendar's midnight
// (hourOfDay 0) and its ten days after the solstice. This is the date the world chooses in S2's
// contract (docs/handoff/astronomy.md, §6, S4), one epoch for every world until a world chooses its own.
inline constexpr double CalendarEpoch = J2000 - 0.5;

// The sky's instant of a session's clock: seconds since second zero at CalendarEpoch, the age the
// session's era. The calendar's year is 365 days and the sky's tropical year 365.2422, so the
// calendar's day of the year drifts against the seasons by 0.24 d a year; the sky's seasons are the
// ones this gives.
inline Instant calendarInstant(const Calendar& calendar) { return Instant{CalendarEpoch, calendar.seconds, calendar.era}; }

} // namespace derivean::sim
