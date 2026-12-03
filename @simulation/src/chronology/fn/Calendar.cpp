#include "chronology/type/Calendar.hpp"

#include <cmath>

namespace derivean::chronology {
namespace {

double turns(double value) { return value - std::floor(value); }

} // namespace

double yearFraction(const Calendar& calendar) { return turns(calendar.seconds / YearSeconds); }

double dayOfYear(const Calendar& calendar) { return yearFraction(calendar) * YearDays; }

double hourOfDay(const Calendar& calendar) { return turns(calendar.seconds / DaySeconds) * 24.0; }

} // namespace derivean::chronology
