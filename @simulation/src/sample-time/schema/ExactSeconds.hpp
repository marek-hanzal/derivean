#pragma once
#include <boost/multiprecision/cpp_int.hpp>

namespace derivean::simulation::time {
// S02 endpoints can delimit a width with a 256-bit denominator even before scaling by the
// sample. Keep the full rational and evaluate expressions eagerly so a result owns its operands'
// value across calls and task boundaries. See Boost.Multiprecision in docs/credits.md.
using ExactSeconds =
    boost::multiprecision::number<boost::multiprecision::cpp_rational_backend, boost::multiprecision::et_off>;
} // namespace derivean::simulation::time
