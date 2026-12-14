#pragma once
#include <boost/multiprecision/cpp_int.hpp>

namespace derivean::simulation::initialMixing::detail {
using Integer = boost::multiprecision::cpp_int;

struct Claims {
    Integer requested;
    Integer prefix;
};
} // namespace derivean::simulation::initialMixing::detail
