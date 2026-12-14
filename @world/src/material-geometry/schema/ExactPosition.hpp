#pragma once
#include <array>
#include <boost/multiprecision/cpp_int.hpp>

namespace derivean::world {
using ExactPosition = std::array<boost::multiprecision::cpp_rational, 3>;
} // namespace derivean::world
