#pragma once
#include <boost/multiprecision/cpp_int.hpp>

namespace derivean::simulation::interval {
// Exact dimensionless affine map from this frame to the sample root. The width can
// require twice as many bits as either reduced endpoint.
struct RootMapping {
    boost::multiprecision::cpp_rational begin;
    boost::multiprecision::cpp_rational width;
};
} // namespace derivean::simulation::interval
