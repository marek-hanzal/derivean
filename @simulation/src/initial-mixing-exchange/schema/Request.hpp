#pragma once
#include <cstddef>

namespace derivean::simulation::initialMixing {
struct Request {
    std::size_t ironSource;
    std::size_t silicateSource;
    double kilograms;
};
} // namespace derivean::simulation::initialMixing
