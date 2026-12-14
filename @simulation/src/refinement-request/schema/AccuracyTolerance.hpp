#pragma once
#include <cstdint>
#include <string>

namespace derivean::simulation::refinement {
struct AccuracyTolerance {
    std::string observable;
    std::string unit;
    std::string budget;
    std::uint32_t classRank;
    double maximumAbsoluteError;
};
} // namespace derivean::simulation::refinement
