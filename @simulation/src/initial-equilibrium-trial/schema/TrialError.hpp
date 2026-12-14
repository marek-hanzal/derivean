#pragma once
#include <string>

namespace derivean::simulation::initialEquilibrium {
struct TrialError {
    std::string reason;
    bool canShorten{};
};
} // namespace derivean::simulation::initialEquilibrium
