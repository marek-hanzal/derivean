#pragma once
#include "refinement-request/schema/AccuracyRequest.hpp"
#include <string>

namespace derivean::engine::refinement {
struct RefinementDeferral {
    simulation::refinement::AccuracyRequest request;
    std::string reason;
};
} // namespace derivean::engine::refinement
