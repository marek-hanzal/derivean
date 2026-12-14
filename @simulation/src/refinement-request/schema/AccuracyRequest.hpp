#pragma once
#include "interval/schema/Interval.hpp"
#include "refinement-request/schema/AccuracyEvidence.hpp"
#include "refinement-request/schema/AccuracyTolerance.hpp"
#include "refinement-request/schema/RefinementChange.hpp"
#include "refinement-request/schema/RefinementRegion.hpp"
#include <cstdint>
#include <string>

namespace derivean::simulation::refinement {
struct AccuracyRequest {
    std::string law;
    std::uint64_t area;
    interval::Interval interval;
    RefinementRegion region;
    AccuracyTolerance tolerance;
    AccuracyEvidence evidence;
    RefinementChange change;
    bool mandatory;
};
} // namespace derivean::simulation::refinement
