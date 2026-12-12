#pragma once

#include "world-flux/schema/FaceContinuation.hpp"
#include "world-flux/schema/FaceProposal.hpp"
#include <vector>

namespace derivean::world {

struct FaceSettlement {
    std::vector<FaceProposal> accepted;
    FaceContinuation continuation;
};

} // namespace derivean::world
