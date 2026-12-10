#pragma once

namespace derivean::simulation::crustEvolution {

struct CrustEdgeTransportPlan {
    double firstToSecondArea = 0.0;
    double secondToFirstArea = 0.0;
    double newBasaltFirstArea = 0.0;
    double newBasaltSecondArea = 0.0;
    double subductFirstArea = 0.0;
    double subductSecondArea = 0.0;
};

} // namespace derivean::simulation::crustEvolution
