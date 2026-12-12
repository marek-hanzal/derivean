#pragma once

namespace derivean::simulation::impact {

// Angular mean of P0, P1 and P2 or the corresponding radial coefficients.
struct HeatingMoments {
    double constant;
    double linear;
    double quadratic;
};

} // namespace derivean::simulation::impact
