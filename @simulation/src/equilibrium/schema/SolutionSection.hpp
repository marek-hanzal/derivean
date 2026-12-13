#pragma once

namespace derivean::simulation::equilibrium::detail {

// Conditional optimum of the first two species at a fixed third fraction.
struct SolutionSection {
    double logOdds;
    double fraction;
    double remainder;
    double firstShare;
    double normalization;
    double meanInteraction;
    double gradient;
    double curvature;
};

} // namespace derivean::simulation::equilibrium::detail
