#pragma once

namespace derivean::simulation::gravity::slender {
// Distance from the opposite edge point to the other line at both limits of its length fraction.
struct ProjectedEndpoint {
    double reachMeters;
    double centerMeters;
    double lowerMeters;
    double upperMeters;
};
} // namespace derivean::simulation::gravity::slender
