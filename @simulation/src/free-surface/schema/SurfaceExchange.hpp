#pragma once

namespace derivean::simulation::planet {

// Simultaneous one-sided requests and local pressure bounds at one column.
struct SurfaceExchange {
    double excessHeadMeters{};
    double maximumRiseMeters{};
    double maximumFallMeters{};
    double incomingKilograms{};
    double outgoingKilograms{};
    double incomingFraction{1.};
    double outgoingFraction{1.};
};

} // namespace derivean::simulation::planet
