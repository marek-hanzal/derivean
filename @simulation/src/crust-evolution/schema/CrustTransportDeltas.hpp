#pragma once

#include <span>

namespace derivean::simulation::crustEvolution {

struct CrustTransportDeltas {
    std::span<const double> basaltDeltaKilograms;
    std::span<const double> continentalDeltaKilograms;
    std::span<const double> sedimentDeltaKilograms;
    std::span<const double> ageMassDeltaKilogramsSeconds;
    std::span<const double> plateThermalAgeAreaDeltaSquareMetersSeconds;
    std::span<const double> plateThermalAreaDeltaSquareMeters;
    std::span<const double> arcAddedKilograms;
    std::span<const double> orogenicContinentalDeltaKilograms;
};

} // namespace derivean::simulation::crustEvolution
