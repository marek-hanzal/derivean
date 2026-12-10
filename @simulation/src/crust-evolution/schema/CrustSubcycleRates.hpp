#pragma once

namespace derivean::simulation::crustEvolution {

struct CrustSubcycleRates {
    double mantleToBasaltDeltaKilograms = 0.0;
    double basaltToMantleRecycledDeltaKilograms = 0.0;
    double mantleToContinentalDeltaKilograms = 0.0;
    double continentalToMantleRecycledDeltaKilograms = 0.0;
    double sedimentToMantleRecycledDeltaKilograms = 0.0;
};

} // namespace derivean::simulation::crustEvolution
