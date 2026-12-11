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
    std::span<const double> crustEnthalpyDeltaJoules;
    std::span<const double> basaltRadiogenicDeltaKilograms;
    std::span<const double> continentalRadiogenicDeltaKilograms;
    std::span<const double> sedimentRadiogenicDeltaKilograms;
    std::span<const double> upperMantleMassDeltaKilograms;
    std::span<const double> upperMantleEnthalpyDeltaJoules;
    std::span<const double> upperMantleRadiogenicDeltaKilograms;
    std::span<const double> upperSpecificEnthalpyJoulesPerKilogram;
    std::span<const double> upperSpecificRadiogenicRatio;
    std::span<double> remainingUpperRadiogenicBudgetKilograms;
    std::span<double> slabCoolingDeltaJoules;
};

} // namespace derivean::simulation::crustEvolution
