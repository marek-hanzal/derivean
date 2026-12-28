#pragma once

namespace derivean::simulation::columnStratigraphy {

// Global conserved outputs of one local layered thermal/burial decarbonation and pore-fluid dehydration pass.
struct StratigraphicDecarbonationResult {
    double decarbonatedCarbonDioxideMassKilograms = 0.0;
    double dehydratedWaterVaporMassKilograms = 0.0;
    double dehydratedLiquidSurfaceWaterMassKilograms = 0.0;
};

} // namespace derivean::simulation::columnStratigraphy
