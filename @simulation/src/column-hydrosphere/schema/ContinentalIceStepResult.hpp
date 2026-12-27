#pragma once

namespace derivean::simulation::columnHydrosphere {

struct ContinentalIceStepResult {
    double accumulatedIceMassKilograms = 0.0;
    double meltedIceMassKilograms = 0.0;
    double netWaterWithdrawnFromOceanKilograms = 0.0;
    double fusionLatentEnergyIntoCrustJoules = 0.0;
    double totalContinentalIceMassKilograms = 0.0;
    double maximumContinentalIceThicknessMeters = 0.0;
    bool anyIceMassChanged = false;
};

} // namespace derivean::simulation::columnHydrosphere
