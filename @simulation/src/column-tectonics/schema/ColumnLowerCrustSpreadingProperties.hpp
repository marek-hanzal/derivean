#pragma once

namespace derivean::simulation::columnTectonics {

struct ColumnLowerCrustSpreadingProperties {
    double denudationExcessMeters = 0.0;
    double denudationDiffusivitySquareMetersPerSecond = 0.0;
    double lowerCrustExcessMeters = 0.0;
    double lowerCrustDiffusivitySquareMetersPerSecond = 0.0;
    double effectiveExcessOrogenMeters = 0.0;
    double totalDiffusivitySquareMetersPerSecond = 0.0;
};

} // namespace derivean::simulation::columnTectonics
