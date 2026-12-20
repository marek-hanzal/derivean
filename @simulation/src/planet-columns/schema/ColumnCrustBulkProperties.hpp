#pragma once

namespace derivean::simulation::planetColumns {

struct ColumnCrustBulkProperties {
    double totalMassKilograms = 0.0;
    double silicateMassKilograms = 0.0;
    double totalVolumeCubicMeters = 0.0;
    double totalThicknessMeters = 0.0;
    double bulkDensityKilogramsPerCubicMeter = 2950.0;
    double felsicMassFraction = 0.0;
    double ironMassFraction = 0.0;
    double felsicSilicateFraction = 0.0;
};

} // namespace derivean::simulation::planetColumns
