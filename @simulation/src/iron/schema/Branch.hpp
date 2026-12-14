#pragma once

namespace derivean::simulation::iron {
enum class Phase { bodyCenteredCubic, faceCenteredCubic, hexagonalClosePacked, liquid };

struct Branch {
    Phase phase;
    double referenceEnergyJoulesPerMole;
    double referenceVolumeCubicMetersPerMole;
    double referenceTemperatureKelvin;
    double referenceBulkModulusPascals;
    double bulkModulusPressureDerivative;
    double einsteinTemperatureKelvin;
    double gruneisenParameter;
    double gruneisenExponent;
    double electronicCoefficientPerKelvin;
    double electronicExponent;
};
} // namespace derivean::simulation::iron
