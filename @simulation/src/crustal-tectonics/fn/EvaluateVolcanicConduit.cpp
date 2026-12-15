#include "crustal-tectonics/fn/EvaluateVolcanicConduit.hpp"

#include <algorithm>

namespace derivean::simulation::crustalTectonics {
namespace {

[[nodiscard]] double smoothRampUnit(double value) noexcept {
    const double clamped = std::clamp(value, 0.0, 1.0);
    return clamped * clamped * (3.0 - 2.0 * clamped);
}

} // namespace

double computeVolcanicConduitTransmittance(const TectonicColumnDiagnostics& columnDiagnostics,
                                           double radialUpwellingSpeedMetersPerSecond, double sourceTemperatureKelvin,
                                           double meanUpperMantleTemperatureKelvin,
                                           double standardDeviationTemperatureKelvin, double magmaOverpressurePascals,
                                           double cohesionPascals) noexcept {
    const double standardizedAnomaly =
        standardDeviationTemperatureKelvin > 10.0
            ? ((sourceTemperatureKelvin - meanUpperMantleTemperatureKelvin) / standardDeviationTemperatureKelvin)
            : 0.0;
    const double overpressureRatio = magmaOverpressurePascals / std::max(cohesionPascals, 1.0e5);
    double transmittance = 0.0;

    if (columnDiagnostics.faultRegime == FaultRegime::normal && radialUpwellingSpeedMetersPerSecond >= 0.0) {
        const double thermalWeight =
            standardDeviationTemperatureKelvin <= 10.0 ? 1.0 : smoothRampUnit((standardizedAnomaly - 0.25) / 0.75);
        const double pressureWeight = smoothRampUnit((overpressureRatio - 1.0) / 1.0);
        transmittance = std::max(transmittance, thermalWeight * pressureWeight);
    }
    if (radialUpwellingSpeedMetersPerSecond > 0.0 && standardDeviationTemperatureKelvin > 10.0) {
        // Smooth C^1 plume-conduit ramp across 1.5..2.5 sigma prevents O(dt) Heaviside shutoff sensitivity.
        const double thermalWeight = smoothRampUnit((standardizedAnomaly - 1.5) / 1.0);
        const double pressureWeight = smoothRampUnit((overpressureRatio - 1.5) / 1.5);
        transmittance = std::max(transmittance, 0.85 * thermalWeight * pressureWeight);
    }
    if (columnDiagnostics.faultRegime == FaultRegime::thrust && standardDeviationTemperatureKelvin > 10.0) {
        const double thermalWeight = smoothRampUnit((standardizedAnomaly - 1.25) / 1.0);
        const double pressureWeight = smoothRampUnit((overpressureRatio - 2.0) / 1.5);
        transmittance = std::max(transmittance, 0.55 * thermalWeight * pressureWeight);
    }
    return transmittance;
}

} // namespace derivean::simulation::crustalTectonics
