#include "crustal-tectonics/fn/UpdateMorphologyMemory.hpp"

#include "chronology/constant/JulianTime.hpp"
#include "crustal-tectonics/constant/CrustalTectonicsConstants.hpp"
#include "vector/fn/Vector3DoubleOperations.hpp"

#include <algorithm>
#include <cmath>

namespace derivean::simulation::crustalTectonics {

void updateVolcanicColumnMorphology(ColumnMorphologyState& columnMemory, const core::Vector3Double& columnDirectionUnit,
                                    double surfaceAreaSquareMeters, double ambientSurfaceTemperatureKelvin,
                                    double surfaceFluidMobilityFactor, double eruptedVolumeCubicMeters,
                                    double eruptedMagmaTemperatureKelvin, double durationSeconds,
                                    double remainingCoolingDurationSeconds) noexcept {
    if (surfaceFluidMobilityFactor >= 0.5) {
        columnMemory.cumulativeVolcanicVolumeCubicMeters = 0.0;
        columnMemory.cumulativeVolcanicDepositMeters = 0.0;
        columnMemory.volcanicVentDirectionUnit = {};
        columnMemory.volcanicVentTemperatureKelvin = 0.0;
        return;
    }

    const double coolingTimescaleSeconds = defaultVolcanicVentCoolingTimescaleYears * chronology::secondsPerJulianYear;

    if (eruptedVolumeCubicMeters > 0.0 && std::isfinite(eruptedVolumeCubicMeters)) {
        const double stepDepositMeters =
            surfaceAreaSquareMeters > 0.0 ? (eruptedVolumeCubicMeters / surfaceAreaSquareMeters) : 0.0;
        columnMemory.cumulativeVolcanicVolumeCubicMeters += eruptedVolumeCubicMeters;
        if (surfaceAreaSquareMeters > 0.0) {
            columnMemory.cumulativeVolcanicDepositMeters =
                columnMemory.cumulativeVolcanicVolumeCubicMeters / surfaceAreaSquareMeters;
        }
        if (columnMemory.cumulativeVolcanicDepositMeters > defaultMinimumThermalVentDepositMeters &&
            core::computeVectorLength(columnMemory.volcanicVentDirectionUnit) < 0.5) {
            columnMemory.volcanicVentDirectionUnit = core::normalizeVector(columnDirectionUnit);
        }
        // Smooth thermal heating onset scales continuously with erupted deposit thickness so negligible
        // fluxes cannot trigger a discontinuous jump to incandescent vent temperatures.
        const double heatingWeight =
            stepDepositMeters > 0.0 ? (stepDepositMeters / (stepDepositMeters + defaultMinimumThermalVentDepositMeters))
                                    : 0.0;
        const double targetTemperature =
            ambientSurfaceTemperatureKelvin +
            heatingWeight * std::max(0.0, eruptedMagmaTemperatureKelvin - ambientSurfaceTemperatureKelvin);
        columnMemory.volcanicVentTemperatureKelvin =
            std::max(columnMemory.volcanicVentTemperatureKelvin, targetTemperature);
        if (remainingCoolingDurationSeconds > 0.0 && std::isfinite(remainingCoolingDurationSeconds)) {
            const double postEruptionDecay = std::exp(-remainingCoolingDurationSeconds / coolingTimescaleSeconds);
            columnMemory.volcanicVentTemperatureKelvin =
                ambientSurfaceTemperatureKelvin +
                (columnMemory.volcanicVentTemperatureKelvin - ambientSurfaceTemperatureKelvin) * postEruptionDecay;
        }
        return;
    }

    if (columnMemory.cumulativeVolcanicVolumeCubicMeters > 0.0 && durationSeconds > 0.0 &&
        std::isfinite(durationSeconds)) {
        const double coolingDecay = std::exp(-durationSeconds / coolingTimescaleSeconds);
        columnMemory.volcanicVentTemperatureKelvin =
            ambientSurfaceTemperatureKelvin +
            (columnMemory.volcanicVentTemperatureKelvin - ambientSurfaceTemperatureKelvin) * coolingDecay;
    }
}

} // namespace derivean::simulation::crustalTectonics
