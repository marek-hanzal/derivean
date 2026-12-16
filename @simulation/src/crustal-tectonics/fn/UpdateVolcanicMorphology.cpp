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
    // Continuous C^1 viscous remelting relaxation above crystal-framework disaggregation (mobility > 0.25):
    // strictly zero decay for solid extinct edifices on rigid lithosphere, smooth ramp into liquid magma oceans
    // with zero discontinuous history wipe cliff at mobility == 0.5.
    const double remeltExcess = std::clamp((surfaceFluidMobilityFactor - 0.25) / 0.75, 0.0, 1.0);
    constexpr double moltenRemeltingTimescaleSeconds = 1.0e5 * chronology::secondsPerJulianYear;
    if (remeltExcess > 0.0 && durationSeconds > 0.0 && std::isfinite(durationSeconds)) {
        const double remeltDecay = std::exp(
            -std::min((durationSeconds * remeltExcess * remeltExcess) / moltenRemeltingTimescaleSeconds, 60.0));
        columnMemory.cumulativeVolcanicVolumeCubicMeters *= remeltDecay;
        columnMemory.cumulativeVolcanicDepositMeters *= remeltDecay;
        if (columnMemory.cumulativeVolcanicDepositMeters < 1.0e-3) {
            columnMemory.cumulativeVolcanicVolumeCubicMeters = 0.0;
            columnMemory.cumulativeVolcanicDepositMeters = 0.0;
            columnMemory.volcanicVentDirectionUnit = {};
            columnMemory.volcanicVentTemperatureKelvin = 0.0;
        } else if (columnMemory.volcanicVentTemperatureKelvin > 0.0) {
            columnMemory.volcanicVentTemperatureKelvin =
                ambientSurfaceTemperatureKelvin +
                (columnMemory.volcanicVentTemperatureKelvin - ambientSurfaceTemperatureKelvin) * remeltDecay;
        }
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
