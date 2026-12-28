#include "planet-columns/fn/ColumnIsostasy.hpp"

#include "planet-columns/constant/PlanetColumnConstants.hpp"
#include "planet-columns/fn/ColumnGeotherm.hpp"
#include "thermodynamics/constant/CrustalMaterialEquationsOfState.hpp"

#include <algorithm>
#include <cmath>
#include <cstdint>

namespace derivean::simulation::planetColumns {

ContinentalBrittleSupport computeContinentalBrittleSupportForThickness(const PlanetColumns& columns,
                                                                       std::uint32_t columnIndex,
                                                                       double felsicThickness,
                                                                       double elapsedSeconds) noexcept {
    constexpr double quartzBrittleDuctileTransitionKelvin = 623.0;
    constexpr double frictionCoefficient = 0.60;
    constexpr double rockCohesionPascals = 20.0e6;
    constexpr double felsicDensity = referenceFelsicDensityKilogramsPerCubicMeter;

    const double surfaceTemperature = columns.surfaceTemperatureKelvin[columnIndex];
    if (!(felsicThickness > 1.0) || surfaceTemperature >= quartzBrittleDuctileTransitionKelvin) {
        return {};
    }

    const double continentalRadiogenicWattsPerCubicMeter =
        computeFelsicRadiogenicHeatProductionWattsPerCubicMeter(elapsedSeconds);
    const auto lithosphereGeometry = computeColumnLithosphereGeometry(columns, columnIndex);
    const double thermalLidMeters = std::max(lithosphereGeometry.thermalLithosphereThicknessMeters, 1000.0);
    const double crustalThermalResistance =
        columnIndex < columns.crustalThermalResistanceSquareMeterKelvinPerWatt.size()
            ? columns.crustalThermalResistanceSquareMeterKelvinPerWatt[columnIndex]
            : 0.0;
    const double basaltThickness = columns.basaltThicknessMeters[columnIndex];
    const double surfaceGeothermKelvinPerMeter = computeColumnSurfaceGeothermKelvinPerMeter(
        surfaceTemperature, columns.mantleTemperatureKelvin[columnIndex], felsicThickness, thermalLidMeters,
        elapsedSeconds, lithosphereGeometry.totalCrustThicknessMeters, crustalThermalResistance, basaltThickness);
    const double effectiveCrustConductivity = computeStratifiedCrustalConductivityWattsPerMeterKelvin(
        lithosphereGeometry.totalCrustThicknessMeters, crustalThermalResistance, basaltThickness, felsicThickness);
    const double quadraticCoefficient = continentalRadiogenicWattsPerCubicMeter / (2.0 * effectiveCrustConductivity);
    const double deltaTemperature = quartzBrittleDuctileTransitionKelvin - surfaceTemperature;

    double brittleThicknessMeters = felsicThickness;
    if (surfaceGeothermKelvinPerMeter > 1.0e-9) {
        const double discriminant = surfaceGeothermKelvinPerMeter * surfaceGeothermKelvinPerMeter -
                                    4.0 * quadraticCoefficient * deltaTemperature;
        if (discriminant > 0.0) {
            // Numerically stable Citardauq root of a*z^2 - g_0*z + deltaT = 0.
            brittleThicknessMeters =
                (2.0 * deltaTemperature) / (surfaceGeothermKelvinPerMeter + std::sqrt(discriminant));
        }
    }
    brittleThicknessMeters = std::clamp(brittleThicknessMeters, 0.0, felsicThickness);

    const double inverseHypotenuse = 1.0 / std::sqrt(1.0 + frictionCoefficient * frictionCoefficient);
    const double sineFriction = frictionCoefficient * inverseHypotenuse;
    const double cosineFriction = inverseHypotenuse;
    const double cohesionInterceptPascals = (2.0 * rockCohesionPascals * cosineFriction) / (1.0 + sineFriction);
    const double normalFaultFactor = (2.0 * sineFriction) / (1.0 + sineFriction);
    const double gravity = std::max(columns.parameters.surfaceGravityMetersPerSecondSquared, 0.0);
    const double supportForce =
        cohesionInterceptPascals * brittleThicknessMeters +
        0.5 * normalFaultFactor * felsicDensity * gravity * brittleThicknessMeters * brittleThicknessMeters;
    return ContinentalBrittleSupport{
        .brittleCrustThicknessMeters = brittleThicknessMeters,
        .integratedSupportForceNewtonsPerMeter = supportForce,
    };
}

ContinentalBrittleSupport computeContinentalBrittleSupport(const PlanetColumns& columns, std::uint32_t columnIndex,
                                                           double elapsedSeconds) noexcept {
    return computeContinentalBrittleSupportForThickness(columns, columnIndex,
                                                        columns.felsicThicknessMeters[columnIndex], elapsedSeconds);
}

double computeContinentalLithosphereSupportForThicknesses(const PlanetColumns& columns, std::uint32_t columnIndex,
                                                          double basaltThickness, double felsicThickness,
                                                          double elapsedSeconds) noexcept {
    constexpr double olivineBrittleDuctileTransitionKelvin = 973.0;
    constexpr double mantlePeierlsYieldLimitPascals = 300.0e6;
    constexpr double normalFaultStressFactor = 0.6794; // 2*sin(atan(0.6)) / (1 + sin(atan(0.6)))

    const double surfaceIronThickness = computeColumnSurfaceIronThicknessMeters(columns, columnIndex);
    const double silicateAndIronThickness = std::max(0.0, columns.basaltThicknessMeters[columnIndex]) +
                                            std::max(0.0, columns.felsicThicknessMeters[columnIndex]) +
                                            surfaceIronThickness;
    const double nonSilicateAndPoreThickness =
        columnIndex < columns.crustalTotalThicknessMeters.size()
            ? std::max(0.0, columns.crustalTotalThicknessMeters[columnIndex] - silicateAndIronThickness)
            : 0.0;
    const double totalCrustThicknessMeters = std::max(0.0, felsicThickness) + std::max(0.0, basaltThickness) +
                                             surfaceIronThickness + nonSilicateAndPoreThickness;
    const auto lithosphereGeometry =
        computeColumnLithosphereGeometryForCrustThickness(columns, columnIndex, totalCrustThicknessMeters);
    if (!(felsicThickness > 1.0) && !(lithosphereGeometry.effectiveSubMohoKeelThicknessMeters > 1.0)) {
        return 0.0;
    }
    const auto crustSupport =
        computeContinentalBrittleSupportForThickness(columns, columnIndex, felsicThickness, elapsedSeconds);
    double totalSupportForce = crustSupport.integratedSupportForceNewtonsPerMeter;

    const double surfaceTemperature = columns.surfaceTemperatureKelvin[columnIndex];
    const double mantleTemperature = columns.mantleTemperatureKelvin[columnIndex];
    const double thermalLidMeters = std::max(lithosphereGeometry.thermalLithosphereThicknessMeters, 1000.0);
    const double mohoDepthMeters = lithosphereGeometry.totalCrustThicknessMeters;
    const double crustalThermalResistance =
        columnIndex < columns.crustalThermalResistanceSquareMeterKelvinPerWatt.size()
            ? columns.crustalThermalResistanceSquareMeterKelvinPerWatt[columnIndex]
            : 0.0;
    const double mohoTemperatureKelvin =
        computeColumnMohoTemperatureKelvin(surfaceTemperature, mantleTemperature, felsicThickness, mohoDepthMeters,
                                           thermalLidMeters, elapsedSeconds, crustalThermalResistance, basaltThickness);

    if (mohoTemperatureKelvin < olivineBrittleDuctileTransitionKelvin && thermalLidMeters > mohoDepthMeters) {
        const double subMohoThicknessMeters = thermalLidMeters - mohoDepthMeters;
        const double subMohoGeothermKelvinPerMeter =
            (mantleTemperature - mohoTemperatureKelvin) / subMohoThicknessMeters;
        double subMohoStrongThicknessMeters = subMohoThicknessMeters;
        if (subMohoGeothermKelvinPerMeter > 1.0e-9) {
            subMohoStrongThicknessMeters = std::clamp((olivineBrittleDuctileTransitionKelvin - mohoTemperatureKelvin) /
                                                          subMohoGeothermKelvinPerMeter,
                                                      0.0, subMohoThicknessMeters);
        }
        const double gravity = std::max(columns.parameters.surfaceGravityMetersPerSecondSquared, 0.0);
        const double midpointDepthMeters = mohoDepthMeters + 0.5 * subMohoStrongThicknessMeters;
        const double byerleeNormalStressPascals =
            normalFaultStressFactor * referenceMantleDensityKilogramsPerCubicMeter * gravity * midpointDepthMeters;
        const double effectiveMantleYieldPascals = std::min(byerleeNormalStressPascals, mantlePeierlsYieldLimitPascals);
        totalSupportForce += effectiveMantleYieldPascals * subMohoStrongThicknessMeters;
    }

    return totalSupportForce;
}

double computeContinentalLithosphereSupportNewtonsPerMeter(const PlanetColumns& columns, std::uint32_t columnIndex,
                                                           double elapsedSeconds) noexcept {
    return computeContinentalLithosphereSupportForThicknesses(
        columns, columnIndex, columns.basaltThicknessMeters[columnIndex], columns.felsicThicknessMeters[columnIndex],
        elapsedSeconds);
}

} // namespace derivean::simulation::planetColumns
