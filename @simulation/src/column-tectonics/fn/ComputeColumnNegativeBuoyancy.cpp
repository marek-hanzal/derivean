#include "column-tectonics/fn/ComputeSlabPullLoad.hpp"
#include "column-tectonics/fn/ComputeSlabPullLoadInternal.hpp"

#include "column-tectonics/constant/ColumnTectonicsConstants.hpp"
#include "planet-columns/constant/PlanetColumnConstants.hpp"
#include "thermodynamics/constant/CrustalMaterialEquationsOfState.hpp"
#include "vector/fn/Vector3DoubleOperations.hpp"

#include <algorithm>
#include <cmath>

namespace derivean::simulation::columnTectonics {

double computeColumnNegativeBuoyancyKilogramsPerSquareMeter(const planetColumns::PlanetColumns& columns,
                                                            std::uint32_t columnIndex) noexcept {
    constexpr double mantleDensity = planetColumns::referenceMantleDensityKilogramsPerCubicMeter;
    constexpr double thermalExpansionCoefficient = planetColumns::mantleThermalExpansionCoefficientPerKelvin;
    const double lithosphereThickness = columns.lithosphereThicknessMeters[columnIndex];
    const double coolingContrast =
        std::max(0.0, columns.mantleTemperatureKelvin[columnIndex] - columns.surfaceTemperatureKelvin[columnIndex]);
    const double thermalExcessLoad =
        0.5 * mantleDensity * thermalExpansionCoefficient * coolingContrast * lithosphereThickness;
    // Cloos (1993, GSA Bull. 105:715-737, Table 1 & Fig. 4): normal <= 7 km oceanic MORB crust subducts past 60 km and
    // transforms to dense eclogite, whereas excess overthickened plateau/arc basalt (> 7 km) stays positively buoyant
    // at shallow trench depths and resists whole-plate subduction (recycling instead via vertical lower-crustal
    // eclogite delamination in DifferentiateCrustalColumns.hpp).
    const double basaltThickness = columns.basaltThicknessMeters[columnIndex];
    const double subductableOceanicBasaltMeters = std::min(basaltThickness, equilibriumRidgeBasaltThicknessMeters);
    const double excessPlateauBasaltMeters = std::max(0.0, basaltThickness - subductableOceanicBasaltMeters);
    const double eclogitizedFraction = computeEclogitizationMaturityFraction(lithosphereThickness);
    const double buoyantBasaltThickness =
        subductableOceanicBasaltMeters * (1.0 - eclogitizedFraction) + excessPlateauBasaltMeters;
    const double eclogitizedBasaltThickness = subductableOceanicBasaltMeters * eclogitizedFraction;
    const double basaltBuoyancy =
        (mantleDensity - planetColumns::referenceBasaltDensityKilogramsPerCubicMeter) * buoyantBasaltThickness;
    const double eclogiteExcessLoad =
        std::max(0.0, thermodynamics::eclogiteEquationOfState.referenceDensityKilogramsPerCubicMeter - mantleDensity) *
        eclogitizedBasaltThickness;
    const double felsicBuoyancy = (mantleDensity - planetColumns::referenceFelsicDensityKilogramsPerCubicMeter) *
                                  columns.felsicThicknessMeters[columnIndex];
    const double area = std::max(columns.grid->cellAreasSquareMeters[columnIndex], 1.0);
    const double ironThickness = columns.surfaceIronMassKilograms[columnIndex] /
                                 (planetColumns::referenceIronDensityKilogramsPerCubicMeter * area);
    const double ironExcessLoad =
        std::max(0.0, planetColumns::referenceIronDensityKilogramsPerCubicMeter - mantleDensity) * ironThickness;
    const double keelBuoyancy = planetColumns::cratonicKeelDensityDeficitKilogramsPerCubicMeter *
                                columns.cratonicKeelThicknessMeters[columnIndex];
    return std::max(0.0, thermalExcessLoad + eclogiteExcessLoad + ironExcessLoad - basaltBuoyancy - felsicBuoyancy -
                             keelBuoyancy);
}

namespace detail {

double computeSignedFaceSubductionPolarity(double loadFirst, double loadSecond, double elevationFirst,
                                           double elevationSecond, const core::Vector3Double& mantleVelocityFirst,
                                           const core::Vector3Double& mantleVelocitySecond,
                                           const core::Vector3Double& outwardTangentFromFirst,
                                           const core::Vector3Double& outwardTangentFromSecond) noexcept {
    const bool firstNegativelyBuoyant = loadFirst > 1.0;
    const bool secondNegativelyBuoyant = loadSecond > 1.0;
    if (!firstNegativelyBuoyant && !secondNegativelyBuoyant) {
        return 0.0;
    }

    const double firstMantleInward = core::computeDotProduct(mantleVelocityFirst, outwardTangentFromFirst);
    const double secondMantleInward = core::computeDotProduct(mantleVelocitySecond, outwardTangentFromSecond);

    const auto oneSidedMagnitude = [&](double subductingLoad, double overridingLoad, double subductingElevation,
                                       double overridingElevation, double subductingInward,
                                       double overridingInward) noexcept -> double {
        const double buoyancyAdvantage = std::max(0.0, subductingLoad - overridingLoad);
        const double elevationAdvantage = std::max(0.0, overridingElevation - subductingElevation);
        const double mantleAdvantage = std::max(0.0, subductingInward - overridingInward);
        return std::clamp(buoyancyAdvantage / std::max(subductingLoad, 1.0) +
                              elevationAdvantage / oceanicBathymetryContrastScaleMeters +
                              mantleAdvantage / mantleConvergenceSymmetryVelocityMetersPerSecond,
                          0.0, 1.0);
    };

    if (!secondNegativelyBuoyant || loadFirst > loadSecond + 1.0e5) {
        return oneSidedMagnitude(loadFirst, loadSecond, elevationFirst, elevationSecond, firstMantleInward,
                                 secondMantleInward);
    }
    if (!firstNegativelyBuoyant || loadSecond > loadFirst + 1.0e5) {
        return -oneSidedMagnitude(loadSecond, loadFirst, elevationSecond, elevationFirst, secondMantleInward,
                                  firstMantleInward);
    }

    // Both plates are dense oceanic lithosphere within 1e5 kg/m^2: resolve one signed winner deterministically.
    const double maximumLoad = std::max(loadFirst, loadSecond);
    const double signedAdvantage =
        (loadFirst - loadSecond) / std::max(maximumLoad, 1.0) +
        (elevationSecond - elevationFirst) / oceanicBathymetryContrastScaleMeters +
        (firstMantleInward - secondMantleInward) / mantleConvergenceSymmetryVelocityMetersPerSecond;
    return std::clamp(signedAdvantage, -1.0, 1.0);
}

double projectAndClampTangentForce(core::Vector3Double& forceVector, const core::Vector3Double& surfaceNormal,
                                   double maximumMagnitudeNewtons) noexcept {
    forceVector = core::subtractVectors(
        forceVector, core::scaleVector(surfaceNormal, core::computeDotProduct(forceVector, surfaceNormal)));
    double magnitude = core::computeVectorLength(forceVector);
    if (magnitude > maximumMagnitudeNewtons && maximumMagnitudeNewtons > 0.0) {
        forceVector = core::scaleVector(forceVector, maximumMagnitudeNewtons / magnitude);
        magnitude = maximumMagnitudeNewtons;
    }
    return magnitude;
}

} // namespace detail
} // namespace derivean::simulation::columnTectonics
