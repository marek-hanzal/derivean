#include "SimulationTestSupport.hpp"

#include "column-biosphere/fn/EvaluateTerrestrialFloraLaws.hpp"
#include "column-hydrosphere/fn/EvaluateColumnSeaIce.hpp"
#include "column-hydrosphere/fn/SpatialSurfaceWaterBalance.hpp"
#include "column-thermal/fn/ColumnThermalSolver.hpp"
#include "column-thermal/fn/ColumnThermalSolverInternal.hpp"
#include "planet-columns/fn/ColumnDecompressionEquilibrium.hpp"
#include "planet-columns/fn/ColumnMechanicalEnergy.hpp"
#include "planet-columns/fn/PlanetColumnBalance.hpp"
#include "planet-evolution/fn/InitializePlanetEvolution.hpp"
#include "rheology/fn/ShearViscosity.hpp"
#include "thermodynamics/constant/MaterialEquationsOfState.hpp"
#include "thermodynamics/fn/ChebyshevElementaryFunctions.hpp"
#include "thermodynamics/fn/HighwayMathBatch.hpp"
#include "thermodynamics/fn/HydrousSolidusDepression.hpp"
#include "thermodynamics/fn/MaterialEvaluation.hpp"
#include "work-queue/service/WorkQueue.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <vector>

namespace derivean::simulation::test {
namespace {

void checkDecompressionSolidusAndMagmaOceanBoundary(int& failures) {
    const auto& mantleEquation = thermodynamics::forsteriteEquationOfState;
    const double gravity = 9.81;
    const double adiabatExponent = (mantleEquation.thermalExpansionCoefficientPerKelvin * gravity) /
                                   mantleEquation.specificHeatCapacityJoulesPerKilogramKelvin;
    const auto& solidus = mantleEquation.solidus;
    double maximumDepthErrorMeters = 0.0;
    for (const double potentialTemperature : {1450.0, 1600.0, 1850.0, 2200.0}) {
        const double logRatio = std::log(potentialTemperature / solidus.referenceTemperatureKelvin);
        for (const double crustBasalt : {0.0, 7000.0, 25000.0}) {
            const double lidDepth = 5000.0;
            const double maximumDepth = 300000.0;
            const double lidPressure =
                planetColumns::computeLithostaticPressurePascals(lidDepth, crustBasalt, 0.0, gravity);
            const double maximumPressure =
                planetColumns::computeLithostaticPressurePascals(maximumDepth, crustBasalt, 0.0, gravity);
            const double lidCurve =
                solidus.exponent * std::log1p(lidPressure / solidus.pressureScalePascals) - adiabatExponent * lidDepth;
            const double maximumCurve = solidus.exponent * std::log1p(maximumPressure / solidus.pressureScalePascals) -
                                        adiabatExponent * maximumDepth;
            const double actualDepth = planetColumns::detail::solveLogSpaceSolidusCrossingDepthMeters(
                logRatio, lidDepth, maximumDepth, lidCurve, maximumCurve, 0.0, crustBasalt, gravity, adiabatExponent);
            double low = lidDepth;
            double high = maximumDepth;
            for (int iteration = 0; iteration < 64; ++iteration) {
                const double midpoint = 0.5 * (low + high);
                const double pressure =
                    planetColumns::computeLithostaticPressurePascals(midpoint, crustBasalt, 0.0, gravity);
                const double curve =
                    solidus.exponent * std::log1p(pressure / solidus.pressureScalePascals) - adiabatExponent * midpoint;
                if (curve >= logRatio) {
                    high = midpoint;
                } else {
                    low = midpoint;
                }
            }
            const double referenceDepth =
                (lidCurve >= logRatio) ? lidDepth : ((maximumCurve <= logRatio) ? maximumDepth : 0.5 * (low + high));
            maximumDepthErrorMeters = std::max(maximumDepthErrorMeters, std::abs(actualDepth - referenceDepth));
        }
    }
    requireSimulationCondition(failures, maximumDepthErrorMeters < 1.0e-3,
                               "Decompression solidus crossing Chebyshev + Newton matches exact bisection (< 1e-3 m)");

    columnThermal::ImplicitTwoNodeParameters thermalParameters{};
    thermalParameters.areaSquareMeters = 1.0e10;
    thermalParameters.durationSeconds = 3.15576e7;
    thermalParameters.mantleMassKilograms = 1.0e20;
    thermalParameters.crustMassKilograms = 1.0e17;
    thermalParameters.crustThicknessMeters = 10000.0;
    thermalParameters.lithosphereThicknessMeters = 10000.0;
    thermalParameters.crustConductivityWattsPerMeterKelvin = 2.5;
    thermalParameters.emissivity = 0.92;
    thermalParameters.surfaceGravityMetersPerSecondSquared = 9.81;
    thermalParameters.mantleDepthMeters = 2.89e6;
    thermalParameters.coreBoundaryAreaSquareMeters = 2.0e9;
    thermalParameters.coreBoundaryLayerThicknessMeters = 100000.0;
    auto context = columnThermal::detail::prepareImplicitTwoNodeContext(thermalParameters, true);
    bool conductancesMonotonicAndFinite = true;
    double previousConductance = 0.0;
    for (const double temperature : {1600.0, 2000.0, 2600.0, 3400.0}) {
        const auto conductances = columnThermal::detail::evaluateCoupledColumnThermalConductancesPrepared(
            thermalParameters, context, 0.95, 0.90, temperature, temperature + 50.0, 400.0);
        conductancesMonotonicAndFinite &=
            std::isfinite(conductances.surfaceConductanceWattsPerSquareMeterKelvin) &&
            conductances.surfaceConductanceWattsPerSquareMeterKelvin > previousConductance;
        previousConductance = conductances.surfaceConductanceWattsPerSquareMeterKelvin;
    }
    requireSimulationCondition(failures, conductancesMonotonicAndFinite,
                               "Turbulent magma-ocean Chebyshev-seeded boundary solver stays finite and monotonic");
}

void checkSeaIceFusionAndMechanicalEnergyDeterminism(int& failures) {
    planetColumns::PlanetParameters parameters{};
    parameters.seed = 42U;
    parameters.subdivisionLevel = 3U;
    parameters.enableAtmosphere = true;
    auto initialized = planetEvolution::initializePlanetColumns(parameters);
    requireSimulationCondition(failures, initialized.has_value(),
                               "L3 planet initializes for sea-ice & mechanical test");
    if (!initialized.has_value()) {
        return;
    }
    auto singleThreadColumns = *initialized;
    const std::uint32_t cellCount = singleThreadColumns.columnCount();
    for (std::uint32_t index = 0U; index < cellCount; ++index) {
        singleThreadColumns.waterMassKilograms[index] = 1.0e15;
        singleThreadColumns.surfaceTemperatureKelvin[index] = 248.0 + 35.0 * (static_cast<double>(index % 17U) / 16.0);
        singleThreadColumns.surfaceIceMassKilograms[index] = (index % 3U == 0U) ? 2.0e12 : 0.0;
        singleThreadColumns.surfaceIceFraction[index] = (index % 3U == 0U) ? 0.6 : 0.0;
    }
    auto multiThreadColumns = singleThreadColumns;

    core::WorkQueue workQueue(4U);
    const auto balanceBefore = planetColumns::computePlanetColumnBalance(singleThreadColumns);
    const auto singleIce =
        columnHydrosphere::evaluateColumnSeaIce(singleThreadColumns, 0.0, nullptr, {}, 86400.0 * 30.0);
    const auto multiIce =
        columnHydrosphere::evaluateColumnSeaIce(multiThreadColumns, 0.0, &workQueue, {}, 86400.0 * 30.0);
    const auto balanceAfter = planetColumns::computePlanetColumnBalance(singleThreadColumns);

    bool bitwiseSeaIceParity =
        (singleIce.totalSeaIceMassKilograms == multiIce.totalSeaIceMassKilograms) &&
        (singleIce.fusionLatentEnergyIntoCrustJoules == multiIce.fusionLatentEnergyIntoCrustJoules);
    for (std::uint32_t index = 0U; index < cellCount && bitwiseSeaIceParity; ++index) {
        bitwiseSeaIceParity &=
            (singleThreadColumns.surfaceIceMassKilograms[index] == multiThreadColumns.surfaceIceMassKilograms[index]) &&
            (singleThreadColumns.surfaceTemperatureKelvin[index] == multiThreadColumns.surfaceTemperatureKelvin[index]);
    }
    const double relativeEnergyDrift = std::abs(balanceAfter.totalEnergyJoules - balanceBefore.totalEnergyJoules) /
                                       std::max(std::abs(balanceBefore.totalEnergyJoules), 1.0);
    requireSimulationCondition(
        failures, bitwiseSeaIceParity && relativeEnergyDrift < 1.0e-14,
        "Illinois sea-ice fusion and secant mechanical closure preserve < 1e-14 energy drift and "
        "exact 1T == 4T bitwise parity");
}

void checkEquationOfStateViscosityAndOutOfRangeSafeguards(int& failures) {
    // Highway SIMD Simon-Glatzel parity vs scalar.
    std::vector<double> pressures{0.0, 1.0e8, 3.0e9, 25.0e9, 135.0e9, 400.0e9, 1000.0e9};
    std::vector<double> batchTemperatures(pressures.size(), 0.0);
    thermodynamics::evaluateSimonGlatzelBatchHighway(thermodynamics::forsteriteEquationOfState.solidus,
                                                     pressures.data(), batchTemperatures.data(), pressures.size());
    double maximumBatchRelative = 0.0;
    for (std::size_t index = 0U; index < pressures.size(); ++index) {
        const double scalarTemperature = thermodynamics::evaluateSimonGlatzelCurveKelvin(
            thermodynamics::forsteriteEquationOfState.solidus, pressures[index]);
        maximumBatchRelative =
            std::max(maximumBatchRelative, std::abs(batchTemperatures[index] - scalarTemperature) / scalarTemperature);
    }

    // Hydrous solidus depression exactness vs std::pow(P, 0.60) and std::pow(X, 0.75).
    double maximumHydrousRelative = 0.0;
    for (const double pressureGigaPascals : {0.01, 0.5, 0.75, 2.0, 10.0, 100.0}) {
        const double actual = thermodynamics::evaluateMeltHydrousSolidusDepressionKelvin(8.5, pressureGigaPascals);
        const double saturation = 12.0 * std::pow(pressureGigaPascals, 0.60) + pressureGigaPascals;
        const double expected = 43.0 * std::pow(std::min(8.5, saturation), 0.75);
        maximumHydrousRelative = std::max(maximumHydrousRelative, std::abs(actual - expected) / expected);
    }

    // Out-of-range / NaN / infinity / extreme safeguards.
    const double quietNotANumber = std::numeric_limits<double>::quiet_NaN();
    const double positiveInfinity = std::numeric_limits<double>::infinity();
    const bool safeguardsPass = std::isnan(thermodynamics::evaluateChebyshevErrorFunction(quietNotANumber)) &&
                                thermodynamics::evaluateChebyshevErrorFunction(100.0) == 1.0 &&
                                thermodynamics::evaluateChebyshevErrorFunction(-100.0) == -1.0 &&
                                thermodynamics::evaluateChebyshevExponential(-1000.0) == 0.0 &&
                                std::isinf(thermodynamics::evaluateChebyshevExponential(1000.0)) &&
                                columnHydrosphere::computeWaterBoilingPointKelvin(-10.0) == 0.0 &&
                                columnHydrosphere::computeWaterBoilingPointKelvin(1.0e12) ==
                                    columnAtmosphere::waterCriticalPointTemperatureKelvin &&
                                columnBiosphere::evaluatePrincipalLambertW(0.0) == 0.0 &&
                                columnBiosphere::evaluatePrincipalLambertW(-5.0) == 0.0 &&
                                columnBiosphere::evaluatePrincipalLambertW(positiveInfinity) == 0.0 &&
                                std::isfinite(rheology::computeEffectiveShearViscosityFromEquationOfState(
                                    thermodynamics::forsteriteEquationOfState, 25.0e9, 1750.0, 0.42));

    requireSimulationCondition(
        failures, maximumBatchRelative < 1.0e-14 && maximumHydrousRelative < 1.0e-14 && safeguardsPass,
        "Highway Simon-Glatzel batch, hydrous solidus powers, viscosity, and out-of-range/NaN safeguards pass");
}

} // namespace

void runChebyshevWarmStartCoupledAndEdgeChecks(int& failures) {
    checkDecompressionSolidusAndMagmaOceanBoundary(failures);
    checkSeaIceFusionAndMechanicalEnergyDeterminism(failures);
    checkEquationOfStateViscosityAndOutOfRangeSafeguards(failures);
}

} // namespace derivean::simulation::test
