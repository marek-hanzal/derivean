#include "thermal-evolution/fn/EvaluateSurfaceLidBalance.hpp"

#include "material/constant/ThermodynamicConstants.hpp"
#include "matter/fn/ColumnGeometry.hpp"
#include "matter/fn/MaterialFields.hpp"
#include "rheology/fn/ShearViscosity.hpp"

#include <algorithm>
#include <cmath>

namespace derivean::simulation::thermalEvolution {

SurfaceLidModel buildSurfaceLidModel(const world::MaterialFields& fields,
                                     std::span<const CellThermalProperties> cellProperties,
                                     const ThermalStepConfiguration& configuration) {
    const std::size_t totalCells = world::cellCount(fields);
    SurfaceLidModel model{};
    model.radiationCoefficientsWattsPerKelvinFourth.assign(totalCells, 0.0);
    model.solidLidConductancesWattsPerKelvin.assign(totalCells, 0.0);
    model.moltenLidConductancesWattsPerKelvin.assign(totalCells, 0.0);
    model.meltPercolationThresholds.assign(totalCells, 0.40);

    if (!configuration.enableSurfaceRadiation || !fields.grid || fields.radialLayerCount == 0U) {
        return model;
    }

    const auto& grid = *fields.grid;
    const bool useConductiveLid = configuration.enableThermalConduction && configuration.enableSurfaceConductiveLid;
    for (std::uint32_t columnIndex = 0U; columnIndex < grid.totalCellCount; ++columnIndex) {
        const std::uint32_t surfaceCell = world::surfaceCellIndex(columnIndex, fields.radialLayerCount);
        const double outerRadius = fields.outerRadiusMeters[surfaceCell];
        const double surfaceArea =
            world::radialFaceAreaSquareMeters(grid.cellSolidAnglesSteradians[columnIndex], outerRadius);
        const auto& cellProperty = cellProperties[surfaceCell];

        model.radiationCoefficientsWattsPerKelvinFourth[surfaceCell] =
            cellProperty.surfaceThermalEmissivity * material::stefanBoltzmannConstantWattsPerSquareMeterKelvinFourth *
            surfaceArea;
        model.meltPercolationThresholds[surfaceCell] = cellProperty.meltPercolationThreshold;

        if (!useConductiveLid || !(cellProperty.thermalConductivityWattsPerMeterKelvin > 0.0)) {
            continue;
        }
        const double centroidRadius =
            world::columnCellCentroidRadiusMeters(fields.innerRadiusMeters[surfaceCell], outerRadius);
        const double halfCellThickness = std::max(outerRadius - centroidRadius, 1.0e-3);
        const double solidSkinThickness = std::min(halfCellThickness, configuration.maximumSolidConductiveSkinMeters);
        const double moltenSkinThickness = std::min(solidSkinThickness, configuration.moltenConvectiveSkinMeters);
        if (solidSkinThickness > 0.0 && moltenSkinThickness > 0.0) {
            const double areaConductivity = surfaceArea * cellProperty.thermalConductivityWattsPerMeterKelvin;
            model.solidLidConductancesWattsPerKelvin[surfaceCell] = areaConductivity / solidSkinThickness;
            model.moltenLidConductancesWattsPerKelvin[surfaceCell] = areaConductivity / moltenSkinThickness;
        }
    }
    return model;
}

SurfaceLidBalance evaluateSurfaceLidBalance(const SurfaceLidModel& model, std::size_t cellIndex,
                                            double cellTemperatureKelvin, double liquidMassFraction,
                                            double liquidMassFractionDerivativePerKelvin, double solarPowerWatts,
                                            double spaceTemperatureFourth) noexcept {
    const double radiationCoefficient = model.radiationCoefficientsWattsPerKelvinFourth[cellIndex];
    if (!(radiationCoefficient > 0.0)) {
        return SurfaceLidBalance{
            .skinTemperatureKelvin = cellTemperatureKelvin,
            .emittedPowerWatts = 0.0,
            .emittedPowerDerivativeWattsPerKelvin = 0.0,
            .effectiveLidConductanceWattsPerKelvin = 0.0,
        };
    }

    const double solidConductance = model.solidLidConductancesWattsPerKelvin[cellIndex];
    if (!(solidConductance > 0.0)) {
        const double temperatureSquared = cellTemperatureKelvin * cellTemperatureKelvin;
        const double temperatureCubed = temperatureSquared * cellTemperatureKelvin;
        return SurfaceLidBalance{
            .skinTemperatureKelvin = cellTemperatureKelvin,
            .emittedPowerWatts =
                radiationCoefficient * (temperatureSquared * temperatureSquared - spaceTemperatureFourth),
            .emittedPowerDerivativeWattsPerKelvin = 4.0 * radiationCoefficient * temperatureCubed,
            .effectiveLidConductanceWattsPerKelvin = 0.0,
        };
    }

    const double moltenConductance = std::max(solidConductance, model.moltenLidConductancesWattsPerKelvin[cellIndex]);
    const double percolationThreshold = model.meltPercolationThresholds[cellIndex];
    const double fluidMobility = rheology::computeSmoothFluidMobilityFactor(liquidMassFraction, percolationThreshold);
    const double fluidMobilityDerivative =
        rheology::computeSmoothFluidMobilityDerivative(liquidMassFraction, percolationThreshold);

    // Log-space boundary-layer conductance transition following Solomatov (2000) and Costa et al. (2009):
    // thermal boundary-layer thickness scales with viscosity^(1/3), which is log-linear across crystal lock-up.
    const double logConductanceRatio = std::log(moltenConductance / solidConductance);
    const double effectiveConductance = solidConductance * std::exp(fluidMobility * logConductanceRatio);
    const double conductanceDerivative =
        effectiveConductance * logConductanceRatio * fluidMobilityDerivative * liquidMassFractionDerivativePerKelvin;

    // Solve R * T_skin^4 + G_lid * T_skin = G_lid * T_cell + P_solar + R * T_space^4.
    // Because g(x) = R * x^4 + G_lid * x - B is strictly increasing and strictly convex on [0, inf) with g(0) < 0,
    // Newton's method from the strict upper bound min((B / R)^(1/4), B / G_lid) converges monotonically from above.
    const double rightHandSideWatts =
        effectiveConductance * cellTemperatureKelvin + solarPowerWatts + radiationCoefficient * spaceTemperatureFourth;
    if (!(rightHandSideWatts > 0.0)) {
        return SurfaceLidBalance{
            .skinTemperatureKelvin = 0.0,
            .emittedPowerWatts = -radiationCoefficient * spaceTemperatureFourth,
            .emittedPowerDerivativeWattsPerKelvin = 0.0,
            .effectiveLidConductanceWattsPerKelvin = effectiveConductance,
        };
    }

    const double radiativeUpperBound = std::pow(rightHandSideWatts / radiationCoefficient, 0.25);
    const double conductiveUpperBound = rightHandSideWatts / effectiveConductance;
    double skinTemperature = std::min(radiativeUpperBound, conductiveUpperBound);

    for (int iteration = 0; iteration < 24; ++iteration) {
        const double skinSquared = skinTemperature * skinTemperature;
        const double skinCubed = skinSquared * skinTemperature;
        const double residual = radiationCoefficient * (skinSquared * skinSquared) +
                                effectiveConductance * skinTemperature - rightHandSideWatts;
        if (std::abs(residual) <= 1.0e-14 * rightHandSideWatts) {
            break;
        }
        const double slope = 4.0 * radiationCoefficient * skinCubed + effectiveConductance;
        const double step = residual / slope;
        skinTemperature = std::max(0.0, skinTemperature - step);
        if (std::abs(step) <= 1.0e-14 * std::max(skinTemperature, 1.0)) {
            break;
        }
    }

    const double emittedPowerWatts = radiationCoefficient * (fourthPower(skinTemperature) - spaceTemperatureFourth);
    const double linearizedRadiation = 4.0 * radiationCoefficient * skinTemperature * skinTemperature * skinTemperature;
    const double numeratorFactor =
        std::max(0.0, effectiveConductance + conductanceDerivative * (cellTemperatureKelvin - skinTemperature));
    const double denominator = effectiveConductance + linearizedRadiation;
    const double emittedPowerDerivative =
        denominator > 0.0 ? ((linearizedRadiation * numeratorFactor) / denominator) : 0.0;

    return SurfaceLidBalance{
        .skinTemperatureKelvin = skinTemperature,
        .emittedPowerWatts = emittedPowerWatts,
        .emittedPowerDerivativeWattsPerKelvin = emittedPowerDerivative,
        .effectiveLidConductanceWattsPerKelvin = effectiveConductance,
    };
}

} // namespace derivean::simulation::thermalEvolution
