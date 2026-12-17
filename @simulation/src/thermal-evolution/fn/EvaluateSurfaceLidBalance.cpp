#include "thermal-evolution/fn/EvaluateSurfaceLidBalance.hpp"

#include "material/constant/ThermodynamicConstants.hpp"
#include "matter/fn/ColumnGeometry.hpp"
#include "matter/fn/MaterialFields.hpp"
#include "matter/fn/MaterialTotals.hpp"
#include "rheology/fn/ShearViscosity.hpp"
#include "thermal-evolution/fn/ComputeContinentalThermalBlanketing.hpp"
#include "thermodynamics/fn/ComponentLaws.hpp"
#include "thermodynamics/fn/MaterialEvaluation.hpp"
#include "work-queue/service/WorkQueue.hpp"

#include <algorithm>
#include <cmath>

namespace derivean::simulation::thermalEvolution {
namespace {

[[nodiscard]] double computeCellLockupTemperatureKelvin(const world::MaterialFields& fields, std::size_t cellIndex,
                                                        double pressurePascals,
                                                        std::span<const thermodynamics::ComponentLaw> laws,
                                                        double percolationThreshold) noexcept {
    const double clampedPressure = std::max(0.0, pressurePascals);
    double totalMass = 0.0;
    double weightedLockup = 0.0;
    for (const auto& entry : world::componentsAt(fields, cellIndex)) {
        if (!(entry.kilograms > 0.0)) {
            continue;
        }
        const auto* equation = thermodynamics::findMaterialEquationOfState(laws, entry.component);
        if (equation == nullptr) {
            continue;
        }
        const double solidus = thermodynamics::solidusTemperatureKelvin(*equation, clampedPressure);
        const double liquidus = thermodynamics::liquidusTemperatureKelvin(*equation, clampedPressure);
        const double lockup = solidus + std::clamp(percolationThreshold, 0.0, 1.0) * std::max(0.0, liquidus - solidus);
        totalMass += entry.kilograms;
        weightedLockup += entry.kilograms * lockup;
    }
    return totalMass > 0.0 ? (weightedLockup / totalMass) : 0.0;
}

} // namespace

SurfaceLidModel buildSurfaceLidModel(const world::MaterialFields& fields,
                                     std::span<const thermodynamics::ThermodynamicState> states,
                                     std::span<const thermodynamics::ComponentLaw> laws,
                                     std::span<const CellThermalProperties> cellProperties,
                                     const ThermalStepConfiguration& configuration, core::WorkQueue* workQueue,
                                     std::span<const double> columnContinentalInsulationThicknessMeters) {
    const std::size_t totalCells = world::cellCount(fields);
    SurfaceLidModel model{};
    model.radiationCoefficientsWattsPerKelvinFourth.assign(totalCells, 0.0);
    model.areaConductivitiesWattsMetersPerKelvin.assign(totalCells, 0.0);
    model.halfCellThicknessMeters.assign(totalCells, 0.0);
    model.continentalBlanketingThicknessMeters.assign(totalCells, 0.0);
    model.moltenSkinThicknessMeters.assign(totalCells, 0.0);
    model.lockupTemperaturesKelvin.assign(totalCells, 0.0);
    model.specificHeatCapacitiesJoulesPerKilogramKelvin.assign(totalCells, 0.0);
    model.latentHeatsOfFusionJoulesPerKilogram.assign(totalCells, 0.0);
    model.meltPercolationThresholds.assign(totalCells, 0.40);

    if (!configuration.enableSurfaceRadiation || !fields.grid || fields.radialLayerCount == 0U) {
        return model;
    }

    const auto& grid = *fields.grid;
    const std::uint32_t columnCount = grid.totalCellCount;
    const bool useConductiveLid = configuration.enableThermalConduction && configuration.enableSurfaceConductiveLid;
    const std::vector<double> columnBlanketingMeters =
        useConductiveLid ? computeColumnContinentalBlanketingThicknessMeters(
                               fields, laws, columnContinentalInsulationThicknessMeters, workQueue)
                         : std::vector<double>{};
    constexpr std::uint32_t columnChunkSize = 512U;
    const std::size_t chunkCount =
        std::max<std::size_t>(1U, (static_cast<std::size_t>(columnCount) + columnChunkSize - 1U) / columnChunkSize);
    const auto buildChunk = [&](std::size_t chunkIndex) noexcept {
        const std::uint32_t beginColumn = static_cast<std::uint32_t>(chunkIndex * columnChunkSize);
        const std::uint32_t endColumn = static_cast<std::uint32_t>(
            std::min<std::size_t>(static_cast<std::size_t>(beginColumn) + columnChunkSize, columnCount));
        for (std::uint32_t columnIndex = beginColumn; columnIndex < endColumn; ++columnIndex) {
            const std::uint32_t surfaceCell = world::surfaceCellIndex(columnIndex, fields.radialLayerCount);
            const double outerRadius = fields.outerRadiusMeters[surfaceCell];
            const double surfaceArea =
                world::radialFaceAreaSquareMeters(grid.cellSolidAnglesSteradians[columnIndex], outerRadius);
            const auto& cellProperty = cellProperties[surfaceCell];
            model.radiationCoefficientsWattsPerKelvinFourth[surfaceCell] =
                cellProperty.surfaceThermalEmissivity *
                material::stefanBoltzmannConstantWattsPerSquareMeterKelvinFourth * surfaceArea;
            model.meltPercolationThresholds[surfaceCell] = cellProperty.meltPercolationThreshold;
            model.specificHeatCapacitiesJoulesPerKilogramKelvin[surfaceCell] =
                cellProperty.specificHeatCapacityJoulesPerKilogramKelvin;
            model.latentHeatsOfFusionJoulesPerKilogram[surfaceCell] = cellProperty.latentHeatOfFusionJoulesPerKilogram;
            if (!useConductiveLid || !(cellProperty.thermalConductivityWattsPerMeterKelvin > 0.0)) {
                continue;
            }
            const double centroidRadius =
                world::columnCellCentroidRadiusMeters(fields.innerRadiusMeters[surfaceCell], outerRadius);
            const double halfCellThickness = std::max(outerRadius - centroidRadius, 1.0e-3);
            const double pressurePascals = surfaceCell < states.size() ? states[surfaceCell].pressurePascals : 0.0;
            model.areaConductivitiesWattsMetersPerKelvin[surfaceCell] =
                surfaceArea * cellProperty.thermalConductivityWattsPerMeterKelvin;
            model.halfCellThicknessMeters[surfaceCell] = halfCellThickness;
            model.continentalBlanketingThicknessMeters[surfaceCell] =
                columnIndex < columnBlanketingMeters.size() ? columnBlanketingMeters[columnIndex] : 0.0;
            model.moltenSkinThicknessMeters[surfaceCell] =
                std::min(halfCellThickness, configuration.moltenConvectiveSkinMeters);
            model.lockupTemperaturesKelvin[surfaceCell] = computeCellLockupTemperatureKelvin(
                fields, surfaceCell, pressurePascals, laws, cellProperty.meltPercolationThreshold);
        }
    };
    if (workQueue != nullptr && chunkCount >= 2U) {
        workQueue->runBatch(chunkCount, buildChunk);
    } else {
        for (std::size_t chunkIndex = 0U; chunkIndex < chunkCount; ++chunkIndex) {
            buildChunk(chunkIndex);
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
        return SurfaceLidBalance{.skinTemperatureKelvin = cellTemperatureKelvin};
    }

    const double areaConductivity = model.areaConductivitiesWattsMetersPerKelvin[cellIndex];
    const double halfThickness = model.halfCellThicknessMeters[cellIndex];
    const double moltenSkin = std::min(halfThickness, model.moltenSkinThicknessMeters[cellIndex]);
    if (!(areaConductivity > 0.0) || !(halfThickness > 0.0) || !(moltenSkin > 0.0)) {
        const double temperatureSquared = cellTemperatureKelvin * cellTemperatureKelvin;
        const double temperatureCubed = temperatureSquared * cellTemperatureKelvin;
        return SurfaceLidBalance{
            .skinTemperatureKelvin = cellTemperatureKelvin,
            .emittedPowerWatts =
                radiationCoefficient * (temperatureSquared * temperatureSquared - spaceTemperatureFourth),
            .emittedPowerDerivativeWattsPerKelvin = 4.0 * radiationCoefficient * temperatureCubed,
        };
    }

    const double percolationThreshold = model.meltPercolationThresholds[cellIndex];
    const double specificHeat = model.specificHeatCapacitiesJoulesPerKilogramKelvin[cellIndex];
    const double latentHeat = model.latentHeatsOfFusionJoulesPerKilogram[cellIndex];
    const double lockupTemperature = model.lockupTemperaturesKelvin[cellIndex];
    const double equilibriumTemperature =
        std::sqrt(std::sqrt(std::max(0.0, solarPowerWatts / radiationCoefficient + spaceTemperatureFourth)));

    // Stefan enthalpy-deficit conductive lid thickness (Turcotte & Schubert 2014 Ch. 4):
    // grows continuously from molten convective skin thickness up to exact half-cell conduction distance
    // (r_outer - r_centroid) as solidifying crust removes sensible + latent enthalpy below lock-up.
    double solidSkinThickness = halfThickness;
    double solidSkinDerivative = 0.0;
    if (lockupTemperature > equilibriumTemperature && specificHeat > 0.0) {
        const double chillCrustBaseThickness = std::min(halfThickness, std::sqrt(moltenSkin * halfThickness));
        const double stefanEnthalpyScale =
            0.5 * specificHeat * std::max(lockupTemperature - equilibriumTemperature, 1.0) +
            latentHeat * percolationThreshold;
        const double lockupEnthalpy = specificHeat * lockupTemperature + latentHeat * percolationThreshold;
        const double cellEnthalpy = specificHeat * cellTemperatureKelvin + latentHeat * liquidMassFraction;
        const double enthalpyDeficit = std::max(0.0, lockupEnthalpy - cellEnthalpy);
        const double crustFraction = std::clamp(enthalpyDeficit / stefanEnthalpyScale, 0.0, 1.0);
        const double stefanThickness = halfThickness * crustFraction;
        const double uncappedSolidSkin =
            std::sqrt(chillCrustBaseThickness * chillCrustBaseThickness + stefanThickness * stefanThickness);
        solidSkinThickness = std::min(halfThickness, uncappedSolidSkin);
        if (enthalpyDeficit > 0.0 && enthalpyDeficit < stefanEnthalpyScale && uncappedSolidSkin < halfThickness &&
            solidSkinThickness > 0.0) {
            const double enthalpyDerivative = specificHeat + latentHeat * liquidMassFractionDerivativePerKelvin;
            const double stefanDerivative = -(halfThickness / stefanEnthalpyScale) * enthalpyDerivative;
            solidSkinDerivative = (stefanThickness / solidSkinThickness) * stefanDerivative;
        }
    }

    // Shallow upper-crustal radiogenic heat radiates freely across the real Stefan conductive surface lid so
    // continental cratons stay cold and mechanically rigid, while deep cratonic tectosphere thermal blanketing acts
    // across the upper-mantle/lid interface in BuildConductanceNetwork (Jaupart & Mareschal 2011; Gurnis 1988;
    // Coltice et al. 2007).
    const double solidConductance = areaConductivity / solidSkinThickness;
    const double moltenConductance = areaConductivity / moltenSkin;
    const double solidConductanceDerivative = -(solidConductance / solidSkinThickness) * solidSkinDerivative;
    const double fluidMobility = rheology::computeSmoothFluidMobilityFactor(liquidMassFraction, percolationThreshold);
    double effectiveConductance = solidConductance;
    double conductanceDerivative = solidConductanceDerivative;
    if (fluidMobility >= 1.0) {
        effectiveConductance = std::max(solidConductance, moltenConductance);
        conductanceDerivative = 0.0;
    } else if (fluidMobility > 0.0) {
        const double fluidMobilityDerivative =
            rheology::computeSmoothFluidMobilityDerivative(liquidMassFraction, percolationThreshold);
        const double logConductanceRatio = std::log(std::max(1.0, moltenConductance / solidConductance));
        effectiveConductance = solidConductance * std::exp(fluidMobility * logConductanceRatio);
        conductanceDerivative = effectiveConductance *
                                (((1.0 - fluidMobility) / solidConductance) * solidConductanceDerivative +
                                 logConductanceRatio * fluidMobilityDerivative * liquidMassFractionDerivativePerKelvin);
    }

    const double rightHandSideWatts =
        effectiveConductance * cellTemperatureKelvin + solarPowerWatts + radiationCoefficient * spaceTemperatureFourth;
    if (!(rightHandSideWatts > 0.0)) {
        return SurfaceLidBalance{
            .skinTemperatureKelvin = 0.0,
            .emittedPowerWatts = -radiationCoefficient * spaceTemperatureFourth,
            .emittedPowerDerivativeWattsPerKelvin = 0.0,
            .effectiveLidConductanceWattsPerKelvin = effectiveConductance,
            .conductiveLidThicknessMeters = areaConductivity / effectiveConductance,
        };
    }

    double skinTemperature = std::min(std::sqrt(std::sqrt(rightHandSideWatts / radiationCoefficient)),
                                      rightHandSideWatts / effectiveConductance);
    for (int iteration = 0; iteration < 24; ++iteration) {
        const double skinSquared = skinTemperature * skinTemperature;
        const double skinCubed = skinSquared * skinTemperature;
        const double residual = radiationCoefficient * (skinSquared * skinSquared) +
                                effectiveConductance * skinTemperature - rightHandSideWatts;
        if (std::abs(residual) <= 1.0e-15 * rightHandSideWatts) {
            break;
        }
        const double slope = 4.0 * radiationCoefficient * skinCubed + effectiveConductance;
        const double step = residual / slope;
        skinTemperature = std::max(0.0, skinTemperature - step);
        if (std::abs(step) <= 1.0e-15 * std::max(skinTemperature, 1.0)) {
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
        .conductiveLidThicknessMeters = areaConductivity / effectiveConductance,
    };
}

} // namespace derivean::simulation::thermalEvolution
