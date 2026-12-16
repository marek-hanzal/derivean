#include "crustal-surface/fn/PopulateThinShellInputs.hpp"

#include "gravity/constant/NewtonianGravitationalConstant.hpp"
#include "matter/fn/ColumnGeometry.hpp"
#include "matter/fn/MaterialTotals.hpp"
#include "vector/fn/Vector3DoubleOperations.hpp"
#include "work-queue/service/WorkQueue.hpp"

#include <algorithm>

namespace derivean::simulation::crustalSurface {
namespace {

constexpr double minimumThinShellThicknessMeters = 1000.0;

} // namespace

void populateThinShellInputs(const world::voronoiSphere::VoronoiSphereGrid& surfaceGrid,
                             const sphericalMultigrid::MantleToSurfaceGridMapping& mapping,
                             const world::MaterialFields& fields,
                             std::span<const thermodynamics::ThermodynamicState> states,
                             const SpeciesPropertyLookup& lookup, const MantleColumnCouplingInputs& mantleInputs,
                             const CrustalSurfaceState& workingState, ThinShellCellInputs& thinShellInputsOut,
                             std::vector<double>& upperMantleTemperaturesOut,
                             std::vector<double>& upperMantleDensitiesOut, std::vector<double>& dynamicTopographyOut,
                             core::WorkQueue* workQueue) {
    const auto& mantleGrid = *fields.grid;
    const std::uint32_t mantleColumnCount = mantleGrid.totalCellCount;
    const std::uint32_t layerCount = fields.radialLayerCount;
    const std::uint32_t upperMantleLayer = layerCount >= 2U ? (layerCount - 2U) : 0U;
    const double totalPlanetMass = world::componentMassKilograms(fields.components);
    constexpr double gravitationalConstant = gravity::newtonianGravitationalConstantCubicMetersPerKilogramSecondSquared;

    std::vector<double> columnMantleTemperatures(mantleColumnCount, 1500.0);
    std::vector<double> columnMantleDensities(mantleColumnCount, lookup.defaultMantleDensityKilogramsPerCubicMeter);
    std::vector<double> columnGravities(mantleColumnCount, 9.8);
    for (std::uint32_t columnIndex = 0U; columnIndex < mantleColumnCount; ++columnIndex) {
        const double radius = std::max(fields.surfaceRadiusMeters[columnIndex], 1.0);
        const std::uint32_t mantleCell = world::columnCellIndex(columnIndex, upperMantleLayer, layerCount);
        columnMantleTemperatures[columnIndex] = std::max(states[mantleCell].temperatureKelvin, 300.0);
        columnMantleDensities[columnIndex] = std::max(states[mantleCell].densityKilogramsPerCubicMeter, 1.0);
        columnGravities[columnIndex] = gravitationalConstant * totalPlanetMass / (radius * radius);
    }

    const std::uint32_t cellCount = surfaceGrid.totalCellCount;
    thinShellInputsOut.basalDragCoefficientsPascalSecondsPerMeter.assign(cellCount, 1.0);
    thinShellInputsOut.basalMantleVelocityEastMetersPerSecond.assign(cellCount, 0.0);
    thinShellInputsOut.basalMantleVelocityNorthMetersPerSecond.assign(cellCount, 0.0);
    thinShellInputsOut.lithosphereThicknessMeters.assign(cellCount, minimumThinShellThicknessMeters);
    thinShellInputsOut.intactCreepViscosityPascalSeconds.assign(cellCount, 1.0e21);
    thinShellInputsOut.intactYieldStressPascals.assign(cellCount, 1.0e7);
    thinShellInputsOut.asthenosphereViscosityPascalSeconds.assign(cellCount, 1.0e19);
    thinShellInputsOut.fluidMobilityFactors.assign(cellCount, 0.0);
    thinShellInputsOut.crustalThicknessMeters.assign(cellCount, 0.0);
    thinShellInputsOut.crustalDensityKilogramsPerCubicMeter.assign(cellCount,
                                                                   lookup.defaultMantleDensityKilogramsPerCubicMeter);
    thinShellInputsOut.upperMantleDensityKilogramsPerCubicMeter.assign(
        cellCount, lookup.defaultMantleDensityKilogramsPerCubicMeter);
    thinShellInputsOut.negativeBuoyancyMassPerSquareMeter.assign(cellCount, 0.0);
    thinShellInputsOut.surfaceElevationMeters.assign(cellCount, 0.0);
    thinShellInputsOut.surfaceGravityMetersPerSecondSquared.assign(cellCount, 9.8);
    thinShellInputsOut.midLithosphereTemperatureKelvin.assign(cellCount, 900.0);
    upperMantleTemperaturesOut.assign(cellCount, 1500.0);
    upperMantleDensitiesOut.assign(cellCount, lookup.defaultMantleDensityKilogramsPerCubicMeter);
    dynamicTopographyOut.assign(cellCount, 0.0);

    const auto populateRange = [&](std::uint32_t beginCell, std::uint32_t endCell) noexcept {
        for (std::uint32_t cellIndex = beginCell; cellIndex < endCell; ++cellIndex) {
            const auto& stencilColumns = mapping.barycentricMantleColumns[cellIndex];
            const auto& stencilWeights = mapping.barycentricMantleWeights[cellIndex];
            core::Vector3Double basalVelocity3D{};
            double asthenosphereViscosity = 0.0;
            double basalShearThickness = 0.0;
            double conductiveThickness = 0.0;
            double intactYield = 0.0;
            double intactCreep = 0.0;
            double fluidMobility = 0.0;
            double skinTemperature = 0.0;
            double mantleTemperature = 0.0;
            double mantleDensity = 0.0;
            double gravity = 0.0;

            for (std::size_t corner = 0U; corner < 3U; ++corner) {
                const std::uint32_t column = stencilColumns[corner];
                const double weight = stencilWeights[corner];
                basalVelocity3D = core::addVectors(
                    basalVelocity3D, core::scaleVector(mantleInputs.basalVelocitiesMetersPerSecond[column], weight));
                asthenosphereViscosity += weight * mantleInputs.upperMantleViscositiesPascalSeconds[column];
                basalShearThickness += weight * mantleInputs.basalShearThicknessesMeters[column];
                conductiveThickness += weight * mantleInputs.conductiveCrustThicknessesMeters[column];
                intactYield += weight * mantleInputs.intactYieldStressPascals[column];
                intactCreep += weight * mantleInputs.lithosphereCreepViscositiesPascalSeconds[column];
                fluidMobility += weight * mantleInputs.surfaceFluidMobilityFactors[column];
                skinTemperature += weight * mantleInputs.columnRadiatingSurfaceTemperaturesKelvin[column];
                mantleTemperature += weight * columnMantleTemperatures[column];
                mantleDensity += weight * columnMantleDensities[column];
                gravity += weight * columnGravities[column];
            }

            const auto& normal = surfaceGrid.cellDirections[cellIndex];
            const core::Vector3Double tangentBasalVelocity = core::projectOntoTangentPlane(basalVelocity3D, normal);
            thinShellInputsOut.basalMantleVelocityEastMetersPerSecond[cellIndex] =
                core::computeDotProduct(tangentBasalVelocity, surfaceGrid.cellEastTangents[cellIndex]);
            thinShellInputsOut.basalMantleVelocityNorthMetersPerSecond[cellIndex] =
                core::computeDotProduct(tangentBasalVelocity, surfaceGrid.cellNorthTangents[cellIndex]);

            const double safeAsthenosphereViscosity = std::max(asthenosphereViscosity, 1.0);
            const double safeShearThickness = std::max(basalShearThickness, 1000.0);
            thinShellInputsOut.asthenosphereViscosityPascalSeconds[cellIndex] = safeAsthenosphereViscosity;
            thinShellInputsOut.basalDragCoefficientsPascalSecondsPerMeter[cellIndex] =
                safeAsthenosphereViscosity / safeShearThickness;

            double crustalThickness = 0.0;
            double crustalMass = 0.0;
            for (std::uint32_t layerIndex = lowerCrustLayerIndex; layerIndex < crustalStratigraphyLayerCount;
                 ++layerIndex) {
                const double layerThickness =
                    std::max(static_cast<double>(workingState.layerThicknessMeters[layerIndex][cellIndex]), 0.0);
                crustalThickness += layerThickness;
                crustalMass += layerThickness *
                               computeLayerDensityKilogramsPerCubicMeter(workingState, lookup, layerIndex, cellIndex);
            }
            thinShellInputsOut.crustalThicknessMeters[cellIndex] = crustalThickness;
            thinShellInputsOut.crustalDensityKilogramsPerCubicMeter[cellIndex] =
                crustalThickness > 0.0 ? (crustalMass / crustalThickness) : mantleDensity;
            thinShellInputsOut.upperMantleDensityKilogramsPerCubicMeter[cellIndex] = mantleDensity;
            thinShellInputsOut.lithosphereThicknessMeters[cellIndex] =
                std::max({conductiveThickness, crustalThickness, minimumThinShellThicknessMeters});
            thinShellInputsOut.intactYieldStressPascals[cellIndex] = std::max(intactYield, 1.0e5);
            thinShellInputsOut.intactCreepViscosityPascalSeconds[cellIndex] =
                std::max(intactCreep, safeAsthenosphereViscosity);
            thinShellInputsOut.fluidMobilityFactors[cellIndex] = std::clamp(fluidMobility, 0.0, 1.0);
            thinShellInputsOut.negativeBuoyancyMassPerSquareMeter[cellIndex] =
                computeCellNegativeBuoyancyMassPerSquareMeter(workingState, lookup, cellIndex, mantleDensity);
            thinShellInputsOut.surfaceElevationMeters[cellIndex] =
                static_cast<double>(workingState.surfaceElevationMeters[cellIndex]);
            thinShellInputsOut.surfaceGravityMetersPerSecondSquared[cellIndex] = std::max(gravity, 0.1);
            thinShellInputsOut.midLithosphereTemperatureKelvin[cellIndex] = 0.5 * (skinTemperature + mantleTemperature);
            upperMantleTemperaturesOut[cellIndex] = mantleTemperature;
            upperMantleDensitiesOut[cellIndex] = mantleDensity;
            dynamicTopographyOut[cellIndex] = 0.0;
        }
    };

    constexpr std::uint32_t populateChunkSize = 2048U;
    if (workQueue != nullptr && cellCount >= 2U * populateChunkSize) {
        const std::size_t chunkCount =
            (static_cast<std::size_t>(cellCount) + populateChunkSize - 1U) / populateChunkSize;
        workQueue->runBatch(chunkCount, [&](std::size_t chunkIndex) noexcept {
            const std::uint32_t begin = static_cast<std::uint32_t>(chunkIndex * populateChunkSize);
            const std::uint32_t end =
                static_cast<std::uint32_t>(std::min<std::size_t>(begin + populateChunkSize, cellCount));
            populateRange(begin, end);
        });
    } else {
        populateRange(0U, cellCount);
    }
}

} // namespace derivean::simulation::crustalSurface
