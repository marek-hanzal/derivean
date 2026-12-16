#include "mantle-convection/fn/EvaluateConvectionBuoyancy.hpp"

#include "matter/fn/ColumnGeometry.hpp"
#include "matter/fn/MaterialFields.hpp"
#include "matter/fn/MaterialTotals.hpp"
#include "thermodynamics/fn/ComponentLaws.hpp"
#include "work-queue/service/WorkQueue.hpp"

#include <algorithm>
#include <cmath>
#include <vector>

namespace derivean::simulation::mantleConvection {

void computeEnclosedRadialShellMasses(const world::MaterialFields& fields, std::vector<double>& shellMassesOut,
                                      std::vector<double>& enclosedMassBelowLayerOut) {
    const std::uint32_t columnCount = fields.grid->totalCellCount;
    const std::uint32_t radialLayerCount = fields.radialLayerCount;
    shellMassesOut.assign(radialLayerCount, 0.0);
    enclosedMassBelowLayerOut.assign(static_cast<std::size_t>(radialLayerCount) + 1U, 0.0);
    world::CompensatedSum runningEnclosedMass{};
    for (const auto& entry : world::componentsAt(fields, 0U)) {
        world::accumulate(runningEnclosedMass, entry.kilograms);
    }
    enclosedMassBelowLayerOut[0] = world::combined(runningEnclosedMass);
    for (std::uint32_t layerIndex = 0U; layerIndex < radialLayerCount; ++layerIndex) {
        world::CompensatedSum layerMassSum{};
        for (std::uint32_t columnIndex = 0U; columnIndex < columnCount; ++columnIndex) {
            const std::uint32_t cellIndex = world::columnCellIndex(columnIndex, layerIndex, radialLayerCount);
            const double cellMass = world::componentMassKilograms(world::componentsAt(fields, cellIndex));
            world::accumulate(layerMassSum, cellMass);
            world::accumulate(runningEnclosedMass, cellMass);
        }
        shellMassesOut[layerIndex] = world::combined(layerMassSum);
        enclosedMassBelowLayerOut[static_cast<std::size_t>(layerIndex) + 1U] = world::combined(runningEnclosedMass);
    }
}

CellThermalTransportProfiles computeCellThermalTransportProfiles(
    std::span<const thermodynamics::ThermodynamicState> states, std::span<const thermodynamics::ComponentLaw> laws,
    core::WorkQueue* workQueue) {
    const std::size_t totalCells = states.size();
    CellThermalTransportProfiles profiles{
        .thermalExpansionsPerKelvin = std::vector<double>(totalCells, 3.0e-5),
        .thermalDiffusivitiesSquareMetersPerSecond = std::vector<double>(totalCells, 1.0e-6),
    };
    const auto computeRange = [&](std::size_t beginCell, std::size_t endCell) noexcept {
        for (std::size_t cellIndex = beginCell; cellIndex < endCell; ++cellIndex) {
            double volumeSum = 0.0;
            double expansionSum = 0.0;
            double conductivitySum = 0.0;
            double volumetricHeatCapacitySum = 0.0;
            for (const auto& phase : states[cellIndex].components) {
                const auto* equation = thermodynamics::findMaterialEquationOfState(laws, phase.component);
                const double speciesVolume = phase.solidVolumeCubicMeters + phase.liquidVolumeCubicMeters;
                if (equation == nullptr || !(speciesVolume > 0.0)) {
                    continue;
                }
                const double speciesMass = phase.solidMassKilograms + phase.liquidMassKilograms;
                volumeSum += speciesVolume;
                expansionSum += speciesVolume * equation->thermalExpansionCoefficientPerKelvin;
                conductivitySum += speciesVolume * equation->thermalConductivityWattsPerMeterKelvin;
                volumetricHeatCapacitySum += speciesMass * equation->specificHeatCapacityJoulesPerKilogramKelvin;
            }
            if (volumeSum > 0.0) {
                if (expansionSum > 0.0) {
                    profiles.thermalExpansionsPerKelvin[cellIndex] = expansionSum / volumeSum;
                }
                if (conductivitySum > 0.0 && volumetricHeatCapacitySum > 0.0) {
                    profiles.thermalDiffusivitiesSquareMetersPerSecond[cellIndex] =
                        conductivitySum / volumetricHeatCapacitySum;
                }
            }
        }
    };
    constexpr std::size_t profileChunkSize = 4096U;
    if (workQueue != nullptr && totalCells >= 2U * profileChunkSize) {
        const std::size_t chunkCount = (totalCells + profileChunkSize - 1U) / profileChunkSize;
        workQueue->runBatch(chunkCount, [&](std::size_t chunkIndex) noexcept {
            const std::size_t begin = chunkIndex * profileChunkSize;
            const std::size_t end = std::min(begin + profileChunkSize, totalCells);
            computeRange(begin, end);
        });
    } else {
        computeRange(0U, totalCells);
    }
    return profiles;
}

double computeFacePermeabilityScaleSquareMeters(double maximumPlumeDiameterMeters, double radialSpanMeters,
                                                double referenceDensity, double localGravity,
                                                double thermalExpansionPerKelvin,
                                                double thermalDiffusivitySquareMetersPerSecond,
                                                double faceViscosityPascalSeconds,
                                                double stokesDragCoefficient) noexcept {
    double plumeDiameter = maximumPlumeDiameterMeters;
    if (referenceDensity > 0.0 && localGravity > 0.0 && thermalExpansionPerKelvin > 0.0 &&
        thermalDiffusivitySquareMetersPerSecond > 0.0 && faceViscosityPascalSeconds > 0.0 && radialSpanMeters > 0.0) {
        const double localRayleighNumber = (referenceDensity * localGravity * thermalExpansionPerKelvin *
                                            defaultBoundaryLayerReferenceTemperatureContrastKelvin * radialSpanMeters *
                                            radialSpanMeters * radialSpanMeters) /
                                           (thermalDiffusivitySquareMetersPerSecond * faceViscosityPascalSeconds);
        if (localRayleighNumber > criticalRayleighNumberRigidBoundaries) {
            const double boundaryLayerDiameter =
                2.0 * radialSpanMeters * std::cbrt(criticalRayleighNumberRigidBoundaries / localRayleighNumber);
            plumeDiameter = std::min(maximumPlumeDiameterMeters, boundaryLayerDiameter);
        }
    }
    return (plumeDiameter * plumeDiameter) / stokesDragCoefficient;
}

} // namespace derivean::simulation::mantleConvection
