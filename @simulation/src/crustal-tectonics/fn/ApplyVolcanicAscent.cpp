#include "crustal-tectonics/fn/ApplyVolcanicAscent.hpp"

#include "crustal-tectonics/fn/AdvanceVolcanicColumn.hpp"
#include "crustal-tectonics/fn/UpdateMorphologyMemory.hpp"
#include "matter/fn/ColumnGeometry.hpp"
#include "matter/fn/MaterialFields.hpp"
#include "matter/fn/MaterialTotals.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>

namespace derivean::simulation::crustalTectonics {

std::expected<VolcanicAscentSummary, std::string> applyVolcanicAscent(
    world::MaterialFields& fields, std::span<const thermodynamics::ThermodynamicState> states,
    std::span<const thermodynamics::ComponentLaw> laws,
    std::span<const double> upperMantleRadialVelocitiesMetersPerSecond, LithosphericStressField& stressField,
    double durationSeconds, const CrustalTectonicsConfiguration& configuration, std::stop_token cancellation,
    PlanetaryMorphologyMemory* morphologyMemory) {
    const std::uint32_t radialLayerCount = fields.radialLayerCount;
    if (radialLayerCount < 2U || !(durationSeconds > 0.0) || !std::isfinite(durationSeconds)) {
        return VolcanicAscentSummary{};
    }

    const auto& grid = *fields.grid;
    const std::uint32_t columnCount = grid.totalCellCount;
    const std::uint32_t upperMantleLayer = radialLayerCount - 2U;
    const double totalPlanetMass = world::componentMassKilograms(fields.components);

    world::CompensatedSum temperatureSum{};
    world::CompensatedSum volumeSum{};
    world::CompensatedSum surfaceVolumeSum{};
    for (std::uint32_t column = 0U; column < columnCount; ++column) {
        const std::uint32_t mantleCell = world::columnCellIndex(column, upperMantleLayer, radialLayerCount);
        const double cellVolume = fields.volumeCubicMeters[mantleCell];
        world::accumulate(temperatureSum, cellVolume * states[mantleCell].temperatureKelvin);
        world::accumulate(volumeSum, cellVolume);
        world::accumulate(surfaceVolumeSum,
                          fields.volumeCubicMeters[world::surfaceCellIndex(column, radialLayerCount)]);
    }
    const double meanSurfaceVolume =
        columnCount > 0U ? (world::combined(surfaceVolumeSum) / static_cast<double>(columnCount)) : 0.0;
    const double totalUpperMantleVolume = world::combined(volumeSum);
    const double meanUpperMantleVolume =
        columnCount > 0U ? (totalUpperMantleVolume / static_cast<double>(columnCount)) : 0.0;
    const double meanUpperMantleTemperature =
        totalUpperMantleVolume > 0.0 ? (world::combined(temperatureSum) / totalUpperMantleVolume) : 0.0;

    world::CompensatedSum varianceSum{};
    for (std::uint32_t column = 0U; column < columnCount; ++column) {
        const std::uint32_t mantleCell = world::columnCellIndex(column, upperMantleLayer, radialLayerCount);
        const double difference = states[mantleCell].temperatureKelvin - meanUpperMantleTemperature;
        world::accumulate(varianceSum, fields.volumeCubicMeters[mantleCell] * difference * difference);
    }
    const double standardDeviationTemperature =
        totalUpperMantleVolume > 0.0 ? std::sqrt(std::max(0.0, world::combined(varianceSum) / totalUpperMantleVolume))
                                     : 0.0;

    world::CompensatedSum totalEruptedMassSum{};
    world::CompensatedSum energyResidualSum{};
    std::uint32_t activeVolcanicColumns = 0U;
    bool anyMassTransferred = false;

    const bool trackMorphology = morphologyMemory != nullptr && morphologyMemory->columns.size() == columnCount;
    for (std::uint32_t column = 0U; column < columnCount; ++column) {
        if (cancellation.stop_requested()) {
            return std::unexpected("Volcanic magma ascent cancelled");
        }
        const std::uint32_t surfaceCell = world::surfaceCellIndex(column, radialLayerCount);
        const double surfaceArea = world::radialFaceAreaSquareMeters(grid.cellSolidAnglesSteradians[column],
                                                                     fields.surfaceRadiusMeters[column]);
        const double surfaceFluidMobility = stressField.surfaceFluidMobilityFactors[column];
        // Level of neutral buoyancy and isostatic edifice bounds prevent runaway volcanic towers or source depletion.
        VolcanicColumnOutcome outcome{};
        if (surfaceFluidMobility < 0.5 && fields.volumeCubicMeters[surfaceCell] >= 0.45 * meanSurfaceVolume &&
            fields.volumeCubicMeters[surfaceCell] <= 1.35 * meanSurfaceVolume) {
            const VolcanicColumnContext columnContext{
                .columnIndex = column,
                .surfaceCellIndex = surfaceCell,
                .primarySourceCellIndex = world::columnCellIndex(column, upperMantleLayer, radialLayerCount),
                .radialUpwellingSpeedMetersPerSecond = upperMantleRadialVelocitiesMetersPerSecond[column],
                .meanUpperMantleTemperatureKelvin = meanUpperMantleTemperature,
                .standardDeviationTemperatureKelvin = standardDeviationTemperature,
                .cohesionPascals = std::max(stressField.surfaceCohesionPascals[column], 1.0e5),
                .meanSurfaceVolumeCubicMeters = meanSurfaceVolume,
                .meanUpperMantleVolumeCubicMeters = meanUpperMantleVolume,
                .totalPlanetMassKilograms = totalPlanetMass,
                .durationSeconds = durationSeconds,
            };
            outcome =
                advanceVolcanicColumn(fields, states, laws, stressField.columns[column], columnContext, configuration);
        }

        if (trackMorphology) {
            updateVolcanicColumnMorphology(morphologyMemory->columns[column], grid.cellDirections[column], surfaceArea,
                                           states[surfaceCell].temperatureKelvin, surfaceFluidMobility,
                                           outcome.massTransferred ? outcome.eruptedVolumeCubicMeters : 0.0,
                                           outcome.eruptedMagmaTemperatureKelvin, durationSeconds);
        }
        if (!outcome.massTransferred) {
            continue;
        }

        world::accumulate(energyResidualSum, outcome.energyResidualJoules);
        world::accumulate(totalEruptedMassSum, outcome.eruptedMassKilograms);
        stressField.columns[column].volcanicEruptionRateMetersPerSecond =
            surfaceArea > 0.0 ? (outcome.eruptedVolumeCubicMeters / (surfaceArea * durationSeconds)) : 0.0;
        ++activeVolcanicColumns;
        anyMassTransferred = true;
    }

    return VolcanicAscentSummary{
        .eruptedVolcanicMassKilograms = world::combined(totalEruptedMassSum),
        .advectionEnergyResidualJoules = world::combined(energyResidualSum),
        .activeVolcanicColumnCount = activeVolcanicColumns,
        .massTransferred = anyMassTransferred,
    };
}

} // namespace derivean::simulation::crustalTectonics
