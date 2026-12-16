#include "crustal-tectonics/fn/ApplyVolcanicAscent.hpp"

#include "crustal-tectonics/fn/AdvanceVolcanicColumn.hpp"
#include "crustal-tectonics/fn/UpdateMorphologyMemory.hpp"
#include "matter/fn/ColumnGeometry.hpp"
#include "matter/fn/MaterialFields.hpp"
#include "matter/fn/MaterialTotals.hpp"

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

    world::CompensatedSum totalEruptedMassSum{};
    world::CompensatedSum energyResidualSum{};
    world::CompensatedSum clippedVolumeSum{};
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
        const double drivingStress = column < stressField.unconstrainedViscousStressPascals.size()
                                         ? stressField.unconstrainedViscousStressPascals[column]
                                         : stressField.columns[column].deviatoricStressPascals;
        const double sourceViscosity = column < stressField.upperMantleViscositiesPascalSeconds.size()
                                           ? stressField.upperMantleViscositiesPascalSeconds[column]
                                           : 0.0;
        const double accumulatedStrain =
            column < stressField.accumulatedPlasticStrains.size() ? stressField.accumulatedPlasticStrains[column] : 0.0;
        const double ambientSurfaceSkinTemperature = (column < stressField.surfaceSkinTemperaturesKelvin.size() &&
                                                      stressField.surfaceSkinTemperaturesKelvin[column] > 0.0)
                                                         ? stressField.surfaceSkinTemperaturesKelvin[column]
                                                         : states[surfaceCell].temperatureKelvin;

        const double conductiveCrustThickness = column < stressField.conductiveCrustThicknessesMeters.size()
                                                    ? stressField.conductiveCrustThicknessesMeters[column]
                                                    : 0.0;
        const double peakStrength = (column < stressField.peakLithosphericStrengthsPascals.size() &&
                                     stressField.peakLithosphericStrengthsPascals[column] > 0.0)
                                        ? stressField.peakLithosphericStrengthsPascals[column]
                                        : stressField.columns[column].yieldStressPascals;

        // 100% local physical conduit eruption: zero global temperature statistics, zero global mean-volume fences.
        VolcanicColumnOutcome outcome{};
        if (surfaceFluidMobility < 0.5) {
            const VolcanicColumnContext columnContext{
                .columnIndex = column,
                .surfaceCellIndex = surfaceCell,
                .primarySourceCellIndex = world::columnCellIndex(column, upperMantleLayer, radialLayerCount),
                .radialUpwellingSpeedMetersPerSecond = upperMantleRadialVelocitiesMetersPerSecond[column],
                .sourceViscosityPascalSeconds = sourceViscosity,
                .drivingStressPascals = drivingStress,
                .conductiveCrustThicknessMeters = conductiveCrustThickness,
                .surfaceSolidFraction = std::clamp(1.0 - surfaceFluidMobility, 0.0, 1.0),
                .peakLithosphericStrengthPascals = peakStrength,
                .cohesionPascals = std::max(stressField.surfaceCohesionPascals[column], 1.0e5),
                .accumulatedPlasticStrain = accumulatedStrain,
                .totalPlanetMassKilograms = totalPlanetMass,
                .durationSeconds = durationSeconds,
            };
            outcome =
                advanceVolcanicColumn(fields, states, laws, stressField.columns[column], columnContext, configuration);
        }

        if (trackMorphology) {
            updateVolcanicColumnMorphology(morphologyMemory->columns[column], grid.cellDirections[column], surfaceArea,
                                           ambientSurfaceSkinTemperature, surfaceFluidMobility,
                                           outcome.massTransferred ? outcome.eruptedVolumeCubicMeters : 0.0,
                                           outcome.eruptedMagmaTemperatureKelvin, durationSeconds,
                                           outcome.remainingCoolingDurationSeconds);
        }
        world::accumulate(clippedVolumeSum, outcome.clippedVolumeCubicMeters);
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
        .clippedVolcanicVolumeCubicMeters = world::combined(clippedVolumeSum),
        .activeVolcanicColumnCount = activeVolcanicColumns,
        .massTransferred = anyMassTransferred,
    };
}

} // namespace derivean::simulation::crustalTectonics
