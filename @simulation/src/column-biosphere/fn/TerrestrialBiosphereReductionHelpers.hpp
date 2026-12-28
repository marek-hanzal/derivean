#pragma once

#include "column-biosphere/constant/ColumnBiosphereConstants.hpp"
#include "column-biosphere/fn/EvolveColumnTerrestrialBiosphere.hpp"
#include "matter/fn/MaterialTotals.hpp"
#include "planet-columns/fn/DeterministicColumnChunks.hpp"

#include <algorithm>
#include <cstddef>
#include <span>

namespace derivean::simulation::columnBiosphere::detail {

struct FinalTerrestrialChunk {
    double vegetationCarbon = 0.0;
    double landSolidAngle = 0.0;
    double weightedSoilThickness = 0.0;
    double weightedBiomassDensity = 0.0;
    double vegetatedLandSolidAngle = 0.0;
};

inline void accumulateFinalTerrestrialSummaryForCell(const planetColumns::PlanetColumns& columns, std::size_t index,
                                                     double newMass, world::CompensatedSum& totalVegetationCarbonSum,
                                                     world::CompensatedSum& landSolidAngleSum,
                                                     world::CompensatedSum& weightedSoilSum,
                                                     world::CompensatedSum& weightedBiomassSum,
                                                     world::CompensatedSum& vegetatedLandSum) noexcept {
    world::accumulate(totalVegetationCarbonSum, newMass);
    if (!(columns.waterMassKilograms[index] > 0.0)) {
        const auto& grid = *columns.grid;
        const double solidAngle = grid.cellSolidAnglesSteradians[index];
        const double area = std::max(grid.cellAreasSquareMeters[index], 1.0);
        const double biomassDensity = newMass / area;
        world::accumulate(landSolidAngleSum, solidAngle);
        world::accumulate(weightedSoilSum, solidAngle * (columns.soilRegolithMassKilograms[index] /
                                                         (area * soilRegolithDensityKilogramsPerCubicMeter)));
        world::accumulate(weightedBiomassSum, solidAngle * biomassDensity);
        if (biomassDensity >= 0.05) {
            world::accumulate(vegetatedLandSum, solidAngle);
        }
    }
}

[[nodiscard]] inline TerrestrialEvolutionOutput reduceFinalTerrestrialChunks(
    std::span<const FinalTerrestrialChunk> finalChunks) noexcept {
    TerrestrialEvolutionOutput output{};
    world::CompensatedSum totalVegetationCarbon{}, totalLand{}, totalSoil{}, totalBiomass{}, totalVegetated{};
    for (const auto& chunk : finalChunks) {
        world::accumulate(totalVegetationCarbon, chunk.vegetationCarbon);
        world::accumulate(totalLand, chunk.landSolidAngle);
        world::accumulate(totalSoil, chunk.weightedSoilThickness);
        world::accumulate(totalBiomass, chunk.weightedBiomassDensity);
        world::accumulate(totalVegetated, chunk.vegetatedLandSolidAngle);
    }
    output.finalSpatialVegetationCarbonMassKilograms = std::max(0.0, world::combined(totalVegetationCarbon));
    const double landSolidAngle = world::combined(totalLand);
    if (landSolidAngle > 0.0) {
        output.meanLandSoilThicknessMeters = world::combined(totalSoil) / landSolidAngle;
        output.meanLandBiomassCarbonDensityKilogramsPerSquareMeter = world::combined(totalBiomass) / landSolidAngle;
        output.vegetatedLandFraction = std::clamp(world::combined(totalVegetated) / landSolidAngle, 0.0, 1.0);
    }
    return output;
}

} // namespace derivean::simulation::columnBiosphere::detail
