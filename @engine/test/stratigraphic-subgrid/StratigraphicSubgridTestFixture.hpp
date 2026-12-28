#pragma once

#include "column-stratigraphy/fn/ColumnStratigraphyAccess.hpp"
#include "planet-columns/schema/PlanetColumns.hpp"
#include "voronoi-sphere/fn/BuildVoronoiSphereGrid.hpp"

#include <cstdint>

namespace derivean::engine::test::detail {

[[nodiscard]] inline simulation::planetColumns::PlanetColumns buildMultiHorizonStratifiedColumnsFixture(
    std::uint32_t subdivisionLevel = 4U) {
    using namespace derivean::simulation::columnStratigraphy;
    using namespace derivean::simulation::planetColumns;
    constexpr double earthRadiusMeters = 6'371'000.0;
    auto grid =
        world::voronoiSphere::acquireSharedVoronoiSphereGridForSubdivisionLevel(subdivisionLevel, earthRadiusMeters);
    const std::uint32_t cellCount = grid->totalCellCount;

    PlanetColumns columns{};
    columns.revision = 7U;
    columns.grid = grid;
    columns.parameters.seed = 1337U;
    columns.parameters.subdivisionLevel = subdivisionLevel;
    columns.parameters.referenceRadiusMeters = earthRadiusMeters;
    columns.parameters.surfaceGravityMetersPerSecondSquared = 9.80665;
    columns.elevationMeters.assign(cellCount, 600.0);
    columns.surfaceTemperatureKelvin.assign(cellCount, 286.0);
    columns.crustTemperatureKelvin.assign(cellCount, 420.0);
    columns.surfaceLiquidFraction.assign(cellCount, 0.0);
    columns.brittleDamage.assign(cellCount, 0.45);
    columns.strainRatePerSecond.assign(cellCount, 1.2e-15);
    columns.crustalTotalThicknessMeters.assign(cellCount, 35'000.0);
    columns.lithosphereThicknessMeters.assign(cellCount, 90'000.0);
    columns.lithosphereFabric.assign(cellCount, 0.70);
    columns.maficVolcanicEdificeThicknessMeters.assign(cellCount, 120.0);
    columns.felsicVolcanicEdificeThicknessMeters.assign(cellCount, 0.0);
    columns.impactCraters.cellMaterialOriginX.resize(cellCount);
    columns.impactCraters.cellMaterialOriginY.resize(cellCount);
    columns.impactCraters.cellMaterialOriginZ.resize(cellCount);

    initializeColumnStratigraphyState(columns.stratigraphy, cellCount, 5U);
    for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        const auto& direction = grid->cellDirections[cellIndex];
        columns.elevationMeters[cellIndex] = 450.0 + 350.0 * direction.coordinateY + 180.0 * direction.coordinateX;
        columns.impactCraters.cellMaterialOriginX[cellIndex] = static_cast<float>(direction.coordinateX);
        columns.impactCraters.cellMaterialOriginY[cellIndex] = static_cast<float>(direction.coordinateY);
        columns.impactCraters.cellMaterialOriginZ[cellIndex] = static_cast<float>(direction.coordinateZ);

        columns.stratigraphy.activeUnitCount[cellIndex] = 5U;
        writeStratigraphicHorizonUnit(columns.stratigraphy, cellIndex, 0U,
                                      StratigraphicHorizonUnit{
                                          .maficSilicateMassPerAreaKilogramsPerSquareMeter = 4.2e6,
                                          .felsicSilicateMassPerAreaKilogramsPerSquareMeter = 1.8e6,
                                          .poreFluidMassPerAreaKilogramsPerSquareMeter = 1.2e3,
                                          .porosityFraction = 0.02F,
                                          .cementationFraction = 0.95F,
                                          .depositionTimeGigayears = 0.5F,
                                          .causalHistoryEventIdentifier = 101U,
                                      });
        writeStratigraphicHorizonUnit(columns.stratigraphy, cellIndex, 1U,
                                      StratigraphicHorizonUnit{
                                          .maficSilicateMassPerAreaKilogramsPerSquareMeter = 2.0e5,
                                          .felsicSilicateMassPerAreaKilogramsPerSquareMeter = 6.0e5,
                                          .fineClasticMassPerAreaKilogramsPerSquareMeter = 5.0e5,
                                          .poreFluidMassPerAreaKilogramsPerSquareMeter = 8.0e3,
                                          .porosityFraction = 0.05F,
                                          .cementationFraction = 0.72F,
                                          .depositionLocalizationFraction = 0.35F,
                                          .transportSourceAzimuthRadians = 0.65F,
                                          .depositionTimeGigayears = 1.4F,
                                          .causalHistoryEventIdentifier = 102U,
                                      });
        writeStratigraphicHorizonUnit(columns.stratigraphy, cellIndex, 2U,
                                      StratigraphicHorizonUnit{
                                          .maficSilicateMassPerAreaKilogramsPerSquareMeter = 1.5e5,
                                          .felsicSilicateMassPerAreaKilogramsPerSquareMeter = 4.5e5,
                                          .coarseClasticMassPerAreaKilogramsPerSquareMeter = 4.2e5,
                                          .fineClasticMassPerAreaKilogramsPerSquareMeter = 0.8e5,
                                          .poreFluidMassPerAreaKilogramsPerSquareMeter = 4.5e4,
                                          .dissolvedCarbonateSoluteFraction = 0.12F,
                                          .dissolvedSilicaAndIronSoluteFraction = 0.08F,
                                          .dissolvedHaliteSaltsSoluteFraction = 0.04F,
                                          .porosityFraction = 0.26F,
                                          .cementationFraction = 0.30F,
                                          .brittleDamageFraction = 0.15F,
                                          .depositionLocalizationFraction = 0.50F,
                                          .transportSourceAzimuthRadians = 1.20F,
                                          .basalUnconformitySharpness = 1.0F,
                                          .depositionTimeGigayears = 2.2F,
                                          .causalHistoryEventIdentifier = 103U,
                                      });
        writeStratigraphicHorizonUnit(columns.stratigraphy, cellIndex, 3U,
                                      StratigraphicHorizonUnit{
                                          .maficSilicateMassPerAreaKilogramsPerSquareMeter = 4.0e4,
                                          .felsicSilicateMassPerAreaKilogramsPerSquareMeter = 6.0e4,
                                          .coarseClasticMassPerAreaKilogramsPerSquareMeter = 4.0e4,
                                          .carbonateCarbonDioxideMassPerAreaKilogramsPerSquareMeter = 9.0e4,
                                          .evaporiteMassPerAreaKilogramsPerSquareMeter = 2.5e4,
                                          .surfaceIronMassPerAreaKilogramsPerSquareMeter = 1.5e4,
                                          .poreFluidMassPerAreaKilogramsPerSquareMeter = 1.4e4,
                                          .porosityFraction = 0.14F,
                                          .cementationFraction = 0.65F,
                                          .depositionLocalizationFraction = 0.60F,
                                          .depositionTimeGigayears = 3.1F,
                                          .causalHistoryEventIdentifier = 104U,
                                      });
        writeStratigraphicHorizonUnit(columns.stratigraphy, cellIndex, 4U,
                                      StratigraphicHorizonUnit{
                                          .maficSilicateMassPerAreaKilogramsPerSquareMeter = 1.8e5,
                                          .felsicSilicateMassPerAreaKilogramsPerSquareMeter = 3.2e5,
                                          .coarseClasticMassPerAreaKilogramsPerSquareMeter = 1.2e5,
                                          .poreFluidMassPerAreaKilogramsPerSquareMeter = 6.0e3,
                                          .porosityFraction = 0.08F,
                                          .cementationFraction = 0.88F,
                                          .depositionLocalizationFraction = 0.75F,
                                          .depositionTimeGigayears = 3.8F,
                                          .causalHistoryEventIdentifier = 105U,
                                      });
    }
    return columns;
}

} // namespace derivean::engine::test::detail
