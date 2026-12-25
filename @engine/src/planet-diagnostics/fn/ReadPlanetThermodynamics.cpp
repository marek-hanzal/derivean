#include "planet-diagnostics/fn/ReadPlanetThermodynamics.hpp"

#include "gravity/constant/NewtonianGravitationalConstant.hpp"
#include "matter/fn/MaterialTotals.hpp"
#include "planet-columns/constant/PlanetColumnConstants.hpp"
#include "planet-columns/fn/ColumnEnthalpy.hpp"
#include "planet-run/schema/Snapshot.hpp"

#include <algorithm>
#include <limits>

namespace derivean::engine::planetDiagnostics::detail {

std::expected<PlanetThermodynamics, std::string_view> readPlanetThermodynamics(const planetRun::Snapshot& snapshot,
                                                                               double totalMassKilograms) {
    const auto* columns = snapshot.columns();
    if (columns == nullptr || columns->columnCount() == 0U || !(totalMassKilograms > 0.0)) {
        return std::unexpected("No committed planet column thermodynamics");
    }

    using namespace simulation::planetColumns;
    const double surfaceGravity = std::max(columns->parameters.surfaceGravityMetersPerSecondSquared, 0.0);
    const double surfacePressurePascals =
        columns->parameters.enableAtmosphere ? std::max(0.0, columns->atmosphere.surfacePressurePascals) : 0.0;
    const double referenceRadiusMeters = std::max(columns->parameters.referenceRadiusMeters, 1.0);
    const double coreRadiusMeters = std::clamp(columns->core.radiusMeters, 0.0, referenceRadiusMeters);
    const double mantleThicknessMeters = std::max(0.0, referenceRadiusMeters - coreRadiusMeters);
    const double coreMantleBoundaryPressurePascals =
        surfacePressurePascals +
        meanCompressedSilicateDensityKilogramsPerCubicMeter * surfaceGravity * mantleThicknessMeters;
    const double coreBoundaryGravity =
        coreRadiusMeters > 1.0
            ? (simulation::gravity::newtonianGravitationalConstantCubicMetersPerKilogramSecondSquared *
               columns->core.massKilograms / (coreRadiusMeters * coreRadiusMeters))
            : 0.0;
    const double coreSelfGravityIncrementPascals =
        0.5 * meanCompressedCoreDensityKilogramsPerCubicMeter * coreBoundaryGravity * coreRadiusMeters;
    const double centralPressurePascals = coreMantleBoundaryPressurePascals + coreSelfGravityIncrementPascals;
    const double coreMeanPressurePascals = coreMantleBoundaryPressurePascals + 0.4 * coreSelfGravityIncrementPascals;
    const double outerRadiusCubed = referenceRadiusMeters * referenceRadiusMeters * referenceRadiusMeters;
    const double coreRadiusCubed = coreRadiusMeters * coreRadiusMeters * coreRadiusMeters;
    const double mantleShellVolumeDenominator = std::max(outerRadiusCubed - coreRadiusCubed, 1.0);
    const double mantleMeanRadiusMeters =
        0.75 * ((outerRadiusCubed * referenceRadiusMeters) - (coreRadiusCubed * coreRadiusMeters)) /
        mantleShellVolumeDenominator;
    const double mantleMeanPressurePascals =
        surfacePressurePascals + meanCompressedSilicateDensityKilogramsPerCubicMeter * surfaceGravity *
                                     std::max(0.0, referenceRadiusMeters - mantleMeanRadiusMeters);

    double minimumTemperature = columns->core.temperatureKelvin;
    double maximumTemperature = columns->core.temperatureKelvin;
    world::CompensatedSum weightedTemperature{};
    world::CompensatedSum weightedPressure{};
    world::CompensatedSum liquidMass{};
    world::CompensatedSum weightedSurfaceTemperature{};
    world::CompensatedSum weightedMantleTemperature{};
    world::CompensatedSum totalSolidAngle{};
    world::accumulate(weightedTemperature, columns->core.massKilograms * columns->core.temperatureKelvin);
    world::accumulate(weightedPressure, columns->core.massKilograms * coreMeanPressurePascals);

    const auto& solidAngles = columns->grid->cellSolidAnglesSteradians;
    const auto& cellAreas = columns->grid->cellAreasSquareMeters;
    const std::uint32_t count = columns->columnCount();
    for (std::uint32_t columnIndex = 0U; columnIndex < count; ++columnIndex) {
        const double mantleMass = columns->mantleMassKilograms[columnIndex];
        const double crustMass = columns->basaltMassKilograms[columnIndex] + columns->felsicMassKilograms[columnIndex] +
                                 columns->surfaceIronMassKilograms[columnIndex];
        const double waterMass = columns->waterMassKilograms[columnIndex];
        const double vegetationCarbonMass = columnIndex < columns->vegetationCarbonMassKilograms.size()
                                                ? std::max(0.0, columns->vegetationCarbonMassKilograms[columnIndex])
                                                : 0.0;
        const double mantleTemperature = columns->mantleTemperatureKelvin[columnIndex];
        const double crustTemperature = columns->crustTemperatureKelvin[columnIndex];
        const double surfaceTemperature = columns->surfaceTemperatureKelvin[columnIndex];
        minimumTemperature = std::min({minimumTemperature, mantleTemperature, crustTemperature, surfaceTemperature});
        maximumTemperature = std::max({maximumTemperature, mantleTemperature, crustTemperature, surfaceTemperature});
        world::accumulate(weightedTemperature, mantleMass * mantleTemperature + crustMass * crustTemperature +
                                                   (waterMass + vegetationCarbonMass) * surfaceTemperature);
        const double cellArea = std::max(cellAreas[columnIndex], 1.0);
        const double crustMidpointPressure = surfacePressurePascals + 0.5 * (crustMass / cellArea) * surfaceGravity;
        const double waterMidpointPressure = surfacePressurePascals + 0.5 * (waterMass / cellArea) * surfaceGravity;
        world::accumulate(weightedPressure, mantleMass * mantleMeanPressurePascals + crustMass * crustMidpointPressure +
                                                waterMass * waterMidpointPressure +
                                                vegetationCarbonMass * surfacePressurePascals);
        const double crustLiquidFraction = std::clamp(columns->surfaceLiquidFraction[columnIndex], 0.0, 1.0);
        const double mantleLiquidFraction =
            mantleMass > 0.0
                ? invertMantleSpecificEnthalpy(columns->mantleInternalEnergyJoules[columnIndex] / mantleMass)
                      .liquidFraction
                : 0.0;
        world::accumulate(liquidMass, crustMass * crustLiquidFraction + mantleMass * mantleLiquidFraction);
        const double solidAngle = solidAngles[columnIndex];
        world::accumulate(weightedSurfaceTemperature, solidAngle * surfaceTemperature);
        world::accumulate(weightedMantleTemperature, solidAngle * mantleTemperature);
        world::accumulate(totalSolidAngle, solidAngle);
    }

    const double solidAngleTotal = world::combined(totalSolidAngle);
    const double meanSurfaceTemperature =
        solidAngleTotal > 0.0 ? (world::combined(weightedSurfaceTemperature) / solidAngleTotal) : 0.0;
    const double meanMantleTemperature =
        solidAngleTotal > 0.0 ? (world::combined(weightedMantleTemperature) / solidAngleTotal) : 0.0;
    const auto& atmosphere = columns->atmosphere;
    const double mantleVolatileMass = atmosphere.mantleWaterMassKilograms +
                                      atmosphere.mantleCarbonDioxideMassKilograms +
                                      atmosphere.mantleNitrogenMassKilograms;
    const double surfaceVolatileAndGasMass =
        atmosphere.crustCarbonateCarbonDioxideMassKilograms + atmosphere.buriedOrganicCarbonMassKilograms +
        atmosphere.crustalOxidizedOxygenMassKilograms + atmosphere.condensedSurfaceWaterMassKilograms +
        atmosphere.totalAtmosphericGasMassKilograms();
    world::accumulate(weightedTemperature,
                      mantleVolatileMass * meanMantleTemperature + surfaceVolatileAndGasMass * meanSurfaceTemperature);
    world::accumulate(weightedPressure,
                      mantleVolatileMass * mantleMeanPressurePascals +
                          (atmosphere.crustCarbonateCarbonDioxideMassKilograms +
                           atmosphere.buriedOrganicCarbonMassKilograms + atmosphere.crustalOxidizedOxygenMassKilograms +
                           atmosphere.condensedSurfaceWaterMassKilograms) *
                              surfacePressurePascals +
                          atmosphere.totalAtmosphericGasMassKilograms() * (0.5 * surfacePressurePascals));

    const double totalLiquidMass = world::combined(liquidMass);
    return PlanetThermodynamics{
        .temperatureKelvin =
            MassWeightedRange{
                .minimum = minimumTemperature,
                .maximum = maximumTemperature,
                .massWeightedMean = world::combined(weightedTemperature) / totalMassKilograms,
            },
        .pressurePascals =
            MassWeightedRange{
                .minimum = surfacePressurePascals,
                .maximum = std::max(surfacePressurePascals, centralPressurePascals),
                .massWeightedMean =
                    std::clamp(world::combined(weightedPressure) / totalMassKilograms, surfacePressurePascals,
                               std::max(surfacePressurePascals, centralPressurePascals)),
            },
        .liquidMassKilograms = totalLiquidMass,
        .coveredMassKilograms = totalMassKilograms,
        .liquidMassFraction = std::clamp(totalLiquidMass / totalMassKilograms, 0.0, 1.0),
    };
}

} // namespace derivean::engine::planetDiagnostics::detail
