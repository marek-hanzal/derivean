#include "terrain-archetypes/fn/BuildWorldArchetypeContext.hpp"

#include "planet-columns/constant/PlanetColumnConstants.hpp"
#include "planet-columns/fn/CrustalLithologyTransferHelpers.hpp"
#include "surface-relief/fn/SurfaceAccessibleMeltFraction.hpp"
#include "terrain-archetypes/constant/ArchetypeConstants.hpp"
#include "terrain-archetypes/fn/InternalArchetypeMath.hpp"
#include "terrain-archetypes/fn/InternalColumnProvenanceHelpers.hpp"
#include "terrain-archetypes/fn/InternalSeaLevelReference.hpp"
#include "vector/fn/SphericalGeometry.hpp"
#include "vector/fn/Vector3DoubleOperations.hpp"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <span>

namespace derivean::engine::terrainArchetypes {
namespace {

[[nodiscard]] double computeColumnLocalSlopeGradient(const world::voronoiSphere::VoronoiSphereGrid& grid,
                                                     std::span<const double> elevationsMeters,
                                                     std::uint32_t columnIndex, double planetRadiusMeters) noexcept {
    if (columnIndex >= elevationsMeters.size() || columnIndex >= grid.cellPolygonVertexCounts.size() ||
        columnIndex >= grid.cellDirections.size()) {
        return 0.0;
    }
    const double centerElevationMeters = detail::sanitizeFiniteDouble(elevationsMeters[columnIndex], 0.0);
    const core::Vector3Double centerDirection = detail::sanitizeUnitDirectionVector(grid.cellDirections[columnIndex]);
    const std::uint8_t neighborCount = grid.cellPolygonVertexCounts[columnIndex];
    double maximumGradient = 0.0;
    for (std::uint8_t neighborSlot = 0U; neighborSlot < neighborCount; ++neighborSlot) {
        const std::uint32_t neighborIndex = grid.cellNeighborIndices[columnIndex][neighborSlot];
        if (neighborIndex >= elevationsMeters.size() || neighborIndex >= grid.cellDirections.size()) {
            continue;
        }
        const double neighborElevationMeters =
            detail::sanitizeFiniteDouble(elevationsMeters[neighborIndex], centerElevationMeters);
        const double arcLengthMeters = core::computeGreatCircleArcLengthMeters(
            centerDirection, detail::sanitizeUnitDirectionVector(grid.cellDirections[neighborIndex]),
            planetRadiusMeters);
        if (arcLengthMeters > 1.0) {
            const double gradient = std::abs(neighborElevationMeters - centerElevationMeters) / arcLengthMeters;
            maximumGradient = std::max(maximumGradient, gradient);
        }
    }
    return detail::sanitizeNonNegativeDouble(maximumGradient);
}

void populateColumnLithologyProvenance(const simulation::planetColumns::PlanetColumns& columns,
                                       std::uint32_t columnIndex, double inverseCellArea,
                                       WorldArchetypeContext& contextOut) noexcept {
    const detail::ColumnLithologyProvenance provenance =
        detail::readColumnLithologyProvenance(columns, columnIndex, inverseCellArea);
    contextOut.basaltFraction = provenance.basaltFraction;
    contextOut.felsicFraction = provenance.felsicFraction;
    contextOut.carbonateFraction = provenance.carbonateFraction;
    contextOut.biogenicCarbonateFraction = provenance.biogenicCarbonateFraction;
    contextOut.surfaceIronFraction = provenance.surfaceIronFraction;
    contextOut.coarseSiliciclasticThicknessMeters = provenance.coarseSiliciclasticThicknessMeters;
    contextOut.fineSiliciclasticThicknessMeters = provenance.fineSiliciclasticThicknessMeters;
    contextOut.carbonateThicknessMeters = provenance.carbonateThicknessMeters;
    contextOut.evaporiteThicknessMeters = provenance.evaporiteThicknessMeters;
    contextOut.sedimentLithificationFraction = provenance.sedimentLithificationFraction;
    contextOut.glacialErosionDepthMeters = provenance.glacialErosionDepthMeters;
    contextOut.vegetationCarbonKilogramsPerSquareMeter = provenance.vegetationCarbonKilogramsPerSquareMeter;
    contextOut.extrusiveEdificeThicknessMeters = provenance.extrusiveEdificeThicknessMeters;
}

} // namespace

WorldArchetypeContext applyLiveArchetypeEvents(const WorldArchetypeContext& baseContext,
                                               const LiveArchetypeEvents& liveEvents) noexcept {
    WorldArchetypeContext mergedContext = baseContext;
    mergedContext.livePrecipitationRateMetersPerSecond =
        detail::sanitizeNonNegativeDouble(baseContext.livePrecipitationRateMetersPerSecond) +
        detail::sanitizeNonNegativeDouble(liveEvents.livePrecipitationRateMetersPerSecond);
    mergedContext.liveDepositedThicknessMeters =
        detail::sanitizeNonNegativeDouble(baseContext.liveDepositedThicknessMeters) +
        detail::sanitizeNonNegativeDouble(liveEvents.liveDepositedThicknessMeters);
    mergedContext.liveThermalFluxWattsPerSquareMeter =
        detail::sanitizeNonNegativeDouble(baseContext.liveThermalFluxWattsPerSquareMeter) +
        detail::sanitizeNonNegativeDouble(liveEvents.liveThermalFluxWattsPerSquareMeter);
    mergedContext.snowMassKilogramsPerSquareMeter =
        std::max(0.0, detail::sanitizeNonNegativeDouble(baseContext.snowMassKilogramsPerSquareMeter) +
                          detail::sanitizeFiniteDouble(liveEvents.liveSnowMassDeltaKilogramsPerSquareMeter, 0.0));
    mergedContext.poreMoistureFraction =
        std::clamp(detail::sanitizeClampedUnitDouble(baseContext.poreMoistureFraction) +
                       detail::sanitizeFiniteDouble(liveEvents.liveMoistureDeltaFraction, 0.0),
                   0.0, 1.0);
    mergedContext.liveFlowVelocityMetersPerSecond =
        std::max(detail::sanitizeNonNegativeDouble(baseContext.liveFlowVelocityMetersPerSecond),
                 detail::sanitizeNonNegativeDouble(liveEvents.liveFlowVelocityMetersPerSecond));
    if (liveEvents.hasLiveDepositedMaterialOverride) {
        mergedContext.hasLiveDepositedMaterialOverride = true;
        mergedContext.liveDepositedLinearAlbedoRgb =
            detail::sanitizeLinearAlbedoRgb(liveEvents.liveDepositedLinearAlbedoRgb);
        mergedContext.liveDepositedRoughness = std::clamp(
            static_cast<float>(detail::sanitizeFiniteDouble(liveEvents.liveDepositedRoughness, 0.85)), 0.05f, 1.0f);
    }
    return mergedContext;
}

WorldArchetypeContext buildWorldArchetypeContextFromPlanetColumn(
    const simulation::planetColumns::PlanetColumns& columns, std::uint32_t columnIndex,
    const LiveArchetypeEvents& liveEvents, double seaLevelReferenceMetersOverride) noexcept {
    WorldArchetypeContext context{};
    context.planetSeed = columns.parameters.seed;
    context.sourceRevision = columns.revision;
    context.columnIndex = columnIndex;

    if (!columns.grid || columnIndex >= columns.columnCount()) {
        return applyLiveArchetypeEvents(context, liveEvents);
    }

    const auto& grid = *columns.grid;
    const double resolvedRadiusMeters =
        columns.parameters.referenceRadiusMeters > 0.0
            ? columns.parameters.referenceRadiusMeters
            : (grid.planetRadiusMeters > 0.0 ? grid.planetRadiusMeters : defaultPlanetRadiusMeters);
    context.planetRadiusMeters = resolvedRadiusMeters;
    context.unitDirection = columnIndex < grid.cellDirections.size()
                                ? detail::sanitizeUnitDirectionVector(grid.cellDirections[columnIndex])
                                : core::Vector3Double{0.0, 1.0, 0.0};
    context.elevationMeters = detail::readColumnScalarOrDefault(columns.elevationMeters, columnIndex, 0.0);
    context.seaLevelReferenceMeters =
        std::isfinite(seaLevelReferenceMetersOverride)
            ? seaLevelReferenceMetersOverride
            : detail::computePlanetColumnsSeaLevelDatumSingleThreaded(columns).seaLevelReferenceMeters;
    context.solidSeabedElevationMeters = context.elevationMeters;
    context.worldPositionMeters =
        core::scaleVector(context.unitDirection, resolvedRadiusMeters + context.elevationMeters);

    const double rawTemperatureKelvin = detail::readColumnScalarOrDefault(columns.surfaceTemperatureKelvin, columnIndex,
                                                                          defaultSurfaceTemperatureKelvin);
    context.surfaceTemperatureKelvin =
        rawTemperatureKelvin > 0.0 ? rawTemperatureKelvin : defaultSurfaceTemperatureKelvin;
    context.lithosphereThicknessMeters = detail::sanitizeNonNegativeDouble(detail::readColumnScalarOrDefault(
        columns.lithosphereThicknessMeters, columnIndex, simulation::planetColumns::minimumLithosphereThicknessMeters));
    context.crustalTotalThicknessMeters = detail::sanitizeNonNegativeDouble(
        detail::readColumnScalarOrDefault(columns.crustalTotalThicknessMeters, columnIndex, 0.0));
    context.surfaceLiquidFraction = surfaceExplorer::readColumnEffectiveSurfaceLiquidFraction(columns, columnIndex);

    const double cellAreaSquareMeters = columnIndex < grid.cellAreasSquareMeters.size()
                                            ? detail::sanitizeNonNegativeDouble(grid.cellAreasSquareMeters[columnIndex])
                                            : 0.0;
    const double inverseCellArea = cellAreaSquareMeters > 0.0 ? (1.0 / cellAreaSquareMeters) : 0.0;

    const double waterMassKilograms = detail::sanitizeNonNegativeDouble(
        detail::readColumnScalarOrDefault(columns.waterMassKilograms, columnIndex, 0.0));
    context.waterDepthMeters =
        (waterMassKilograms * inverseCellArea) / simulation::planetColumns::referenceWaterDensityKilogramsPerCubicMeter;
    context.hasWater = context.waterDepthMeters > 0.0;
    context.hasNearbyWaterSurface = context.hasWater;
    context.waterSurfaceReferenceElevationMeters = context.elevationMeters + context.waterDepthMeters;
    context.surfaceIceFraction = detail::sanitizeClampedUnitDouble(
        detail::readColumnScalarOrDefault(columns.surfaceIceFraction, columnIndex, 0.0));

    const double surfaceIceMassKilograms = detail::sanitizeNonNegativeDouble(
        detail::readColumnScalarOrDefault(columns.surfaceIceMassKilograms, columnIndex, 0.0));
    if (context.waterDepthMeters < liquidWaterMinimumDepthMeters) {
        context.snowMassKilogramsPerSquareMeter = surfaceIceMassKilograms * inverseCellArea;
    } else if (context.surfaceIceFraction > 1.0e-4 && surfaceIceMassKilograms > 0.0 && inverseCellArea > 0.0) {
        const double cellAverageIceThicknessMeters = (surfaceIceMassKilograms * inverseCellArea) /
                                                     simulation::columnHydrosphere::seaIceDensityKilogramsPerCubicMeter;
        const double maximumFloatingThicknessMeters =
            context.waterDepthMeters / simulation::columnHydrosphere::archimedesSeaIceDraftRatio;
        const double inFloeIceThicknessMeters = std::min(
            cellAverageIceThicknessMeters / std::max(context.surfaceIceFraction, 0.05), maximumFloatingThicknessMeters);
        const double shorelineIceTaper = detail::evaluateHermiteSmoothStep(0.05, 0.60, context.waterDepthMeters);
        const double iceMarginTaper = detail::evaluateHermiteSmoothStep(1.0e-4, 0.08, context.surfaceIceFraction);
        const double effectiveSeaIceCover =
            std::clamp(context.surfaceIceFraction * shorelineIceTaper * iceMarginTaper, 0.0, 1.0);
        context.seaIceBlendWeight = static_cast<float>(effectiveSeaIceCover);
        context.seaIceFreeboardDeltaMeters =
            std::min(inFloeIceThicknessMeters * simulation::columnHydrosphere::archimedesSeaIceFreeboardRatio, 2.5) *
            effectiveSeaIceCover;
    }

    const double soilMassKilograms = detail::sanitizeNonNegativeDouble(
        detail::readColumnScalarOrDefault(columns.soilRegolithMassKilograms, columnIndex, 0.0));
    context.soilThicknessMeters =
        (soilMassKilograms * inverseCellArea) / simulation::planetColumns::soilRegolithDensityKilogramsPerCubicMeter;

    const double poreFluidMassPerSquareMeter = detail::sanitizeNonNegativeDouble(detail::readColumnScalarOrDefault(
                                                   columns.crustalPoreFluidMassKilograms, columnIndex, 0.0)) *
                                               inverseCellArea;
    context.poreMoistureFraction =
        poreFluidMassPerSquareMeter > 0.0
            ? std::clamp(poreFluidMassPerSquareMeter /
                             (poreFluidMassPerSquareMeter + referencePoreFluidSaturationMassPerSquareMeter),
                         0.0, 1.0)
            : 0.0;

    populateColumnLithologyProvenance(columns, columnIndex, inverseCellArea, context);

    context.brittleDamage =
        detail::sanitizeClampedUnitDouble(detail::readColumnScalarOrDefault(columns.brittleDamage, columnIndex, 0.0));
    context.strainRatePerSecond =
        std::abs(detail::readColumnScalarOrDefault(columns.strainRatePerSecond, columnIndex, 0.0));
    context.signedConvergencePerSecond =
        detail::computeColumnSignedConvergencePerSecond(columns, columnIndex, resolvedRadiusMeters);
    const double rawLithosphereFabric = detail::readColumnScalarOrDefault(columns.lithosphereFabric, columnIndex, 0.0);
    context.tectonicStrikeWorldUnit =
        detail::computeTectonicStrikeWorldUnitFromFabric(context.unitDirection, rawLithosphereFabric);
    context.lithosphereFabricStrength = std::clamp(std::abs(rawLithosphereFabric), 0.0, 1.0);
    context.localSlopeGradient =
        computeColumnLocalSlopeGradient(grid, columns.elevationMeters, columnIndex, resolvedRadiusMeters);
    context.liveThermalFluxWattsPerSquareMeter = detail::sanitizeNonNegativeDouble(
        detail::readColumnScalarOrDefault(columns.surfaceHeatFluxWattsPerSquareMeter, columnIndex, 0.0));

    return applyLiveArchetypeEvents(context, liveEvents);
}

} // namespace derivean::engine::terrainArchetypes
