#pragma once

#include "crustal-impacts/fn/BuildImpactCraterSpatialIndex.hpp"
#include "crustal-impacts/schema/ImpactCraterCatalog.hpp"
#include "stratified-continuum/fn/BuildDefaultStratifiedCatalog.hpp"
#include "stratified-continuum/fn/CompileRegionalStratifiedMatterVolume.hpp"
#include "stratified-continuum/fn/StratifiedVolumeOperations.hpp"
#include "stratified-continuum/service/StratifiedMatterVolumeTileCache.hpp"
#include "surface-explorer/schema/SurfaceExplorer.hpp"
#include "surface-relief/fn/BuildPlanetarySurfaceRelief.hpp"
#include "surface-relief/fn/SurfaceVoxelColumn.hpp"
#include "surface-relief/schema/PlanetarySurfaceRelief.hpp"
#include "surface-relief/schema/SurfaceRelief.hpp"
#include "voronoi-sphere/fn/BuildVoronoiSphereGrid.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <glm/geometric.hpp>
#include <memory>
#include <vector>

namespace derivean::application::test {

inline constexpr double threeBandTestPlanetRadiusMeters = 6'371'000.0;

[[nodiscard]] inline engine::surfaceExplorer::SurfaceRelief buildThreeBandSyntheticRelief(
    const engine::surfaceExplorer::SurfaceExplorer& explorer) {
    using namespace engine::stratifiedContinuum;
    using namespace engine::surfaceExplorer;

    auto grid =
        world::voronoiSphere::buildVoronoiSphereGridForSubdivisionLevel(5U, threeBandTestPlanetRadiusMeters, 0U);
    auto planetary = std::make_shared<PlanetarySurfaceRelief>();
    planetary->grid = std::make_shared<const world::voronoiSphere::VoronoiSphereGrid>(std::move(grid));
    const std::size_t cellCount = planetary->grid->totalCellCount;
    planetary->referenceRadiusMeters = threeBandTestPlanetRadiusMeters;
    planetary->characteristicCellSpacingMeters = 120'000.0;
    planetary->planetSeed = 5762026U;
    planetary->sourceRunIdentity = 576U;
    planetary->sourceMatterRevision = 1U;
    planetary->sourceCrustalSurfaceRevision = 1U;
    planetary->interpolateDelaunay = true;

    planetary->cellElevationsMeters.resize(cellCount);
    planetary->cellColumns.resize(cellCount);
    planetary->cellSlopeMagnitudes.resize(cellCount);
    const glm::dvec3 craterDirection =
        glm::normalize(explorer.up + explorer.east * (14'000.0 / threeBandTestPlanetRadiusMeters));
    std::uint32_t hostCellIndex = 0U;
    double maximumCraterDot = -2.0;
    for (std::size_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        const auto& cellDirection = planetary->grid->cellDirections[cellIndex];
        const glm::dvec3 direction{cellDirection.coordinateX, cellDirection.coordinateY, cellDirection.coordinateZ};
        const double craterDot = glm::dot(direction, craterDirection);
        if (craterDot > maximumCraterDot) {
            maximumCraterDot = craterDot;
            hostCellIndex = static_cast<std::uint32_t>(cellIndex);
        }
        const double eastMeters = glm::dot(direction, explorer.east) * threeBandTestPlanetRadiusMeters;
        const double southMeters = glm::dot(direction, explorer.south) * threeBandTestPlanetRadiusMeters;
        double elevationMeters = 160.0;
        if (eastMeters > 10'000.0 && eastMeters < 80'000.0) {
            elevationMeters = 160.0 + 0.65 * std::min(eastMeters - 10'000.0, 4'000.0);
        }
        if (eastMeters >= 80'000.0 && eastMeters <= 240'000.0 && std::abs(southMeters) <= 220'000.0) {
            elevationMeters = 3'650.0;
        }
        planetary->cellElevationsMeters[cellIndex] = elevationMeters;
        planetary->cellColumns[cellIndex] = makeSurfaceVoxelColumn(elevationMeters);
        planetary->cellSlopeMagnitudes[cellIndex] = (eastMeters > 4'000.0 && eastMeters < 65'000.0) ? 0.72f : 0.12f;
    }

    planetary->cellSurfaceTemperaturesKelvin.assign(cellCount, 286.0f);
    planetary->cellMatteAlbedoRgb.assign(cellCount, glm::vec3{0.34f, 0.26f, 0.20f});
    planetary->cellPlasticDamages.assign(cellCount, 0.42f);
    planetary->cellLiquidMassFractions.assign(cellCount, 0.0f);
    planetary->cellMobileFluidDepthMeters.assign(cellCount, 0.0f);
    planetary->cellSolidusTemperaturesKelvin.assign(cellCount, 1'180.0f);
    planetary->cellLiquidusTemperaturesKelvin.assign(cellCount, 1'480.0f);
    planetary->cellHasNearbyMoltenFluid.assign(cellCount, 0U);
    planetary->hasPlasticDamage = true;

    auto& fields = planetary->processFields;
    fields.valid = true;
    fields.hasAtmosphere = true;
    fields.hasSurfaceHydrosphere = true;
    fields.oxygenPartialPressurePascals = 21'000.0f;
    fields.referenceBaseElevationMeters = 0.0;
    fields.deformation.felsicSilicateFraction.assign(cellCount, 0.62f);
    fields.deformation.crustalThicknessMeters.assign(cellCount, 35'000.0f);
    fields.deformation.maximumIncidentEdgeDamage.assign(cellCount, 0.42f);
    fields.deformation.signedConvergencePerSecond.assign(cellCount, 0.0f);
    fields.deformation.deviatoricShearRatePerSecond.assign(cellCount, 0.0f);
    fields.deformation.principalStrikeEast.assign(cellCount, 0.0f);
    fields.deformation.principalStrikeNorth.assign(cellCount, 1.0f);
    fields.deformation.scarpPolarityCrossStrike.assign(cellCount, 1.0f);
    fields.deformation.topographicGradientEast.assign(cellCount, 0.58f);
    fields.deformation.topographicGradientNorth.assign(cellCount, 0.0f);
    fields.cellSurfaceIronMassFraction.assign(cellCount, 0.16f);
    fields.cellBasaltFreshness.assign(cellCount, 0.0f);
    fields.cellCoarseSiliciclasticThicknessMeters.assign(cellCount, 240.0f);
    fields.cellFineSiliciclasticThicknessMeters.assign(cellCount, 160.0f);
    fields.cellCarbonateThicknessMeters.assign(cellCount, 90.0f);
    fields.cellBiogenicCarbonateThicknessMeters.assign(cellCount, 0.0f);
    fields.cellEvaporiteThicknessMeters.assign(cellCount, 0.0f);
    fields.cellSedimentLithificationFraction.assign(cellCount, 0.88f);
    fields.cellMaficVolcanicEdificeThicknessMeters.assign(cellCount, 0.0f);
    fields.cellFelsicVolcanicEdificeThicknessMeters.assign(cellCount, 0.0f);
    fields.cellGlacialErosionDepthMeters.assign(cellCount, 0.0f);
    fields.cellSoilThicknessMeters.assign(cellCount, 0.0f);
    fields.cellVegetationBiomassKilogramsPerSquareMeter.assign(cellCount, 0.0f);
    fields.cellTopographicReliefSlope = planetary->cellSlopeMagnitudes;
    fields.cellTopographicLaplacianPerMeter.assign(cellCount, 0.0f);
    fields.cellDrainageAreaRatio.assign(cellCount, 1.0f);
    fields.drainage.grossPrecipitationMetersPerSecond.assign(cellCount, 2.0e-8f);
    fields.drainage.budykoAridityIndex.assign(cellCount, 1.2f);
    fields.drainage.runoffDischargeCubicMetersPerSecond.assign(cellCount, 0.0f);
    fields.drainage.closedBasinEvaporiteIndex.assign(cellCount, 0.0f);
    fields.drainage.equilibriumSnowIceFraction.assign(cellCount, 0.0f);
    fields.drainage.equilibriumGlacierFraction.assign(cellCount, 0.0f);
    fields.drainage.downhillFlowEast.assign(cellCount, 1.0f);
    fields.drainage.downhillFlowNorth.assign(cellCount, 0.0f);
    fields.aeolian.sandAccumulationPotential.assign(cellCount, 0.0f);
    fields.aeolian.deflationLagPotential.assign(cellCount, 0.0f);
    fields.aeolian.aerodynamicDragLengthMeters.assign(cellCount, 0.25f);
    fields.surfaceWind.windSpeedTenMetersPerSecond.assign(cellCount, 4.0f);
    fields.surfaceWind.windEastMetersPerSecond.assign(cellCount, 4.0f);
    fields.surfaceWind.windNorthMetersPerSecond.assign(cellCount, 0.0f);

    auto impactCatalog = std::make_shared<simulation::crustalImpacts::ImpactCraterCatalog>();
    static_cast<void>(impactCatalog->macroCraters.append(simulation::crustalImpacts::ImpactCraterRecord{
        .centerDirectionX = static_cast<float>(craterDirection.x),
        .centerDirectionY = static_cast<float>(craterDirection.y),
        .centerDirectionZ = static_cast<float>(craterDirection.z),
        .rimRadiusMeters = 4'000.0f,
        .excavationDepthMeters = 2'400.0f,
        .rimHeightMeters = 620.0f,
        .hostCellIndex = hostCellIndex,
        .morphologySeed = 576U,
    }));
    planetary->impactCatalog = impactCatalog;
    planetary->impactSpatialIndex = std::make_shared<simulation::crustalImpacts::ImpactCraterSpatialIndex>(
        simulation::crustalImpacts::buildImpactCraterSpatialIndex(*planetary->grid, threeBandTestPlanetRadiusMeters,
                                                                  *impactCatalog));
    planetary->hasImpactCraters = true;
    refreshPlanetarySurfaceReliefBounds(*planetary);

    auto stratifiedCache = std::make_shared<StratifiedMatterVolumeTileCache>();
    const StratifiedContinuumMaterialCatalog catalog = buildDefaultStratifiedContinuumCatalog();
    const std::array<double, maximumReactiveSoluteSpeciesCount> zeroSolutes{};
    constexpr std::uint32_t side = 16U;
    std::vector<std::vector<StratifiedColumnSpan>> columns(side * side);
    for (std::uint32_t northIndex = 0U; northIndex < side; ++northIndex) {
        for (std::uint32_t eastIndex = 0U; eastIndex < side; ++eastIndex) {
            auto& column = columns[northIndex * side + eastIndex];
            column.push_back(makeStratifiedColumnSpan(150.0, 162.0, coarseSiliciclasticEndMemberSolidRowIndex, 0.14,
                                                      0.78, 0.0, 286.0, aqueousCarrierFluidRowIndex, 0.02, zeroSolutes,
                                                      catalog));
            if (eastIndex >= 6U && eastIndex <= 11U && northIndex >= 4U && northIndex <= 11U) {
                column.push_back(makeStratifiedColumnSpan(165.0, 169.0, ironOxideEndMemberSolidRowIndex, 0.10, 0.94,
                                                          0.0, 286.0, aqueousCarrierFluidRowIndex, 0.01, zeroSolutes,
                                                          catalog));
            }
        }
    }
    StratifiedMatterVolume volume =
        buildStratifiedVolumeFromColumnSpans(side, side, 1.0, -8.0, -8.0, 150.0, std::move(columns), catalog);
    const StratifiedMatterVolumeTileKey explicitKey{explicitStratifiedTileCubeFaceIndex, 576U, 577U};
    stratifiedCache->registerMutableTile(
        buildExplicitStratifiedMatterVolumeTile(explicitKey, explorer.up, explorer.east, -explorer.south,
                                                threeBandTestPlanetRadiusMeters, 2.0, catalog, std::move(volume)));

    SurfaceRelief relief{};
    relief.planetaryCells = std::move(planetary);
    relief.stratifiedContinuumCache = std::move(stratifiedCache);
    relief.sourceRunIdentity = 576U;
    relief.sourceMatterRevision = 1U;
    relief.baseRevision = 1U;
    relief.revision = 1U;
    return relief;
}

} // namespace derivean::application::test
