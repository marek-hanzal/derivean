// Cohesive GPU showcase fixture builder (302 lines): constructs planetary relief presets for all 7 geological
// archetypes plus the default coast/ocean smoke site for visual and performance regression verification.
#pragma once

#include "TerrainArchetypeShowcaseCascadePreset.hpp"
#include "TerrainArchetypeShowcaseCraterPreset.hpp"
#include "TerrainArchetypeShowcaseForestPreset.hpp"
#include "TerrainArchetypeShowcaseGlacialPreset.hpp"
#include "TerrainArchetypeShowcasePillarPreset.hpp"
#include "TerrainArchetypeShowcasePresets.hpp"
#include "TerrainArchetypeShowcasePrismaticPreset.hpp"
#include "TerrainArchetypeShowcaseStratifiedPreset.hpp"

#include "planet-columns/constant/PlanetColumnConstants.hpp"
#include "planet-columns/fn/CrustalLithologyTransferHelpers.hpp"
#include "planet-columns/schema/PlanetColumns.hpp"
#include "surface-explorer/schema/SurfaceExplorer.hpp"
#include "surface-relief/fn/BuildPlanetarySurfaceRelief.hpp"
#include "surface-relief/fn/SurfaceVoxelColumn.hpp"
#include "surface-relief/schema/SurfaceRelief.hpp"
#include "voronoi-sphere/fn/BuildVoronoiSphereGrid.hpp"

#include <algorithm>
#include <cstddef>
#include <cstdint>
#include <glm/geometric.hpp>
#include <glm/vec2.hpp>
#include <glm/vec3.hpp>
#include <memory>
#include <numbers>
#include <string>
#include <string_view>
#include <vector>

namespace derivean::application::test {

struct ShowcaseCameraPose {
    const char* suffix = "overview";
    double altitudeMeters = 90.0;
    double yawRadians = -0.5 * std::numbers::pi;
    double pitchRadians = -0.22;
    glm::dvec2 chartMeters{0.0, 0.0};
    glm::dvec3 sunDirectionLocal{0.58, 0.56, -0.59};
};

inline constexpr double showcasePlanetRadiusMeters = 6'371'000.0;

[[nodiscard]] inline std::uint64_t resolveShowcaseArchetypeRunIdentity(std::string_view archetypeName) noexcept {
    if (archetypeName == "smoke") {
        return 901U;
    }
    if (archetypeName == "orogenic") {
        return 902U;
    }
    if (archetypeName == "canyon") {
        return 903U;
    }
    if (archetypeName == "glacier") {
        return 904U;
    }
    if (archetypeName == "pillars") {
        return 905U;
    }
    if (archetypeName == "cascades") {
        return 906U;
    }
    if (archetypeName == "forest") {
        return 907U;
    }
    if (archetypeName == "crater") {
        return 908U;
    }
    if (archetypeName == "prismatic") {
        return 909U;
    }
    if (archetypeName == "megablocks") {
        return 910U;
    }
    std::uint64_t hashValue = 14'695'981'039'346'656'037ULL;
    for (const char character : archetypeName) {
        hashValue ^= static_cast<std::uint64_t>(static_cast<unsigned char>(character));
        hashValue *= 1'099'511'628'211ULL;
    }
    return 1000U + (hashValue & 0xFFFF'FFFFULL);
}

struct ShowcaseArchetypeFixture {
    engine::surfaceExplorer::SurfaceRelief relief{};
    std::vector<ShowcaseCameraPose> poses{};
    double planetRadiusMeters = showcasePlanetRadiusMeters;
};

[[nodiscard]] inline ShowcaseArchetypeFixture buildShowcaseReliefForArchetype(
    const std::string& archetypeName, const engine::surfaceExplorer::SurfaceExplorer& explorer) {
    using namespace engine::surfaceExplorer;
    using namespace simulation::planetColumns;

    constexpr double planetRadiusMeters = showcasePlanetRadiusMeters;
    auto grid = std::make_shared<const world::voronoiSphere::VoronoiSphereGrid>(
        world::voronoiSphere::buildVoronoiSphereGridForSubdivisionLevel(5U, planetRadiusMeters, 0U));
    const std::size_t cellCount = grid->totalCellCount;

    auto columns = std::make_shared<PlanetColumns>();
    columns->revision = 1U;
    columns->grid = grid;
    columns->parameters.seed = 202604U;
    columns->parameters.referenceRadiusMeters = planetRadiusMeters;
    columns->parameters.surfaceGravityMetersPerSecondSquared = 9.81;
    const auto assignAll = [cellCount](auto value, auto&... targets) {
        (targets.assign(cellCount, value), ...);
    };
    assignAll(0.0, columns->elevationMeters, columns->surfaceLiquidFraction, columns->basaltMassKilograms,
              columns->felsicMassKilograms, columns->coarseSiliciclasticMassKilograms,
              columns->fineSiliciclasticMassKilograms, columns->crustCarbonateCarbonDioxideMassKilograms,
              columns->biogenicCarbonateCarbonDioxideMassKilograms, columns->evaporiteThicknessMeters,
              columns->maficVolcanicEdificeThicknessMeters, columns->felsicVolcanicEdificeThicknessMeters,
              columns->glacialErosionDepthMeters, columns->soilRegolithMassKilograms,
              columns->vegetationCarbonMassKilograms, columns->waterMassKilograms, columns->surfaceIceMassKilograms,
              columns->surfaceIceFraction, columns->crustalPoreFluidMassKilograms, columns->strainRatePerSecond);
    columns->surfaceTemperatureKelvin.assign(cellCount, 290.0);
    columns->lithosphereThicknessMeters.assign(cellCount, 75'000.0);
    columns->crustalTotalThicknessMeters.assign(cellCount, 35'000.0);
    columns->sedimentLithificationFraction.assign(cellCount, 0.85);
    columns->brittleDamage.assign(cellCount, 0.25);
    columns->lithosphereFabric.assign(cellCount, 0.25);
    columns->surfaceHeatFluxWattsPerSquareMeter.assign(cellCount, 0.065);

    const std::uint64_t archetypeRunIdentity = resolveShowcaseArchetypeRunIdentity(archetypeName);
    auto planetary = std::make_shared<PlanetarySurfaceRelief>();
    planetary->grid = grid;
    planetary->referenceRadiusMeters = planetRadiusMeters;
    planetary->characteristicCellSpacingMeters = 120'000.0;
    planetary->planetSeed = columns->parameters.seed;
    planetary->sourceRunIdentity = archetypeRunIdentity;
    planetary->sourceMatterRevision = 1U;
    planetary->sourceCrustalSurfaceRevision = 1U;
    planetary->interpolateDelaunay = true;
    planetary->hasPlasticDamage = true;
    planetary->hasAuthoritativeSurfaceWater = true;

    planetary->cellElevationsMeters.assign(cellCount, 0.0);
    planetary->cellColumns.resize(cellCount);
    planetary->cellSlopeMagnitudes.assign(cellCount, 0.12f);
    planetary->cellSurfaceTemperaturesKelvin.assign(cellCount, 290.0f);
    planetary->cellMatteAlbedoRgb.assign(cellCount, glm::vec3{0.34f, 0.28f, 0.22f});
    planetary->cellPlasticDamages.assign(cellCount, 0.25f);
    planetary->cellLiquidMassFractions.assign(cellCount, 0.0f);
    planetary->cellMobileFluidDepthMeters.assign(cellCount, 0.0f);
    planetary->cellSolidusTemperaturesKelvin.assign(cellCount, 1'180.0f);
    planetary->cellLiquidusTemperaturesKelvin.assign(cellCount, 1'480.0f);
    planetary->cellHasNearbyMoltenFluid.assign(cellCount, 0U);

    auto& hydrosphere = planetary->hydrosphere;
    hydrosphere.cellWaterDepthMeters.assign(cellCount, 0.0f);
    hydrosphere.cellWaterSurfaceElevationMeters.assign(cellCount, 0.0);
    hydrosphere.cellSurfaceIceFraction.assign(cellCount, 0.0f);
    hydrosphere.cellSeaIceThicknessMeters.assign(cellCount, 0.0f);
    hydrosphere.cellOceanSignificantWaveHeightMeters.assign(cellCount, 0.0f);
    hydrosphere.cellOceanPeakWavePeriodSeconds.assign(cellCount, 0.0f);
    hydrosphere.cellOceanWindDirectionX.assign(cellCount, static_cast<float>(explorer.east.x));
    hydrosphere.cellOceanWindDirectionY.assign(cellCount, static_cast<float>(explorer.east.y));
    hydrosphere.cellOceanWindDirectionZ.assign(cellCount, static_cast<float>(explorer.east.z));

    auto& fields = planetary->processFields;
    fields.valid = true;
    fields.hasAtmosphere = true;
    fields.hasSurfaceHydrosphere = true;
    fields.oxygenPartialPressurePascals = 21'000.0f;
    fields.referenceBaseElevationMeters = 0.0;
    fields.sourceColumns = columns;
    fields.deformation.felsicSilicateFraction.assign(cellCount, 0.65f);
    fields.deformation.crustalThicknessMeters.assign(cellCount, 35'000.0f);
    fields.deformation.maximumIncidentEdgeDamage.assign(cellCount, 0.25f);
    fields.deformation.signedConvergencePerSecond.assign(cellCount, 0.0f);
    fields.deformation.deviatoricShearRatePerSecond.assign(cellCount, 0.0f);
    fields.deformation.principalStrikeEast.assign(cellCount, 0.0f);
    fields.deformation.principalStrikeNorth.assign(cellCount, 1.0f);
    fields.deformation.scarpPolarityCrossStrike.assign(cellCount, 0.5f);
    fields.deformation.topographicGradientEast.assign(cellCount, 0.12f);
    fields.deformation.topographicGradientNorth.assign(cellCount, 0.0f);
    fields.cellSurfaceIronMassFraction.assign(cellCount, 0.08f);
    fields.cellBasaltFreshness.assign(cellCount, 0.0f);
    fields.cellCoarseSiliciclasticThicknessMeters.assign(cellCount, 120.0f);
    fields.cellFineSiliciclasticThicknessMeters.assign(cellCount, 80.0f);
    fields.cellCarbonateThicknessMeters.assign(cellCount, 40.0f);
    fields.cellBiogenicCarbonateThicknessMeters.assign(cellCount, 0.0f);
    fields.cellEvaporiteThicknessMeters.assign(cellCount, 0.0f);
    fields.cellSedimentLithificationFraction.assign(cellCount, 0.85f);
    fields.cellMaficVolcanicEdificeThicknessMeters.assign(cellCount, 0.0f);
    fields.cellFelsicVolcanicEdificeThicknessMeters.assign(cellCount, 0.0f);
    fields.cellGlacialErosionDepthMeters.assign(cellCount, 0.0f);
    fields.cellSoilThicknessMeters.assign(cellCount, 0.6f);
    fields.cellVegetationBiomassKilogramsPerSquareMeter.assign(cellCount, 0.0f);
    fields.cellTopographicReliefSlope.assign(cellCount, 0.12f);
    fields.cellTopographicLaplacianPerMeter.assign(cellCount, 0.0f);
    fields.cellDrainageAreaRatio.assign(cellCount, 1.0f);
    fields.drainage.grossPrecipitationMetersPerSecond.assign(cellCount, 2.5e-8f);
    fields.drainage.budykoAridityIndex.assign(cellCount, 1.1f);
    fields.drainage.runoffDischargeCubicMetersPerSecond.assign(cellCount, 40.0f);
    fields.drainage.closedBasinEvaporiteIndex.assign(cellCount, 0.0f);
    fields.drainage.equilibriumSnowIceFraction.assign(cellCount, 0.0f);
    fields.drainage.equilibriumGlacierFraction.assign(cellCount, 0.0f);
    fields.drainage.downhillFlowEast.assign(cellCount, -1.0f);
    fields.drainage.downhillFlowNorth.assign(cellCount, 0.0f);
    fields.aeolian.sandAccumulationPotential.assign(cellCount, 0.0f);
    fields.aeolian.deflationLagPotential.assign(cellCount, 0.0f);
    fields.aeolian.aerodynamicDragLengthMeters.assign(cellCount, 0.25f);
    fields.surfaceWind.windSpeedTenMetersPerSecond.assign(cellCount, 6.0f);
    fields.surfaceWind.windEastMetersPerSecond.assign(cellCount, 6.0f);
    fields.surfaceWind.windNorthMetersPerSecond.assign(cellCount, 0.0f);

    if (archetypeName == "orogenic" || archetypeName == "canyon" || archetypeName == "glacier" ||
        archetypeName == "pillars" || archetypeName == "cascades" || archetypeName == "forest" ||
        archetypeName == "crater" || archetypeName == "prismatic" || archetypeName == "megablocks") {
        SurfaceRelief relief{.planetaryCells = planetary,
                             .sourceRunIdentity = archetypeRunIdentity,
                             .sourceMatterRevision = 1U,
                             .baseRevision = 1U,
                             .revision = 1U};
        std::vector<ShowcaseCameraPose> archetypePoses;
        if (archetypeName == "orogenic") {
            populateOrogenicShowcasePreset(*columns, *planetary, explorer, planetRadiusMeters, relief, archetypePoses);
        } else if (archetypeName == "canyon") {
            populateStratifiedCanyonShowcasePreset(*columns, *planetary, explorer, planetRadiusMeters, relief,
                                                   archetypePoses);
        } else if (archetypeName == "glacier") {
            populateGlacialIcefieldShowcasePreset(*columns, *planetary, explorer, planetRadiusMeters, relief,
                                                  archetypePoses);
        } else if (archetypeName == "pillars") {
            populateJointedArenitePillarShowcasePreset(*columns, *planetary, explorer, planetRadiusMeters, relief,
                                                       archetypePoses);
        } else if (archetypeName == "cascades") {
            populateCarbonateCascadeShowcasePreset(*columns, *planetary, explorer, planetRadiusMeters, relief,
                                                   archetypePoses);
        } else if (archetypeName == "crater") {
            populateBolideImpactShowcasePreset(*columns, *planetary, explorer, planetRadiusMeters, relief,
                                               archetypePoses);
        } else if (archetypeName == "prismatic") {
            populatePrismaticColumnarOutcropShowcasePreset(*columns, *planetary, explorer, planetRadiusMeters, relief,
                                                           archetypePoses);
        } else if (archetypeName == "megablocks") {
            populateFacetedMegablockCliffShowcasePreset(*columns, *planetary, explorer, planetRadiusMeters, relief,
                                                        archetypePoses);
        } else {
            populateForestFloorShowcasePreset(*columns, *planetary, explorer, planetRadiusMeters, relief,
                                              archetypePoses);
        }
        return {
            .relief = std::move(relief), .poses = std::move(archetypePoses), .planetRadiusMeters = planetRadiusMeters};
    }

    // Default "smoke" preset: dry continental plateau bordering a sunlit liquid water ocean edge.
    for (std::size_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        const auto& cellDirection = grid->cellDirections[cellIndex];
        const glm::dvec3 direction{cellDirection.coordinateX, cellDirection.coordinateY, cellDirection.coordinateZ};
        const double areaSquareMeters = std::max(grid->cellAreasSquareMeters[cellIndex], 1.0);
        const double eastMeters = glm::dot(direction, explorer.east) * planetRadiusMeters;
        const bool isOcean = eastMeters < -5'000.0;
        const double elevationMeters = isOcean ? -1'200.0 : (180.0 + std::clamp(eastMeters * 0.008, 0.0, 1'800.0));
        columns->elevationMeters[cellIndex] = elevationMeters;
        columns->felsicMassKilograms[cellIndex] =
            areaSquareMeters * referenceFelsicDensityKilogramsPerCubicMeter * 22'000.0;
        columns->basaltMassKilograms[cellIndex] =
            areaSquareMeters * referenceBasaltDensityKilogramsPerCubicMeter * 13'000.0;
        columns->coarseSiliciclasticMassKilograms[cellIndex] =
            areaSquareMeters * coarseSiliciclasticDensityKilogramsPerCubicMeter * 120.0;
        columns->fineSiliciclasticMassKilograms[cellIndex] =
            areaSquareMeters * fineSiliciclasticDensityKilogramsPerCubicMeter * 80.0;
        columns->soilRegolithMassKilograms[cellIndex] =
            isOcean ? 0.0 : (areaSquareMeters * soilRegolithDensityKilogramsPerCubicMeter * 0.6);
        planetary->cellElevationsMeters[cellIndex] = elevationMeters;
        planetary->cellColumns[cellIndex] = makeSurfaceVoxelColumn(elevationMeters);
        if (isOcean) {
            columns->waterMassKilograms[cellIndex] =
                areaSquareMeters * referenceWaterDensityKilogramsPerCubicMeter * 1'200.0;
            hydrosphere.cellWaterDepthMeters[cellIndex] = 1'200.0f;
            hydrosphere.cellWaterSurfaceElevationMeters[cellIndex] = 0.0;
            hydrosphere.cellOceanSignificantWaveHeightMeters[cellIndex] = 1.4f;
            hydrosphere.cellOceanPeakWavePeriodSeconds[cellIndex] = 8.5f;
        } else {
            hydrosphere.cellWaterSurfaceElevationMeters[cellIndex] = elevationMeters;
        }
    }

    refreshPlanetarySurfaceReliefBounds(*planetary);
    return ShowcaseArchetypeFixture{
        .relief = SurfaceRelief{.planetaryCells = std::move(planetary),
                                .sourceRunIdentity = archetypeRunIdentity,
                                .sourceMatterRevision = 1U,
                                .baseRevision = 1U,
                                .revision = 1U},
        .poses = {ShowcaseCameraPose{.suffix = "coast_overview",
                                     .altitudeMeters = 620.0,
                                     .yawRadians = 0.5 * std::numbers::pi,
                                     .pitchRadians = -0.14,
                                     .chartMeters = {0.0, 0.0},
                                     .sunDirectionLocal = {0.42, 0.56, -0.71}}},
        .planetRadiusMeters = planetRadiusMeters,
    };
}

} // namespace derivean::application::test
