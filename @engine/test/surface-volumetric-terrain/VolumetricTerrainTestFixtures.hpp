#pragma once

#include "surface-explorer/schema/SurfaceExplorer.hpp"
#include "surface-relief/fn/BuildPlanetarySurfaceRelief.hpp"
#include "surface-relief/fn/SphericalTangentFrame.hpp"
#include "surface-relief/fn/SurfaceVoxelColumn.hpp"
#include "surface-relief/schema/PlanetarySurfaceRelief.hpp"
#include "surface-volumetric-terrain/schema/VolumetricTerrainBrickMesh.hpp"
#include "voronoi-sphere/fn/BuildVoronoiSphereGrid.hpp"

#include <array>
#include <bit>
#include <cstdint>
#include <glm/geometric.hpp>
#include <glm/vec3.hpp>
#include <map>
#include <memory>
#include <tuple>
#include <utility>
#include <vector>

namespace derivean::engine::test::volumetricFixtures {

inline constexpr double testEarthRadiusMeters = 6'371'000.0;

struct SyntheticVolumetricPlanetConfiguration {
    double baseElevationMeters = 120.0;
    double eastSlopeGradient = 0.0;
    float surfaceTemperatureKelvin = 286.0f;
    float liquidMassFraction = 0.0f;
    bool hasAuthoritativeMoltenSurface = false;
    float coarseSiliciclasticMeters = 0.0f;
    float fineSiliciclasticMeters = 0.0f;
    float carbonateMeters = 0.0f;
    float lithificationFraction = 0.0f;
    float brittleDamage = 0.0f;
    float soilThicknessMeters = 0.0f;
    float vegetationBiomass = 0.0f;
    float budykoAridityIndex = 1.0f;
    float runoffDischargeCubicMetersPerSecond = 0.0f;
    float snowIceFraction = 0.0f;
    float glacierFraction = 0.0f;
    float oxygenPartialPressurePascals = 21'000.0f;
    float principalStrikeEast = 0.0f;
    float principalStrikeNorth = 1.0f;
    bool hasActiveMultiscaleLandforms = false;
};

[[nodiscard]] inline surfaceExplorer::SurfaceExplorer makeMidLatitudeVolumetricExplorer() noexcept {
    surfaceExplorer::SurfaceExplorer explorer{};
    explorer.up = glm::normalize(glm::dvec3{0.60, 0.48, 0.64});
    glm::dvec3 eastAxis{};
    glm::dvec3 northAxis{};
    surfaceExplorer::detail::computeSphericalEastNorthAxes(explorer.up, eastAxis, northAxis);
    explorer.east = eastAxis;
    explorer.south = -northAxis;
    return explorer;
}

[[nodiscard]] inline std::shared_ptr<surfaceExplorer::PlanetarySurfaceRelief> buildSyntheticVolumetricPlanet(
    const surfaceExplorer::SurfaceExplorer& explorer, const SyntheticVolumetricPlanetConfiguration& configuration) {
    using namespace surfaceExplorer;
    auto grid = world::voronoiSphere::buildVoronoiSphereGridForSubdivisionLevel(1U, testEarthRadiusMeters, 0U);
    auto planetary = std::make_shared<PlanetarySurfaceRelief>();
    planetary->grid = std::make_shared<const world::voronoiSphere::VoronoiSphereGrid>(std::move(grid));
    const std::size_t cellCount = planetary->grid->totalCellCount;
    planetary->referenceRadiusMeters = testEarthRadiusMeters;
    planetary->characteristicCellSpacingMeters = 1.0e6;
    planetary->planetSeed = 88421U;
    planetary->sourceRunIdentity = 1U;
    planetary->sourceMatterRevision = 1U;
    planetary->sourceCrustalSurfaceRevision = 1U;
    planetary->interpolateDelaunay = true;
    planetary->hasAuthoritativeMoltenSurface = configuration.hasAuthoritativeMoltenSurface;

    planetary->cellElevationsMeters.resize(cellCount);
    planetary->cellColumns.resize(cellCount);
    for (std::size_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        const auto& cellDirection = planetary->grid->cellDirections[cellIndex];
        const glm::dvec3 direction{cellDirection.coordinateX, cellDirection.coordinateY, cellDirection.coordinateZ};
        const double projectedEastMeters = glm::dot(direction, explorer.east) * testEarthRadiusMeters;
        const double cellElevation =
            configuration.baseElevationMeters + configuration.eastSlopeGradient * projectedEastMeters;
        planetary->cellElevationsMeters[cellIndex] = cellElevation;
        planetary->cellColumns[cellIndex] = makeSurfaceVoxelColumn(cellElevation);
    }

    planetary->cellSurfaceTemperaturesKelvin.assign(cellCount, configuration.surfaceTemperatureKelvin);
    planetary->cellMatteAlbedoRgb.assign(cellCount, glm::vec3{0.34f, 0.25f, 0.18f});
    planetary->cellPlasticDamages.assign(cellCount, configuration.brittleDamage);
    planetary->cellLiquidMassFractions.assign(cellCount, configuration.liquidMassFraction);
    planetary->cellMobileFluidDepthMeters.assign(cellCount, configuration.hasAuthoritativeMoltenSurface ? 4.0f : 0.0f);
    planetary->cellSolidusTemperaturesKelvin.assign(cellCount, 1'180.0f);
    planetary->cellLiquidusTemperaturesKelvin.assign(cellCount, 1'480.0f);
    planetary->cellHasNearbyMoltenFluid.assign(cellCount, configuration.hasAuthoritativeMoltenSurface ? 1U : 0U);
    planetary->hasPlasticDamage = configuration.brittleDamage > 0.0f;

    auto& fields = planetary->processFields;
    fields.valid = true;
    fields.hasActiveMultiscaleLandforms = configuration.hasActiveMultiscaleLandforms;
    fields.hasAtmosphere = true;
    fields.hasSurfaceHydrosphere = true;
    fields.oxygenPartialPressurePascals = configuration.oxygenPartialPressurePascals;
    fields.referenceBaseElevationMeters = 0.0;
    const auto slopeFloat = static_cast<float>(std::abs(configuration.eastSlopeGradient));
    fields.deformation.felsicSilicateFraction.assign(cellCount, 0.65f);
    fields.deformation.crustalThicknessMeters.assign(cellCount, 35'000.0f);
    fields.deformation.maximumIncidentEdgeDamage.assign(cellCount, configuration.brittleDamage);
    fields.deformation.signedConvergencePerSecond.assign(cellCount, 0.0f);
    fields.deformation.deviatoricShearRatePerSecond.assign(cellCount, 0.0f);
    fields.deformation.principalStrikeEast.assign(cellCount, configuration.principalStrikeEast);
    fields.deformation.principalStrikeNorth.assign(cellCount, configuration.principalStrikeNorth);
    fields.deformation.scarpPolarityCrossStrike.assign(cellCount, 1.0f);
    fields.deformation.topographicGradientEast.assign(cellCount, static_cast<float>(configuration.eastSlopeGradient));
    fields.deformation.topographicGradientNorth.assign(cellCount, 0.0f);
    fields.cellSurfaceIronMassFraction.assign(cellCount, 0.18f);
    fields.cellBasaltFreshness.assign(cellCount, 0.0f);
    fields.cellCoarseSiliciclasticThicknessMeters.assign(cellCount, configuration.coarseSiliciclasticMeters);
    fields.cellFineSiliciclasticThicknessMeters.assign(cellCount, configuration.fineSiliciclasticMeters);
    fields.cellCarbonateThicknessMeters.assign(cellCount, configuration.carbonateMeters);
    fields.cellBiogenicCarbonateThicknessMeters.assign(cellCount, 0.0f);
    fields.cellEvaporiteThicknessMeters.assign(cellCount, 0.0f);
    fields.cellSedimentLithificationFraction.assign(cellCount, configuration.lithificationFraction);
    fields.cellMaficVolcanicEdificeThicknessMeters.assign(cellCount, 0.0f);
    fields.cellFelsicVolcanicEdificeThicknessMeters.assign(cellCount, 0.0f);
    fields.cellGlacialErosionDepthMeters.assign(cellCount, 0.0f);
    fields.cellSoilThicknessMeters.assign(cellCount, configuration.soilThicknessMeters);
    fields.cellVegetationBiomassKilogramsPerSquareMeter.assign(cellCount, configuration.vegetationBiomass);
    fields.cellTopographicReliefSlope.assign(cellCount, slopeFloat);
    fields.cellTopographicLaplacianPerMeter.assign(cellCount, 0.0f);
    fields.cellDrainageAreaRatio.assign(cellCount, 1.0f);
    fields.drainage.grossPrecipitationMetersPerSecond.assign(cellCount, 2.0e-8f);
    fields.drainage.budykoAridityIndex.assign(cellCount, configuration.budykoAridityIndex);
    fields.drainage.runoffDischargeCubicMetersPerSecond.assign(cellCount,
                                                               configuration.runoffDischargeCubicMetersPerSecond);
    fields.drainage.closedBasinEvaporiteIndex.assign(cellCount, 0.0f);
    fields.drainage.equilibriumSnowIceFraction.assign(cellCount, configuration.snowIceFraction);
    fields.drainage.equilibriumGlacierFraction.assign(cellCount, configuration.glacierFraction);
    fields.drainage.downhillFlowEast.assign(cellCount, 1.0f);
    fields.drainage.downhillFlowNorth.assign(cellCount, 0.0f);
    fields.aeolian.sandAccumulationPotential.assign(cellCount, 0.0f);
    fields.aeolian.deflationLagPotential.assign(cellCount, 0.0f);
    fields.aeolian.aerodynamicDragLengthMeters.assign(cellCount, 0.25f);
    fields.surfaceWind.windSpeedTenMetersPerSecond.assign(cellCount, 4.0f);
    fields.surfaceWind.windEastMetersPerSecond.assign(cellCount, 4.0f);
    fields.surfaceWind.windNorthMetersPerSecond.assign(cellCount, 0.0f);
    refreshPlanetarySurfaceReliefBounds(*planetary);
    return planetary;
}

[[nodiscard]] inline std::vector<glm::dvec3> collectBrickOpenBoundaryVertices(
    const surfaceVolumetricTerrain::VolumetricTerrainBrickMesh& brickMesh, bool surfaceOnly = false) {
    const auto encodePosition = [](glm::vec3 point) noexcept {
        const auto bits = [](float value) noexcept {
            return value == 0.0f ? 0U : std::bit_cast<std::uint32_t>(value);
        };
        return std::tuple{bits(point.x), bits(point.y), bits(point.z)};
    };
    const std::size_t activeVertexCount =
        surfaceOnly && brickMesh.surfaceVertexCount > 0U
            ? std::min<std::size_t>(brickMesh.surfaceVertexCount, brickMesh.vertices.size())
            : brickMesh.vertices.size();
    const std::size_t activeIndexCount =
        surfaceOnly && brickMesh.surfaceTriangleIndexCount > 0U
            ? std::min<std::size_t>(brickMesh.surfaceTriangleIndexCount, brickMesh.triangleIndices.size())
            : brickMesh.triangleIndices.size();
    std::map<std::tuple<std::uint32_t, std::uint32_t, std::uint32_t>, std::uint32_t> positionToUnique;
    std::vector<glm::dvec3> uniquePositions;
    std::vector<std::uint32_t> vertexToUnique(activeVertexCount, 0U);
    for (std::size_t index = 0U; index < activeVertexCount; ++index) {
        const auto [iterator, inserted] =
            positionToUnique.emplace(encodePosition(brickMesh.vertices[index].positionChartMeters),
                                     static_cast<std::uint32_t>(uniquePositions.size()));
        if (inserted) {
            uniquePositions.emplace_back(brickMesh.vertices[index].positionChartMeters);
        }
        vertexToUnique[index] = iterator->second;
    }
    std::map<std::pair<std::uint32_t, std::uint32_t>, std::uint32_t> directedEdges;
    for (std::size_t offset = 0U; offset + 2U < activeIndexCount; offset += 3U) {
        const std::array<std::uint32_t, 3U> corners{
            vertexToUnique[brickMesh.triangleIndices[offset]],
            vertexToUnique[brickMesh.triangleIndices[offset + 1U]],
            vertexToUnique[brickMesh.triangleIndices[offset + 2U]],
        };
        for (std::size_t slot = 0U; slot < 3U; ++slot) {
            ++directedEdges[{corners[slot], corners[(slot + 1U) % 3U]}];
        }
    }
    std::vector<glm::dvec3> boundaryVertices;
    std::vector<bool> seen(uniquePositions.size(), false);
    for (const auto& [edge, count] : directedEdges) {
        const auto reverse = directedEdges.find({edge.second, edge.first});
        if (count != 1U || reverse == directedEdges.end() || reverse->second != 1U) {
            for (const std::uint32_t vertexIndex : {edge.first, edge.second}) {
                if (!seen[vertexIndex]) {
                    seen[vertexIndex] = true;
                    boundaryVertices.push_back(uniquePositions[vertexIndex]);
                }
            }
        }
    }
    return boundaryVertices;
}

} // namespace derivean::engine::test::volumetricFixtures
