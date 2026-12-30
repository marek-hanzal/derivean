// Cohesive GPU showcase preset builder (261 lines) for prismatic cooling-column and faceted megablock outcrops.
#pragma once

#include "TerrainArchetypeShowcasePresets.hpp"
#include "planet-columns/constant/PlanetColumnConstants.hpp"
#include "planet-columns/schema/PlanetColumns.hpp"
#include "surface-explorer/schema/SurfaceExplorer.hpp"
#include "surface-relief/fn/BuildPlanetarySurfaceRelief.hpp"
#include "surface-relief/fn/SurfaceVoxelColumn.hpp"
#include "surface-relief/schema/SurfaceRelief.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <glm/geometric.hpp>
#include <glm/vec2.hpp>
#include <glm/vec3.hpp>
#include <limits>
#include <vector>

namespace derivean::application::test {

struct CloseCliffSiteProbe {
    glm::dvec2 cliffPointChart{0.0, 0.0};
    glm::dvec2 uphillDirectionUnit{1.0, 0.0};
    double cliffElevationMeters = 0.0;
    double slopeGradient = 0.0;
};

[[nodiscard]] inline bool isRayUnobstructedOverTerrain(const engine::surfaceExplorer::SurfaceRelief& relief,
                                                       const engine::surfaceExplorer::SurfaceExplorer& explorer,
                                                       double planetRadiusMeters, glm::dvec2 startChart,
                                                       double startElevationMeters, glm::dvec2 horizontalDirectionUnit,
                                                       double verticalSlopePerMeter, double stepMeters, int stepCount,
                                                       double clearanceMeters) noexcept {
    for (int step = 1; step <= stepCount; ++step) {
        const double distanceMeters = static_cast<double>(step) * stepMeters;
        const glm::dvec2 probeChart = startChart + horizontalDirectionUnit * distanceMeters;
        const double rayElevationMeters = startElevationMeters + verticalSlopePerMeter * distanceMeters;
        const double groundElevationMeters =
            sampleShowcaseSculptedElevationMeters(relief, explorer, planetRadiusMeters, probeChart);
        if (groundElevationMeters > rayElevationMeters - clearanceMeters) {
            return false;
        }
    }
    return true;
}

[[nodiscard]] inline CloseCliffSiteProbe locateSunlitCloseSlopeSite(
    const engine::surfaceExplorer::SurfaceRelief& relief, const engine::surfaceExplorer::SurfaceExplorer& explorer,
    double planetRadiusMeters, double targetSlopeGradient, double minimumSlopeGradient, double maximumSlopeGradient,
    double standoffMeters, double cameraAltitudeMeters) noexcept {
    CloseCliffSiteProbe best{};
    double bestScore = -std::numeric_limits<double>::infinity();
    for (int southMeters = -1'600; southMeters <= 1'600; southMeters += 80) {
        for (int eastMeters = -1'600; eastMeters <= 1'600; eastMeters += 80) {
            const glm::dvec2 centerChart{static_cast<double>(eastMeters), static_cast<double>(southMeters)};
            const double centerElevation =
                sampleShowcaseSculptedElevationMeters(relief, explorer, planetRadiusMeters, centerChart);
            const double eastElevation = sampleShowcaseSculptedElevationMeters(relief, explorer, planetRadiusMeters,
                                                                               centerChart + glm::dvec2{6.0, 0.0});
            const double westElevation = sampleShowcaseSculptedElevationMeters(relief, explorer, planetRadiusMeters,
                                                                               centerChart - glm::dvec2{6.0, 0.0});
            const double southElevation = sampleShowcaseSculptedElevationMeters(relief, explorer, planetRadiusMeters,
                                                                                centerChart + glm::dvec2{0.0, 6.0});
            const double northElevation = sampleShowcaseSculptedElevationMeters(relief, explorer, planetRadiusMeters,
                                                                                centerChart - glm::dvec2{0.0, 6.0});
            const glm::dvec2 gradient{(eastElevation - westElevation) / 12.0, (southElevation - northElevation) / 12.0};
            const double slope = glm::length(gradient);
            if (slope < minimumSlopeGradient || slope > maximumSlopeGradient) {
                continue;
            }
            const glm::dvec2 uphillUnit = gradient / std::max(slope, 1.0e-6);
            const glm::dvec2 cameraChart = centerChart - uphillUnit * standoffMeters;
            const double cameraGround =
                sampleShowcaseSculptedElevationMeters(relief, explorer, planetRadiusMeters, cameraChart);
            const double cameraElevation = cameraGround + cameraAltitudeMeters;
            const double verticalSlope = (centerElevation + 2.0 - cameraElevation) / standoffMeters;
            if (!isRayUnobstructedOverTerrain(relief, explorer, planetRadiusMeters, cameraChart, cameraElevation,
                                              uphillUnit, verticalSlope, standoffMeters / 6.0, 5, 2.2)) {
                continue;
            }
            // Verify the candidate cliff face is open to raking front-side sunlight (never buried in mountain shadow!).
            const glm::dvec2 sideRight{-uphillUnit.y, uphillUnit.x};
            const glm::dvec2 sunHorizontal = glm::normalize(sideRight * 0.68 - uphillUnit * 0.73);
            if (!isRayUnobstructedOverTerrain(relief, explorer, planetRadiusMeters, centerChart, centerElevation + 4.0,
                                              sunHorizontal, 0.62, 65.0, 8, 2.0)) {
                continue;
            }
            const double dropMeters = centerElevation - cameraGround;
            const double score = centerElevation * 0.08 + dropMeters - 26.0 * std::abs(slope - targetSlopeGradient) -
                                 0.002 * glm::length(centerChart);
            if (score > bestScore) {
                bestScore = score;
                best = CloseCliffSiteProbe{
                    .cliffPointChart = centerChart,
                    .uphillDirectionUnit = uphillUnit,
                    .cliffElevationMeters = centerElevation,
                    .slopeGradient = slope,
                };
            }
        }
    }
    return best;
}

template <typename PoseType>
inline void buildCloseBandAOutcropPoses(const engine::surfaceExplorer::SurfaceRelief& relief,
                                        const engine::surfaceExplorer::SurfaceExplorer& explorer,
                                        double planetRadiusMeters, bool isPrismaticOutcrop,
                                        std::vector<PoseType>& posesOut) {
    const CloseCliffSiteProbe steepCliff =
        locateSunlitCloseSlopeSite(relief, explorer, planetRadiusMeters, 1.15, 0.84, 1.65, 24.0, 9.5);
    const CloseCliffSiteProbe steppedShoulder =
        locateSunlitCloseSlopeSite(relief, explorer, planetRadiusMeters, 0.40, 0.28, 0.56, 15.0, 6.5);
    const CloseCliffSiteProbe talusSlope =
        locateSunlitCloseSlopeSite(relief, explorer, planetRadiusMeters, 0.22, 0.12, 0.36, 18.0, 5.5);

    const auto makeLookPose = [&](const char* suffix, const CloseCliffSiteProbe& site, double standoffMeters,
                                  double altitudeAboveCameraGroundMeters, double lateralOffsetMeters,
                                  double targetElevationBiasMeters) -> PoseType {
        const glm::dvec2 forwardUnit = site.uphillDirectionUnit;
        const glm::dvec2 rightUnit{-forwardUnit.y, forwardUnit.x};
        const glm::dvec2 cameraChart =
            site.cliffPointChart - forwardUnit * standoffMeters + rightUnit * lateralOffsetMeters;
        const double cameraGroundElevation =
            sampleShowcaseSculptedElevationMeters(relief, explorer, planetRadiusMeters, cameraChart);
        const glm::dvec2 lookVector = site.cliffPointChart - cameraChart;
        const double horizontalDistance = std::max(glm::length(lookVector), 1.0);
        const glm::dvec2 lookUnit = lookVector / horizontalDistance;
        const double yawRadians = std::atan2(lookUnit.x, -lookUnit.y);
        const double cameraElevation = cameraGroundElevation + altitudeAboveCameraGroundMeters;
        const double targetElevation = site.cliffElevationMeters + targetElevationBiasMeters;
        const double pitchRadians =
            std::clamp(std::atan2(targetElevation - cameraElevation, horizontalDistance), -0.36, 0.32);
        // Raking front-side golden sunlight aligned with the verified unobstructed sun azimuth!
        const glm::dvec2 sunRight{-site.uphillDirectionUnit.y, site.uphillDirectionUnit.x};
        const glm::dvec2 sunHorizontal = glm::normalize(sunRight * 0.68 - site.uphillDirectionUnit * 0.73);
        const glm::dvec3 sunLocal = glm::normalize(glm::dvec3{sunHorizontal.x * 0.80, 0.60, sunHorizontal.y * 0.80});
        return PoseType{
            .suffix = suffix,
            .altitudeMeters = altitudeAboveCameraGroundMeters,
            .yawRadians = yawRadians,
            .pitchRadians = pitchRadians,
            .chartMeters = cameraChart,
            .sunDirectionLocal = sunLocal,
        };
    };

    if (isPrismaticOutcrop) {
        posesOut = {
            makeLookPose("columns_cliff_closeup", steepCliff, 24.0, 9.5, 4.0, 3.0),
            makeLookPose("columns_stepped_crown", steppedShoulder, 15.0, 6.5, -2.5, 0.5),
            makeLookPose("columns_base_talus", talusSlope, 18.0, 5.5, 3.0, 0.2),
            makeLookPose("columns_band_ab_seam", steepCliff, 115.0, 36.0, 14.0, -2.0),
        };
    } else {
        posesOut = {
            makeLookPose("faceted_cliff_closeup", steepCliff, 24.0, 9.5, 4.5, 2.5),
            makeLookPose("megablock_slope_apron", talusSlope, 22.0, 6.5, 3.0, 0.4),
            makeLookPose("megablock_band_ab_seam", steepCliff, 115.0, 38.0, 16.0, -2.0),
        };
    }
}

template <typename PoseType>
inline void populatePrismaticColumnarOutcropShowcasePreset(simulation::planetColumns::PlanetColumns& columns,
                                                           engine::surfaceExplorer::PlanetarySurfaceRelief& planetary,
                                                           const engine::surfaceExplorer::SurfaceExplorer& explorer,
                                                           double planetRadiusMeters,
                                                           const engine::surfaceExplorer::SurfaceRelief& relief,
                                                           std::vector<PoseType>& posesOut) {
    using namespace engine::surfaceExplorer;
    using namespace simulation::planetColumns;

    const auto& grid = *columns.grid;
    auto& fields = planetary.processFields;
    constexpr double baseElevationMeters = 1'780.0;
    for (std::size_t cellIndex = 0U; cellIndex < grid.totalCellCount; ++cellIndex) {
        const double areaSquareMeters = std::max(grid.cellAreasSquareMeters[cellIndex], 1.0);
        columns.elevationMeters[cellIndex] = baseElevationMeters;
        columns.crustalTotalThicknessMeters[cellIndex] = 42'000.0;
        columns.surfaceTemperatureKelvin[cellIndex] = 285.0;
        columns.brittleDamage[cellIndex] = 0.52;
        columns.basaltMassKilograms[cellIndex] =
            areaSquareMeters * referenceBasaltDensityKilogramsPerCubicMeter * 34'000.0;
        columns.felsicMassKilograms[cellIndex] =
            areaSquareMeters * referenceFelsicDensityKilogramsPerCubicMeter * 8'000.0;
        columns.maficVolcanicEdificeThicknessMeters[cellIndex] = 740.0;
        columns.coarseSiliciclasticMassKilograms[cellIndex] = 0.0;
        columns.fineSiliciclasticMassKilograms[cellIndex] = 0.0;
        columns.crustCarbonateCarbonDioxideMassKilograms[cellIndex] = 0.0;
        columns.soilRegolithMassKilograms[cellIndex] =
            areaSquareMeters * soilRegolithDensityKilogramsPerCubicMeter * 0.04;
        columns.vegetationCarbonMassKilograms[cellIndex] = areaSquareMeters * 0.06;
        columns.waterMassKilograms[cellIndex] = 0.0;
        columns.surfaceIceMassKilograms[cellIndex] = 0.0;
        planetary.cellElevationsMeters[cellIndex] = baseElevationMeters;
        planetary.cellColumns[cellIndex] = makeSurfaceVoxelColumn(baseElevationMeters);
        planetary.cellSurfaceTemperaturesKelvin[cellIndex] = 285.0f;
        planetary.cellPlasticDamages[cellIndex] = 0.52f;
        planetary.cellSlopeMagnitudes[cellIndex] = 0.16f;
        planetary.hydrosphere.cellWaterDepthMeters[cellIndex] = 0.0f;
        planetary.hydrosphere.cellWaterSurfaceElevationMeters[cellIndex] = baseElevationMeters;
        fields.deformation.felsicSilicateFraction[cellIndex] = 0.19f;
        fields.deformation.crustalThicknessMeters[cellIndex] = 42'000.0f;
        fields.deformation.maximumIncidentEdgeDamage[cellIndex] = 0.52f;
        fields.deformation.principalStrikeEast[cellIndex] = 0.28f;
        fields.deformation.principalStrikeNorth[cellIndex] = 0.96f;
        fields.cellMaficVolcanicEdificeThicknessMeters[cellIndex] = 740.0f;
        fields.cellCoarseSiliciclasticThicknessMeters[cellIndex] = 0.0f;
        fields.cellFineSiliciclasticThicknessMeters[cellIndex] = 0.0f;
        fields.cellCarbonateThicknessMeters[cellIndex] = 0.0f;
        fields.cellGlacialErosionDepthMeters[cellIndex] = 0.0f;
        fields.cellSoilThicknessMeters[cellIndex] = 0.04f;
        fields.cellVegetationBiomassKilogramsPerSquareMeter[cellIndex] = 0.06f;
    }
    refreshPlanetarySurfaceReliefBounds(planetary);
    buildCloseBandAOutcropPoses(relief, explorer, planetRadiusMeters, true, posesOut);
}

template <typename PoseType>
inline void populateFacetedMegablockCliffShowcasePreset(simulation::planetColumns::PlanetColumns& columns,
                                                        engine::surfaceExplorer::PlanetarySurfaceRelief& planetary,
                                                        const engine::surfaceExplorer::SurfaceExplorer& explorer,
                                                        double planetRadiusMeters,
                                                        const engine::surfaceExplorer::SurfaceRelief& relief,
                                                        std::vector<PoseType>& posesOut) {
    using namespace engine::surfaceExplorer;
    using namespace simulation::planetColumns;

    std::vector<PoseType> unusedPrismaticPoses;
    populatePrismaticColumnarOutcropShowcasePreset(columns, planetary, explorer, planetRadiusMeters, relief,
                                                   unusedPrismaticPoses);
    const auto& grid = *columns.grid;
    auto& fields = planetary.processFields;
    // Mixed crystalline bedrock with zero extrusive cooling edifice so ColumnarCoolingJoints stays off (0.0) while
    // FacetedPolyhedralBlockField (0.85) and EmbeddedFacetedMegablockField (0.82, 2-10 m) operate at full strength.
    for (std::size_t cellIndex = 0U; cellIndex < grid.totalCellCount; ++cellIndex) {
        const double areaSquareMeters = std::max(grid.cellAreasSquareMeters[cellIndex], 1.0);
        columns.felsicMassKilograms[cellIndex] =
            areaSquareMeters * referenceFelsicDensityKilogramsPerCubicMeter * 26'000.0;
        columns.basaltMassKilograms[cellIndex] =
            areaSquareMeters * referenceBasaltDensityKilogramsPerCubicMeter * 16'000.0;
        columns.maficVolcanicEdificeThicknessMeters[cellIndex] = 0.0;
        columns.soilRegolithMassKilograms[cellIndex] =
            areaSquareMeters * soilRegolithDensityKilogramsPerCubicMeter * 0.22;
        columns.vegetationCarbonMassKilograms[cellIndex] = areaSquareMeters * 0.55;
        columns.surfaceTemperatureKelvin[cellIndex] = 288.0;
        planetary.cellSurfaceTemperaturesKelvin[cellIndex] = 288.0f;
        fields.deformation.felsicSilicateFraction[cellIndex] = 0.62f;
        fields.cellMaficVolcanicEdificeThicknessMeters[cellIndex] = 0.0f;
        fields.cellSoilThicknessMeters[cellIndex] = 0.22f;
        fields.cellVegetationBiomassKilogramsPerSquareMeter[cellIndex] = 0.55f;
    }
    refreshPlanetarySurfaceReliefBounds(planetary);
    buildCloseBandAOutcropPoses(relief, explorer, planetRadiusMeters, false, posesOut);
}

} // namespace derivean::application::test
