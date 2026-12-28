#pragma once

#include "regional-landscape/fn/EvaluateMesoscaleFocusHandoff.hpp"
#include "regional-landscape/fn/MesoscaleTileBlendSet.hpp"
#include "regional-landscape/fn/SampleRegionalLandscapeTile.hpp"
#include "surface-relief/fn/EvaluatePlanetaryCascadePoint.hpp"
#include "surface-volumetric-terrain/VolumetricTerrainRebaseTests.hpp"
#include "surface-volumetric-terrain/VolumetricTerrainTestFixtures.hpp"
#include "surface-volumetric-terrain/constant/VolumetricTerrainConstants.hpp"
#include "surface-volumetric-terrain/fn/BuildVolumetricTerrainBrick.hpp"
#include "surface-volumetric-terrain/fn/EvaluateVolumetricTerrainMatter.hpp"
#include "surface-volumetric-terrain/fn/PlanVolumetricTerrainBricks.hpp"
#include "surface-volumetric-terrain/fn/SampleVolumetricTerrainColumn.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <cstdio>
#include <cstring>
#include <glm/geometric.hpp>

namespace derivean::engine::test::volumetricInvariance {

using namespace derivean::engine::surfaceVolumetricTerrain;
using namespace derivean::engine::test::volumetricFixtures;

[[nodiscard]] inline bool checkObserverInvarianceAndCoarseLevelOfDetailHandoff() {
    const auto explorer = makeMidLatitudeVolumetricExplorer();
    const auto steepPlanet = buildSyntheticVolumetricPlanet(explorer, SyntheticVolumetricPlanetConfiguration{
                                                                          .baseElevationMeters = 120.0,
                                                                          .eastSlopeGradient = 1.15,
                                                                          .coarseSiliciclasticMeters = 240.0f,
                                                                          .fineSiliciclasticMeters = 160.0f,
                                                                          .lithificationFraction = 0.90f,
                                                                          .brittleDamage = 0.45f,
                                                                      });

    if (computeVolumetricLevelOfDetailSculptingWeight(4U) != 1.0 ||
        computeVolumetricLevelOfDetailSculptingWeight(64U) != 1.0 ||
        computeVolumetricLevelOfDetailSculptingWeight(128U) != 1.0 ||
        computeVolumetricLevelOfDetailSculptingWeight(256U) != 1.0 ||
        computeVolumetricLevelOfDetailSculptingWeight(512U) != 0.0) {
        std::fprintf(stderr, "[FAIL] VolumetricInvariance: LOD sculpting weights incorrect\n");
        return false;
    }

    const VolumetricTerrainColumnGrid fineGrid =
        sampleVolumetricTerrainColumnGrid(explorer, *steepPlanet, testEarthRadiusMeters, 0, 0, 4U);
    const auto fineKeys = planVolumetricTerrainBricksFromColumnGrid(fineGrid);
    if (fineKeys.empty()) {
        return false;
    }
    const VolumetricTerrainBrickKey testKey = fineKeys[fineKeys.size() / 2U];
    const VolumetricTerrainBrickMesh firstBuild =
        buildVolumetricTerrainBrickMesh(explorer, *steepPlanet, testEarthRadiusMeters, testKey);
    const VolumetricTerrainBrickMesh secondBuild =
        buildVolumetricTerrainBrickMesh(explorer, *steepPlanet, testEarthRadiusMeters, testKey);
    const bool bitwiseIdentical = firstBuild.vertices.size() == secondBuild.vertices.size() &&
                                  firstBuild.triangleIndices == secondBuild.triangleIndices &&
                                  !firstBuild.vertices.empty() &&
                                  std::memcmp(firstBuild.vertices.data(), secondBuild.vertices.data(),
                                              firstBuild.vertices.size() * sizeof(VolumetricTerrainVertex)) == 0;

    // Band B handoff (edge > 256 m) has sculptingWeight == 0.0 and evaluates exact solidBedElevationMeters.
    std::uint32_t hint = surfaceExplorer::invalidDelaunayTriangleHint;
    const VolumetricTerrainColumnContext coarseColumn =
        sampleVolumetricTerrainColumn(explorer, *steepPlanet, testEarthRadiusMeters, {16.0, 16.0}, hint, 32.0,
                                      computeVolumetricLevelOfDetailSculptingWeight(512U));
    const double coarseBedErrorMeters = std::abs(evaluateVolumetricTerrainSignedDistanceMeters(
        coarseColumn, {16.0, coarseColumn.solidBedElevationMeters, 16.0}));

    const auto checkCoarseMatterClass = [&](const SyntheticVolumetricPlanetConfiguration& configuration,
                                            std::uint8_t expectedClass, glm::dvec3 outwardNormal = {0.0, 1.0, 0.0},
                                            bool forceTalusLayer = false) -> bool {
        const auto planet = buildSyntheticVolumetricPlanet(explorer, configuration);
        std::uint32_t localHint = surfaceExplorer::invalidDelaunayTriangleHint;
        VolumetricTerrainColumnContext column =
            sampleVolumetricTerrainColumn(explorer, *planet, testEarthRadiusMeters, {0.0, 0.0}, localHint, 16.0,
                                          computeVolumetricLevelOfDetailSculptingWeight(256U));
        if (forceTalusLayer) {
            column.macroGradientEast = 0.65;
            column.layerStack.talusScreeCoverFraction = 0.75f;
            column.layerStack.soilCoverFraction = 0.0f;
            column.layerStack.vegetationCoverFraction = 0.0f;
            column.soilThicknessMeters = 0.0;
        }
        const VolumetricTerrainMatterSample sample =
            evaluateVolumetricTerrainMatter(column, {0.0, column.solidBedElevationMeters, 0.0}, outwardNormal);
        return sample.primaryMatterClass == expectedClass;
    };

    const bool coarseSnowMatched = checkCoarseMatterClass({.baseElevationMeters = 120.0,
                                                           .eastSlopeGradient = 0.04,
                                                           .surfaceTemperatureKelvin = 256.0f,
                                                           .snowIceFraction = 0.92f},
                                                          volumetricMatterSnowFirn);
    const bool coarseGlacierMatched =
        checkCoarseMatterClass({.baseElevationMeters = 120.0,
                                .eastSlopeGradient = 0.22,
                                .surfaceTemperatureKelvin = 248.0f,
                                .snowIceFraction = 0.90f,
                                .glacierFraction = 0.95f},
                               volumetricMatterGlacialBlueIce, glm::normalize(glm::dvec3{-0.72, 0.69, 0.0}));
    const bool coarseVegetationMatched = checkCoarseMatterClass({.baseElevationMeters = 120.0,
                                                                 .eastSlopeGradient = 0.08,
                                                                 .soilThicknessMeters = 0.8f,
                                                                 .vegetationBiomass = 4.5f,
                                                                 .budykoAridityIndex = 0.65f},
                                                                volumetricMatterOrganicTurfMoss);
    const bool coarseSoilMatched = checkCoarseMatterClass({.baseElevationMeters = 120.0,
                                                           .eastSlopeGradient = 0.08,
                                                           .soilThicknessMeters = 1.25f,
                                                           .budykoAridityIndex = 1.40f},
                                                          volumetricMatterSoilClayLoam);
    const bool coarseTalusMatched = checkCoarseMatterClass({.baseElevationMeters = 120.0, .eastSlopeGradient = 0.65},
                                                           volumetricMatterTalusScree, {0.0, 1.0, 0.0}, true);

    const bool passed = bitwiseIdentical && coarseColumn.sculptingLevelOfDetailWeight == 0.0 &&
                        coarseBedErrorMeters < 1.0e-6 && coarseSnowMatched && coarseGlacierMatched &&
                        coarseVegetationMatched && coarseSoilMatched && coarseTalusMatched;
    std::printf("[volumetric-terrain] observer-invariance-lod256 bitwise=%d bedErr=%.2e m "
                "lod256Shade=(snow=%d,glacier=%d,veg=%d,soil=%d,talus=%d)\n",
                bitwiseIdentical ? 1 : 0, coarseBedErrorMeters, coarseSnowMatched ? 1 : 0, coarseGlacierMatched ? 1 : 0,
                coarseVegetationMatched ? 1 : 0, coarseSoilMatched ? 1 : 0, coarseTalusMatched ? 1 : 0);
    return passed;
}

[[nodiscard]] inline bool checkThreeDimensionalMeshNyquistAttenuation() {
    using namespace derivean::engine::regionalLandscape;
    using namespace derivean::engine::surfaceExplorer;

    // Verify full 1.0 regional mountain/scarp relief preservation through Band A, Band B, and Band C (<= 3,500 m)
    // without artificial >= 2,048 m horizon zeroing, while keeping 16 m mesoscale cleanly off (>= 256 m) and
    // smoothly attenuating ultra-coarse orbital samples (3,500..7,500 m -> 0.0 at >= 8,192 m).
    bool fullVistaReliefPreserved = true;
    for (const double vistaSpacingMeters : {0.25, 4.0, 16.0, 64.0, 256.0, 1'024.0, 2'048.0, 3'500.0}) {
        const double attenuation = computeRegionalFilterWidthAttenuation(
            computeThreeDimensionalMeshRegionalFilterWidthMeters(vistaSpacingMeters));
        if (attenuation != 1.0) {
            fullVistaReliefPreserved = false;
        }
    }

    const double transitionalRollOff =
        computeRegionalFilterWidthAttenuation(computeThreeDimensionalMeshRegionalFilterWidthMeters(5'500.0));
    const bool transitionalRollOffValid = transitionalRollOff > 0.25 && transitionalRollOff < 0.75;

    bool zeroOrbitalFieldMatched = true;
    for (const double orbitalSpacingMeters : {7'500.0, 8'192.0, 16'384.0}) {
        const double attenuation = computeRegionalFilterWidthAttenuation(
            computeThreeDimensionalMeshRegionalFilterWidthMeters(orbitalSpacingMeters));
        if (attenuation != 0.0) {
            zeroOrbitalFieldMatched = false;
        }
    }

    bool mesoscaleColdStallGuarded = true;
    for (const double farSpacingMeters : {256.0, 512.0, 1'024.0, 2'048.0, 3'500.0}) {
        if (computeMesoscaleFilterWidthHandoffWeight(farSpacingMeters) != 0.0) {
            mesoscaleColdStallGuarded = false;
        }
    }

    const bool passed =
        fullVistaReliefPreserved && transitionalRollOffValid && zeroOrbitalFieldMatched && mesoscaleColdStallGuarded;
    std::printf("[volumetric-terrain] nyquist-mesh-attenuation vistaFull=%d mid5500=%.3f orbitalZero=%d "
                "mesoscaleGuarded=%d pass=%d\n",
                fullVistaReliefPreserved ? 1 : 0, transitionalRollOff, zeroOrbitalFieldMatched ? 1 : 0,
                mesoscaleColdStallGuarded ? 1 : 0, passed ? 1 : 0);
    return passed;
}

} // namespace derivean::engine::test::volumetricInvariance
