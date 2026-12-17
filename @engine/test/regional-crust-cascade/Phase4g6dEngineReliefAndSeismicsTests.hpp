// Cohesive Balik D (Phase 4G-6d) verification suite (~540 lines): verifies P0-12 crater/tectonic damage separation,
// P0-13 true biharmonic flexure volume conservation & rotational invariance, P0-14 zero fabricated lava &
// Stage C crack volume conservation & grid-independent Culmann cliffs, P0-15/P1-13 liquid water safety guards,
// P0-16/P1-18 single elevation datum & super-Earth chart scaling, and P0-17 60 m seam & molten Jolt collision parity.
#pragma once

#include "jolt/service/JoltLibrary.hpp"
#include "regional-crust-cascade/constant/RegionalCrustCascadeConstants.hpp"
#include "regional-crust-cascade/fn/ApplyStageBBrittleScarpSharpening.hpp"
#include "regional-crust-cascade/fn/ApplyStageCThermalContractionJointing.hpp"
#include "regional-crust-cascade/fn/ApplyTwoLayerCraterDelta.hpp"
#include "regional-crust-cascade/fn/FocusActiveFluidConduits.hpp"
#include "regional-crust-cascade/fn/RegionalCubeSphereAddressing.hpp"
#include "regional-crust-cascade/fn/SolveStageCOverhangCavities.hpp"
#include "regional-crust-cascade/fn/StepConservativeDryHillslope.hpp"
#include "regional-crust-cascade/fn/StepStageATectonicFlexure.hpp"
#include "regional-crust-cascade/schema/RegionalCrustSourceView.hpp"
#include "regional-crust-cascade/schema/RegionalCrustTile.hpp"
#include "seismic-mechanics/fn/EvaluateCrustalElasticProperties.hpp"
#include "seismic-mechanics/fn/EvaluateLiveSeismicLedger.hpp"
#include "surface-bolides/fn/DepositedBolideVoxelGrid.hpp"
#include "surface-chart/fn/TerrainChart.hpp"
#include "surface-collision-tile/fn/BuildSurfaceCollisionTile.hpp"
#include "surface-explorer/fn/SurfaceExplorerMotion.hpp"
#include "surface-relief/fn/BuildDiagnosticSurfaceMapLayers.hpp"
#include "surface-relief/fn/BuildPlanetarySurfaceRelief.hpp"
#include "surface-relief/fn/EvaluateMagmaOceanCrust.hpp"
#include "surface-relief/fn/EvaluateSurfaceRelief.hpp"
#include "surface-relief/fn/PrepareSurfaceRelief.hpp"
#include "surface-relief/fn/ReadSurfaceColumnProperties.hpp"
#include "surface-relief/fn/SampleAuthoritativeSurfaceElevation.hpp"
#include "thermodynamics/constant/ComponentKeys.hpp"
#include "voronoi-sphere/fn/BuildVoronoiSphereGrid.hpp"

#include <Jolt/Physics/Collision/CastResult.h>
#include <Jolt/Physics/Collision/RayCast.h>
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <glm/geometric.hpp>
#include <vector>

namespace derivean::engine::test {

[[nodiscard]] inline bool checkPhase4g6dCraterBrecciaIsolation() {
    using namespace derivean::engine::regionalCrustCascade;
    constexpr std::uint32_t side = regionalTileTotalSideCells;
    constexpr std::size_t total = regionalTileTotalCellCount;
    RegionalCrustTile tile{};
    tile.key = {.sourceRunIdentity = 1U, .faceIndex = 0U, .stage = RegionalCrustTileStage::StageBMicro};
    tile.faceGridResolution = 4U;
    tile.planetRadiusMeters = 6.371e6;
    tile.elevationMeters.assign(total, 100.0f);
    tile.intactElevationMeters.assign(total, 100.0f);
    tile.granularThicknessMeters.assign(total, 0.0f);
    tile.rockDamage.assign(total, 0.0f);
    tile.exhumationDepthMeters.assign(total, 0.0f);
    tile.caprockCompetence.assign(total, 0.90f);
    tile.ejectaOpacity.assign(total, 0.0f);
    tile.ejectaExhumationDepthMeters.assign(total, 0.0f);
    tile.principalAxisU.assign(total, 1.0f);
    tile.principalAxisV.assign(total, 0.0f);
    tile.principalAnisotropy.assign(total, 0.0f);

    // Splat a steep synthetic impact crater with high brecciaDamageBoost = 0.90 onto quiet (tectonic damage == 0) rock.
    TileCraterSplatResult crater{};
    crater.appliedCraterCount = 1U;
    crater.hasAnyEjecta = true;
    crater.elevationDeltaMeters.assign(total, 0.0f);
    crater.excavationDepthMeters.assign(total, 0.0f);
    crater.ejectaOpacity.assign(total, 0.0f);
    crater.excavatedEjectaStrataDepthMeters.assign(total, 0.0f);
    crater.brecciaDamageBoost.assign(total, 0.0f);
    crater.wallTalusFraction.assign(total, 0.0f);
    const float centerIndex = 0.5f * static_cast<float>(side);
    for (std::uint32_t row = 0U; row < side; ++row) {
        for (std::uint32_t column = 0U; column < side; ++column) {
            const float radius =
                std::hypot(static_cast<float>(column) - centerIndex, static_cast<float>(row) - centerIndex);
            const std::size_t index = static_cast<std::size_t>(row) * side + column;
            if (radius < 12.0f) {
                const float ratio = radius / 12.0f;
                crater.elevationDeltaMeters[index] = -28.0f * (1.0f - ratio * ratio);
                crater.excavationDepthMeters[index] = std::max(0.0f, -crater.elevationDeltaMeters[index]);
                crater.brecciaDamageBoost[index] = 0.90f;
            } else if (radius < 18.0f) {
                const float ratio = (radius - 12.0f) / 6.0f;
                crater.elevationDeltaMeters[index] = 8.0f * (1.0f - ratio) * (1.0f - ratio);
                crater.ejectaOpacity[index] = 0.5f * (1.0f - ratio);
                crater.brecciaDamageBoost[index] = 0.85f * (1.0f - ratio);
            }
        }
    }
    applyTwoLayerCraterSplatToTile(crater, tile, false);

    float maximumTectonicDamage = 0.0f;
    float maximumBrecciaDamage = 0.0f;
    for (std::size_t index = 0U; index < total; ++index) {
        maximumTectonicDamage = std::max(maximumTectonicDamage, tile.rockDamage[index]);
        if (tile.hasImpactBreccia) {
            maximumBrecciaDamage = std::max(maximumBrecciaDamage, tile.impactBrecciaDamage[index]);
        }
    }

    const std::vector<float> elevationBeforeStageB = tile.elevationMeters;
    const std::vector<core::Vector3Double> directions(total, {1.0, 0.0, 0.0});
    const std::vector<float> spacing(total, 16.0f);
    const std::vector<float> area(total, 256.0f);
    const std::vector<float> cohesion(total, 2.0e7f);
    RegionalCrustSourceView sourceView{};
    sourceView.planetRadiusMeters = 6.371e6;
    applyStageBBrittleScarpSharpening(sourceView, directions, spacing, spacing, area, cohesion, tile);

    float maximumStageBCraterAmplification = 0.0f;
    for (std::size_t index = 0U; index < total; ++index) {
        maximumStageBCraterAmplification = std::max(
            maximumStageBCraterAmplification, std::abs(tile.elevationMeters[index] - elevationBeforeStageB[index]));
    }

    // Also verify Stage C thrust overhangs stay strictly zero on brecciated craters even if steep & exposed.
    tile.key.stage = RegionalCrustTileStage::StageCOutcrop;
    tile.granularThicknessMeters.assign(total, 0.0f);
    const std::vector<float> spacingStageC(total, 2.0f);
    solveStageCOverhangCavities(sourceView, directions, spacingStageC, spacingStageC, tile);

    const bool ok = maximumTectonicDamage == 0.0f && maximumBrecciaDamage >= 0.85f &&
                    maximumStageBCraterAmplification == 0.0f && !tile.hasOverhangCavities;
    std::printf("  [4G-6d] P0-12 crater-isolation tectonicDmg=%.4f brecciaDmg=%.2f stageBDelta=%.6f m overhangs=%d\n",
                maximumTectonicDamage, maximumBrecciaDamage, maximumStageBCraterAmplification,
                tile.hasOverhangCavities ? 1 : 0);
    return ok;
}

[[nodiscard]] inline bool checkPhase4g6dBiharmonicFlexureAndIsotropy() {
    using namespace derivean::engine::regionalCrustCascade;
    constexpr std::uint32_t side = regionalTileTotalSideCells;
    constexpr std::size_t total = regionalTileTotalCellCount;

    StageAKinematicFields fields{};
    fields.spacingU.assign(total, 256.0f);
    fields.spacingV.assign(total, 256.0f);
    fields.cellArea.assign(total, 256.0f * 256.0f);
    fields.velocityU.assign(total, 0.0f);
    fields.velocityV.assign(total, 0.0f);
    fields.initialDamage.assign(total, 0.8f);
    fields.flexuralWavenumberSquared.assign(total, 0.05f);
    fields.flexuralYieldScale.assign(total, 300.0f);
    fields.rockCohesionPascals.assign(total, 2.0e7f);

    // 1. Zero (U, V) bias on flat isotropic stress field.
    const std::vector<float> flatElevation(total, 0.0f);
    std::vector<float> axisU;
    std::vector<float> axisV;
    std::vector<float> anisotropy;
    std::vector<float> convergence;
    computeStageATectonicStressField(flatElevation, fields, axisU, axisV, anisotropy, convergence);
    float maximumFlatAnisotropy = 0.0f;
    for (const float value : anisotropy) {
        maximumFlatAnisotropy = std::max(maximumFlatAnisotropy, value);
    }

    // 2. True biharmonic flexure volume conservation + peripheral moat + 90-degree rotational invariance.
    fields.tectonicActivity.assign(total, 1.0f);
    fields.principalAnisotropy.assign(total, 0.0f);
    std::vector<float> deflection(total, 0.0f);
    std::vector<float> moment(total, 0.0f);
    std::vector<float> damage(total, 0.8f);
    std::vector<float> nextDamage;
    std::vector<float> nextDeflection;
    std::vector<float> nextMoment;
    std::vector<float> deltaDeflection;
    const float center = 0.5f * static_cast<float>(side - 1U);
    for (std::uint32_t row = 0U; row < side; ++row) {
        for (std::uint32_t column = 0U; column < side; ++column) {
            const float offsetColumn = static_cast<float>(column) - center;
            const float offsetRow = static_cast<float>(row) - center;
            const float radiusSquared = offsetColumn * offsetColumn + offsetRow * offsetRow;
            deflection[static_cast<std::size_t>(row) * side + column] = 40.0f * std::exp(-radiusSquared / 4.0f);
        }
    }
    const std::vector<float> initialDeflection = deflection;
    for (int step = 0; step < 6; ++step) {
        stepStageAFlexuralAndDamageLocalization(fields, axisU, axisV, convergence, flatElevation, damage, deflection,
                                                moment, nextDamage, nextDeflection, nextMoment, deltaDeflection);
    }

    double signedVolumeDelta = 0.0;
    double totalArea = 0.0;
    double maximumRotationMismatch = 0.0;
    float minimumOuterMoatMeters = 0.0f;
    for (std::uint32_t row = 0U; row < side; ++row) {
        for (std::uint32_t column = 0U; column < side; ++column) {
            const std::size_t index = static_cast<std::size_t>(row) * side + column;
            const std::size_t rotatedIndex =
                static_cast<std::size_t>(column) * side + static_cast<std::size_t>(side - 1U - row);
            const double delta = static_cast<double>(deflection[index]) - static_cast<double>(initialDeflection[index]);
            signedVolumeDelta += delta * static_cast<double>(fields.cellArea[index]);
            totalArea += static_cast<double>(fields.cellArea[index]);
            maximumRotationMismatch =
                std::max(maximumRotationMismatch, std::abs(static_cast<double>(deflection[index]) -
                                                           static_cast<double>(deflection[rotatedIndex])));
            const float radius = std::hypot(static_cast<float>(column) - center, static_cast<float>(row) - center);
            if (radius > 3.0f && radius < 24.0f) {
                minimumOuterMoatMeters = std::min(minimumOuterMoatMeters, deflection[index]);
            }
        }
    }
    const double meanHeightDriftMeters = std::abs(signedVolumeDelta) / std::max(totalArea, 1.0);
    const bool ok = maximumFlatAnisotropy == 0.0f && meanHeightDriftMeters < 1.0e-6 &&
                    maximumRotationMismatch < 1.0e-4 && minimumOuterMoatMeters < -1.0e-3f;
    std::printf("  [4G-6d] P0-13 biharmonic flatAniso=%.6f meanDrift=%.2e m rot90Err=%.2e m outerMoat=%.4f m\n",
                maximumFlatAnisotropy, meanHeightDriftMeters, maximumRotationMismatch, minimumOuterMoatMeters);
    return ok;
}

[[nodiscard]] inline bool checkPhase4g6dZeroFabricatedLavaJointVolumeAndCulmann() {
    using namespace derivean::engine::regionalCrustCascade;
    using namespace derivean::engine::surfaceExplorer;

    // 1. High heat flux (2.5 W/m^2) with ZERO authoritative mobile fluid MUST fabricate ZERO liquid lava.
    constexpr double radiusMeters = 796'375.0;
    const auto grid = world::voronoiSphere::acquireSharedVoronoiSphereGridForSubdivisionLevel(4U, 1.0);
    if (!grid || grid->totalCellCount == 0U) {
        return false;
    }
    const std::uint32_t cellCount = grid->totalCellCount;
    const std::uint8_t basaltKey = static_cast<std::uint8_t>(simulation::thermodynamics::basaltComponent);
    const std::uint32_t targetCell = cellCount / 5U;
    simulation::crustalSurface::CrustalSurfaceState dryHotCrustal{};
    dryHotCrustal.subdivisionLevel = 4U;
    dryHotCrustal.mantleSubdivisionLevel = 2U;
    dryHotCrustal.cellCount = cellCount;
    dryHotCrustal.revision = 91U;
    dryHotCrustal.planetRadiusMeters = radiusMeters;
    dryHotCrustal.surfaceElevationMeters.assign(cellCount, 50.0f);
    dryHotCrustal.plateVelocityEastMetersPerSecond.assign(cellCount, 0.0f);
    dryHotCrustal.plateVelocityNorthMetersPerSecond.assign(cellCount, 0.0f);
    dryHotCrustal.plasticDamage.assign(cellCount, 0.4f);
    dryHotCrustal.strainRateInvariantPerSecond.assign(cellCount, 0.0f);
    dryHotCrustal.surfaceSkinTemperatureKelvin.assign(cellCount, 280.0f);
    dryHotCrustal.emplacedSurfaceFluidThicknessMeters.assign(cellCount, 0.0f);
    dryHotCrustal.surfaceFluidHeatFluxWattsPerSquareMeter.assign(cellCount, 0.0f);
    dryHotCrustal.surfaceFluidHeatFluxWattsPerSquareMeter[targetCell] = 2.5f;
    for (std::uint32_t layer = 0U; layer < simulation::crustalSurface::crustalStratigraphyLayerCount; ++layer) {
        dryHotCrustal.layerThicknessMeters[layer].assign(cellCount, 4'500.0f);
        dryHotCrustal.layerPrimarySpeciesKeys[layer].assign(cellCount, basaltKey);
        dryHotCrustal.layerSecondarySpeciesKeys[layer].assign(cellCount, 0U);
        dryHotCrustal.layerSecondaryFractionBytes[layer].assign(cellCount, 0U);
    }
    const std::vector<double> elevations(cellCount, 50.0);
    const std::vector<double> temperatures(cellCount, 280.0);
    const std::vector<glm::vec3> albedos(cellCount, {0.10f, 0.10f, 0.10f});
    const std::vector<CellStratigraphySummary> strata(cellCount);
    auto planetary = buildPlanetarySurfaceRelief(grid, radiusMeters, elevations, temperatures, albedos, true,
                                                 elevations, dryHotCrustal.plasticDamage, strata, true, 91U);
    planetary.crustalSurface = std::make_shared<const simulation::crustalSurface::CrustalSurfaceState>(dryHotCrustal);
    const auto sourceView = makeRegionalCrustSourceView(planetary);
    const auto& direction = grid->cellDirections[targetCell];
    const std::uint32_t stageBResolution = computeStageBGridResolution(radiusMeters);
    const auto face = simulation::crustalImpacts::projectUnitDirectionToCubeSphereTile(direction, stageBResolution);
    RegionalCrustTile dryTile{};
    dryTile.key = {.sourceRunIdentity = 1U,
                   .faceIndex = face.faceIndex,
                   .stage = RegionalCrustTileStage::StageBMicro,
                   .tileX = face.tileX,
                   .tileY = face.tileY};
    dryTile.faceGridResolution = stageBResolution;
    dryTile.planetRadiusMeters = radiusMeters;
    dryTile.elevationMeters.assign(regionalTileTotalCellCount, 50.0f);
    dryTile.intactElevationMeters.assign(regionalTileTotalCellCount, 50.0f);
    dryTile.granularThicknessMeters.assign(regionalTileTotalCellCount, 0.0f);
    dryTile.rockDamage.assign(regionalTileTotalCellCount, 0.4f);
    dryTile.exhumationDepthMeters.assign(regionalTileTotalCellCount, 0.0f);
    dryTile.caprockCompetence.assign(regionalTileTotalCellCount, 0.8f);
    dryTile.ejectaOpacity.assign(regionalTileTotalCellCount, 0.0f);
    dryTile.ejectaExhumationDepthMeters.assign(regionalTileTotalCellCount, 0.0f);
    dryTile.emplacedFluidThicknessMeters.assign(regionalTileTotalCellCount, 0.0f);
    const auto axisTangents = precomputeTileAxisTangents(face.tileX, face.tileY, stageBResolution);
    const double step = 2.0 / (static_cast<double>(stageBResolution) * static_cast<double>(regionalTileCoreSideCells));
    std::vector<core::Vector3Double> unitDirections(regionalTileTotalCellCount);
    for (std::uint32_t row = 0U; row < regionalTileTotalSideCells; ++row) {
        for (std::uint32_t column = 0U; column < regionalTileTotalSideCells; ++column) {
            unitDirections[static_cast<std::size_t>(row) * regionalTileTotalSideCells + column] =
                computeCubeSphereCellGeometryFromTangents(face.faceIndex, axisTangents.tangentU[column],
                                                          axisTangents.derivativeU[column], axisTangents.tangentV[row],
                                                          axisTangents.derivativeV[row], step, radiusMeters)
                    .unitDirection;
        }
    }
    const std::vector<float> spacing(regionalTileTotalCellCount, 16.0f);
    const std::vector<float> axisOne(regionalTileTotalCellCount, 1.0f);
    const std::vector<float> axisZero(regionalTileTotalCellCount, 0.0f);
    const std::array<std::uint32_t, 1U> touched{targetCell};
    applyActiveFluidConduitLocalization(sourceView, unitDirections, touched, spacing, spacing, axisOne, axisZero,
                                        dryTile);
    float maxFabricatedFluid = 0.0f;
    for (const float fluid : dryTile.emplacedFluidThicknessMeters) {
        maxFabricatedFluid = std::max(maxFabricatedFluid, fluid);
    }

    // 2. Stage C thermal contraction jointing strictly conserves 100% of displaced crack rock volume.
    RegionalCrustTile jointTile{};
    jointTile.key = {.sourceRunIdentity = 1U, .faceIndex = 0U, .stage = RegionalCrustTileStage::StageCOutcrop};
    jointTile.faceGridResolution = 32U;
    jointTile.planetRadiusMeters = 6.371e6;
    jointTile.outcropRandomSeed = 42U;
    jointTile.cornerThermalContractionRatio = {8.0f, 8.0f, 8.0f, 8.0f};
    jointTile.cornerRockCohesionPascals = {2.0e7f, 2.0e7f, 2.0e7f, 2.0e7f};
    jointTile.elevationMeters.assign(regionalTileTotalCellCount, 100.0f);
    jointTile.intactElevationMeters.assign(regionalTileTotalCellCount, 100.0f);
    jointTile.granularThicknessMeters.assign(regionalTileTotalCellCount, 0.0f);
    jointTile.rockDamage.assign(regionalTileTotalCellCount, 0.5f);
    jointTile.exhumationDepthMeters.assign(regionalTileTotalCellCount, 0.0f);
    jointTile.caprockCompetence.assign(regionalTileTotalCellCount, 0.85f);
    const std::vector<float> spacing2m(regionalTileTotalCellCount, 2.0f);
    applyStageCThermalContractionJointing(spacing2m, spacing2m, jointTile);
    double crackMassLossMeters = 0.0;
    double maximumAccountingError = 0.0;
    double sumDisplacedSpall = 0.0;
    for (std::uint32_t row = 4U; row + 4U < regionalTileTotalSideCells; ++row) {
        for (std::uint32_t column = 4U; column + 4U < regionalTileTotalSideCells; ++column) {
            const std::size_t cellIndex = static_cast<std::size_t>(row) * regionalTileTotalSideCells + column;
            const double sumLayers = static_cast<double>(jointTile.intactElevationMeters[cellIndex]) +
                                     static_cast<double>(jointTile.granularThicknessMeters[cellIndex]);
            maximumAccountingError =
                std::max(maximumAccountingError,
                         std::abs(sumLayers - static_cast<double>(jointTile.elevationMeters[cellIndex])));
            crackMassLossMeters += static_cast<double>(jointTile.elevationMeters[cellIndex]) - 100.0;
            sumDisplacedSpall += static_cast<double>(jointTile.granularThicknessMeters[cellIndex]);
        }
    }
    const double meanJointVolumeDriftMeters =
        std::abs(crackMassLossMeters) /
        static_cast<double>((regionalTileTotalSideCells - 8U) * (regionalTileTotalSideCells - 8U));

    // 3. Grid-independent Culmann cliff stability: same 36 m, 75 deg weak cliff fails at BOTH 2 m and 16 m spacing.
    const auto measureCliffSpall = [](float cellSpacingMeters, float cohesionPascals) -> float {
        constexpr std::uint32_t side = 48U;
        constexpr std::size_t count = static_cast<std::size_t>(side) * side;
        std::vector<float> spacingMeters(count, cellSpacingMeters);
        std::vector<float> areaSquareMeters(count, cellSpacingMeters * cellSpacingMeters);
        std::vector<float> damageField(count, 0.65f);
        std::vector<float> competenceField(count, 0.45f);
        std::vector<float> axisU(count, 1.0f);
        std::vector<float> axisV(count, 0.0f);
        std::vector<float> anisotropyField(count, 0.0f);
        std::vector<float> intact(count, 0.0f);
        std::vector<float> granular(count, 0.0f);
        std::vector<float> elevation(count, 0.0f);
        std::vector<float> exhumation(count, 0.0f);
        const float cliffSlope = 3.732f; // tan(75 deg)
        for (std::uint32_t row = 0U; row < side; ++row) {
            for (std::uint32_t column = 0U; column < side; ++column) {
                const float coordinateMeters = (static_cast<float>(column) - 24.0f) * cellSpacingMeters;
                const float height = coordinateMeters <= 0.0f ? 0.0f : std::min(coordinateMeters * cliffSlope, 36.0f);
                const std::size_t cellIndex = static_cast<std::size_t>(row) * side + column;
                intact[cellIndex] = height;
                elevation[cellIndex] = height;
            }
        }
        ConservativeHillslopeScratch scratch{};
        ConservativeHillslopeParameters parameters{
            .sideCells = side,
            .baseDiffusivityStepSquareMeters = 0.0f,
            .gravityMetersPerSecondSquared = 9.81f,
            .referenceLaboratoryCohesionPascals = cohesionPascals,
            .zeroExteriorBoundaryFlux = true,
        };
        stepConservativeRoeringDryHillslope(parameters, spacingMeters, spacingMeters, areaSquareMeters, damageField,
                                            competenceField, axisU, axisV, anisotropyField, intact, granular, elevation,
                                            exhumation, scratch);
        float maxSpall = 0.0f;
        for (const float value : granular) {
            maxSpall = std::max(maxSpall, value);
        }
        return maxSpall;
    };
    const float weakCliffSpall2m = measureCliffSpall(2.0f, 3.0e6f);
    const float weakCliffSpall16m = measureCliffSpall(16.0f, 3.0e6f);
    const float strongCliffSpall2m = measureCliffSpall(2.0f, 4.0e7f);

    const bool ok = !dryTile.hasMobileFluid && maxFabricatedFluid == 0.0f && sumDisplacedSpall > 1.0 &&
                    maximumAccountingError < 1.0e-5 && meanJointVolumeDriftMeters < 0.01 && weakCliffSpall2m > 0.1f &&
                    weakCliffSpall16m > 0.1f && strongCliffSpall2m == 0.0f;
    std::printf(
        "  [4G-6d] P0-14 dryFluid=%.6f m jointDrift=%.5f m acctErr=%.2e m culmann(2m=%.2f 16m=%.2f strong=%.3f)\n",
        maxFabricatedFluid, meanJointVolumeDriftMeters, maximumAccountingError, weakCliffSpall2m, weakCliffSpall16m,
        strongCliffSpall2m);
    return ok;
}

[[nodiscard]] inline bool checkPhase4g6dWaterGuardsDatumAndSeamParity(const planetRun::Snapshot& evolvedSnapshot) {
    using namespace derivean::engine::surfaceExplorer;
    using namespace derivean::engine::seismicMechanics;

    // 1. P0-15: 290 K liquid water ocean MUST NOT activate incandescent magma-ocean basalt crust.
    const MagmaOceanCrustQuery waterOceanQuery{
        .surfaceDirectionUnit = {0.0, 1.0, 0.0},
        .planetRadiusMeters = 6.371e6,
        .bulkTemperatureKelvin = 290.0,
        .solidusTemperatureKelvin = 273.15,
        .liquidusTemperatureKelvin = 274.15,
        .mobileDepthMeters = 4'000.0,
        .liquidMassFraction = 1.0,
        .meltPercolationThreshold = 0.40,
        .elapsedSeconds = 12.0,
        .filterWidthMeters = 0.25,
        .worldCrustSeed = 42U,
        .hasNearbyMoltenFluid = true,
    };
    const bool waterMagmaGate = canEvaluateMagmaOceanCrust(290.0, 273.15, 274.15, 4'000.0, true);
    const MagmaOceanCrustSample waterSample = evaluateMagmaOceanCrust(waterOceanQuery, {0.04f, 0.08f, 0.14f});

    // 2. P1-13: Liquid water elastic properties MUST have mu == 0, v_S == 0, v_R == 0, and true K = 2.2 GPa.
    const auto waterElastic =
        computeElasticWaveSpeedsFromEquationOfState(1000.0, 2.2e9, 0.0, 0.0, 0.0, 0.0, {0.04f, 0.08f, 0.14f}, true);
    const bool waterElasticOk =
        waterElastic.shearModulusPascals == 0.0 && waterElastic.shearWaveSpeedMetersPerSecond == 0.0 &&
        waterElastic.rayleighWaveSpeedMetersPerSecond == 0.0 &&
        std::abs(waterElastic.bulkModulusPascals - 2.2e9) < 1.0 &&
        waterElastic.primaryWaveSpeedMetersPerSecond > 1400.0 && waterElastic.primaryWaveSpeedMetersPerSecond < 1550.0;

    // 3. P0-16 + P1-18: Single authoritative elevation/radius datum + honest strain layer + super-Earth chart scaling.
    const core::Vector3Double probeDirection{0.5773502691896258, 0.5773502691896258, 0.5773502691896258};
    const auto datum = sampleAuthoritativeSurfaceDatum(evolvedSnapshot, probeDirection);
    const bool datumConsistent =
        datum.meanSurfaceRadiusMeters > 1.0e5 &&
        std::abs((datum.meanSurfaceRadiusMeters + datum.elevationMeters) - datum.surfaceRadiusMeters) < 1.0e-6;

    simulation::crustalSurface::CrustalSurfaceState fossilFault{};
    fossilFault.cellCount = 2U;
    fossilFault.strainRateInvariantPerSecond = {0.0f, 1.0e-13f};
    fossilFault.plasticDamage = {1.0f, 0.9f};
    const auto strainLayer = buildCrustalStrainDiagnosticLayer(&fossilFault, 2U);
    const float deadFaultBrightness =
        strainLayer.colorsAndScalars[0U].r + strainLayer.colorsAndScalars[0U].g + strainLayer.colorsAndScalars[0U].b;
    const bool honestStrainOk = deadFaultBrightness < 0.30f && strainLayer.colorsAndScalars[0U].w <= -17.99f;

    SurfaceExplorer superEarthExplorer = placeSurfaceExplorer({0.6, 0.8, 0.0});
    constexpr double superEarthRadiusMeters = 13'500'000.0;
    const bool superEarthAligned = alignTerrainChart(superEarthExplorer, superEarthRadiusMeters);
    const bool superEarthChartOk =
        superEarthAligned && glm::length(superEarthExplorer.chartMeters) < reanchorDistanceMeters;

    // 4. P0-17: 60 m seam filterWidth parity (0.25 m vs 0.50 m), talus seam continuity, & molten collision parity.
    MagmaOceanCrustQuery magmaQuery = waterOceanQuery;
    magmaQuery.bulkTemperatureKelvin = 1'650.0;
    magmaQuery.solidusTemperatureKelvin = 1'400.0;
    magmaQuery.liquidusTemperatureKelvin = 2'050.0;
    magmaQuery.filterWidthMeters = 0.25;
    const MagmaOceanCrustSample magma025 = evaluateMagmaOceanCrust(magmaQuery, {0.10f, 0.09f, 0.08f});
    magmaQuery.filterWidthMeters = 0.50;
    const MagmaOceanCrustSample magma050 = evaluateMagmaOceanCrust(magmaQuery, {0.10f, 0.09f, 0.08f});
    const double magmaSeamJumpMeters = std::abs(magma025.elevationDeltaMeters - magma050.elevationDeltaMeters);

    LiveSeismicLedger talusLedger{};
    surfaceBolides::DepositedBolideVoxelChartPatch patch{};
    patch.planetRadiusMeters = 6.371e6;
    patch.chartUpUnit = {0.0, 1.0, 0.0};
    patch.chartEastUnit = {1.0, 0.0, 0.0};
    patch.chartSouthUnit = {0.0, 0.0, 1.0};
    patch.boundingCenterDirection = {0.0, 1.0, 0.0};
    patch.minimumNormalDot = 0.99;
    patch.minimumCellX = 0;
    patch.maximumCellX = 0;
    patch.minimumCellY = 0;
    patch.maximumCellY = 0;
    patch.columns.push_back(surfaceBolides::DepositedBolideVoxelColumn{
        .cellX = 0, .cellY = 0, .addedHeightMeters = 1.25f, .matteAlbedoRgb = {0.12f, 0.11f, 0.10f}});
    patch.cellHashSlots.assign(4U, surfaceBolides::invalidDepositedVoxelColumnIndex);
    const std::size_t hashSlot = static_cast<std::size_t>(surfaceBolides::hashDepositedVoxelCoordinateKey(
                                     surfaceBolides::packDepositedVoxelCoordinateKey(0, 0))) &
                                 3U;
    patch.cellHashSlots[hashSlot] = 0U;
    static_cast<void>(talusLedger.depositedTalusPatches.append(std::move(patch)));
    const glm::dvec3 talusDirection = glm::normalize(glm::dvec3{0.125 / 6.371e6, 1.0, 0.125 / 6.371e6});
    double elevationVoxelSide = 10.0;
    double elevationHeightfieldSide = 10.0;
    float temperatureA = 290.0f;
    float temperatureB = 290.0f;
    glm::vec3 albedoA{0.1f};
    glm::vec3 albedoB{0.1f};
    const bool appliedVoxelSide =
        applyLiveSeismicLedgerOverlay(talusLedger, talusDirection, elevationVoxelSide, temperatureA, albedoA, true);
    const bool appliedHeightfieldSide = applyLiveSeismicLedgerOverlay(
        talusLedger, talusDirection, elevationHeightfieldSide, temperatureB, albedoB, false);
    const double talusSeamErrorMeters = std::abs(elevationVoxelSide - elevationHeightfieldSide);

    // 5. P0-17: Molten Jolt collision parity outside local flow patch (localFlow == nullptr,
    // hasAuthoritativeMoltenSurface == true).
    bool moltenCollisionParityPassed = false;
    double moltenCollisionErrorMeters = 999.0;
    const auto moltenGrid = world::voronoiSphere::acquireSharedVoronoiSphereGridForSubdivisionLevel(2U, 6.371e6);
    if (moltenGrid && moltenGrid->totalCellCount > 0U) {
        const std::uint32_t cells = moltenGrid->totalCellCount;
        auto moltenPlanetary = std::make_shared<PlanetarySurfaceRelief>(buildPlanetarySurfaceRelief(
            moltenGrid, 6.371e6, std::vector<double>(cells, 10.0), std::vector<double>(cells, 1'680.0),
            std::vector<glm::vec3>(cells, {0.10f, 0.09f, 0.08f}), false));
        moltenPlanetary->hasAuthoritativeMoltenSurface = true;
        moltenPlanetary->planetSeed = 42U;
        moltenPlanetary->sourceMatterRevision = 7U;
        moltenPlanetary->cellMobileFluidDepthMeters.assign(cells, 4'000.0f);
        moltenPlanetary->cellLiquidMassFractions.assign(cells, 0.72f);
        moltenPlanetary->cellSolidusTemperaturesKelvin.assign(cells, 1'400.0f);
        moltenPlanetary->cellLiquidusTemperaturesKelvin.assign(cells, 2'050.0f);
        moltenPlanetary->cellMeltPercolationThresholds.assign(cells, 0.40f);
        moltenPlanetary->cellHasNearbyMoltenFluid.assign(cells, 1U);
        const SurfaceRelief moltenRelief{.reference = makeSurfaceVoxelColumn(10.0), .planetaryCells = moltenPlanetary};
        const SurfaceExplorer moltenExplorer = placeSurfaceExplorer({0.0, 1.0, 0.0});
        const jolt::JoltLibrary joltLibrary{};
        const auto moltenCollisionShape = buildSurfaceCollisionTile(moltenExplorer, &moltenRelief, 6.371e6, {0, 0});
        if (moltenCollisionShape) {
            const glm::dvec2 center = readSurfaceVoxelCellCenterMeters({4, 4});
            const glm::dvec3 direction =
                glm::normalize(surfaceDirectionToWorld(moltenExplorer, {center.x / 6.371e6, 1.0, center.y / 6.371e6}));
            std::uint32_t hint = invalidDelaunayTriangleHint;
            const double expectedTopMeters =
                surfaceVoxelColumnElevationMeters(sampleSurfaceReliefWithHint(moltenRelief, direction, hint).column);
            const float rayStartY = static_cast<float>(expectedTopMeters + 25.0);
            const JPH::RayCast ray{JPH::Vec3{static_cast<float>(center.x), rayStartY, static_cast<float>(center.y)},
                                   JPH::Vec3{0.0f, -50.0f, 0.0f}};
            JPH::RayCastResult hit{};
            if (moltenCollisionShape->CastRay(ray, JPH::SubShapeIDCreator{}, hit)) {
                const double joltHitMeters = static_cast<double>(rayStartY) - 50.0 * static_cast<double>(hit.mFraction);
                moltenCollisionErrorMeters = std::abs(joltHitMeters - expectedTopMeters);
                moltenCollisionParityPassed = moltenCollisionErrorMeters < 0.005;
            }
        }
    }

    const bool passed = !waterMagmaGate && waterSample.elevationDeltaMeters == 0.0 &&
                        waterSample.crustActivityWeight == 0.0f && waterSample.surfaceTemperatureKelvin == 290.0f &&
                        waterElasticOk && datumConsistent && honestStrainOk && superEarthChartOk &&
                        magma025.crustActivityWeight > 0.5f && magmaSeamJumpMeters < 1.0e-12 && appliedVoxelSide &&
                        appliedHeightfieldSide && talusSeamErrorMeters < 1.0e-9 && moltenCollisionParityPassed;
    std::printf("  [4G-6d] P0-15/16/17 waterMagma=%d waterMu=%.1f datum=%d strain=%d superEarth=%d "
                "magmaSeam=%.2e m talusSeam=%.2e m moltenJoltErr=%.4f m\n",
                waterMagmaGate ? 1 : 0, waterElastic.shearModulusPascals, datumConsistent ? 1 : 0,
                honestStrainOk ? 1 : 0, superEarthChartOk ? 1 : 0, magmaSeamJumpMeters, talusSeamErrorMeters,
                moltenCollisionErrorMeters);
    return passed;
}

} // namespace derivean::engine::test
