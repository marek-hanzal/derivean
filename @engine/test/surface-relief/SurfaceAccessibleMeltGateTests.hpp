// Cohesive regression suite verifying surface-accessible melt gates across cool thick-lid continental anatexis,
// thin fresh rift lids, hot magma oceans, and live SWE lava/water overlays across relief, optics, coastal/aeolian,
// seismic, POI, and HUD ground readings (526 lines).
#pragma once

#include "planet-columns/constant/PlanetColumnConstants.hpp"
#include "planet-diagnostics/fn/ReadPlanetInventory.hpp"
#include "planet-poi/fn/ExtractPlanetPointsOfInterest.hpp"
#include "planet-run/schema/Snapshot.hpp"
#include "planet-view/fn/PlanetView.hpp"
#include "seismic-mechanics/fn/EvaluateCrustalElasticProperties.hpp"
#include "surface-destination/fn/SurfaceDestination.hpp"
#include "surface-explorer/fn/SurfaceExplorerMotion.hpp"
#include "surface-flow-patch/fn/ReadAuthoritativeFlowColumn.hpp"
#include "surface-relief/fn/BuildAuthoritativeCrustalReliefData.hpp"
#include "surface-relief/fn/EvaluateCoastalAndAeolianRelief.hpp"
#include "surface-relief/fn/EvaluateGeologicalSurfaceOptics.hpp"
#include "surface-relief/fn/EvaluateSurfaceRelief.hpp"
#include "surface-relief/fn/PrepareSurfaceRelief.hpp"
#include "surface-relief/fn/ReadSurfaceColumnProperties.hpp"
#include "surface-relief/fn/SampleAuthoritativeSurfaceElevation.hpp"
#include "surface-relief/fn/SurfaceAccessibleMeltFraction.hpp"
#include "surface-session/fn/SampleSurfaceExplorerGroundReadings.hpp"
#include "surface-volumetric-terrain/fn/VolumetricTerrainEligibility.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <cstdio>
#include <glm/geometric.hpp>
#include <glm/vec3.hpp>
#include <limits>
#include <memory>

namespace derivean::engine::test {
namespace detail {

[[nodiscard]] inline planetRun::Snapshot wrapModifiedColumnsSnapshot(
    const planetRun::Snapshot& baseSnapshot, const std::shared_ptr<simulation::planetColumns::PlanetColumns>& columns) {
    auto sample = std::make_shared<planetRun::PlanetSample>(*baseSnapshot.sample);
    sample->columns = columns;
    planetRun::Snapshot snapshot = baseSnapshot;
    snapshot.sample = std::move(sample);
    return snapshot;
}

[[nodiscard]] inline std::shared_ptr<simulation::planetColumns::PlanetColumns> buildCoolContinentalAnatexisColumns(
    const simulation::planetColumns::PlanetColumns& sourceColumns, std::uint64_t revisionOffset,
    double deepCrustLiquidFraction) {
    auto columns = std::make_shared<simulation::planetColumns::PlanetColumns>(sourceColumns);
    columns->revision += revisionOffset;
    columns->parameters.enableAtmosphere = true;
    columns->atmosphere.surfacePressurePascals = 101'325.0;
    columns->atmosphere.atmosphericNitrogenMassKilograms = 4.0e18;
    columns->atmosphere.meanMolarMassKilogramsPerMole = 0.028;
    columns->impactCraters.macroCraters.clear();
    std::fill(columns->impactCraters.cellImpactFluencePerSquareKilometer.begin(),
              columns->impactCraters.cellImpactFluencePerSquareKilometer.end(), 0.0F);
    const auto& grid = *columns->grid;
    const std::uint32_t cellCount = columns->columnCount();
    const double radiusMeters = columns->parameters.referenceRadiusMeters;
    for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        const auto& direction = grid.cellDirections[cellIndex];
        const bool oceanCell = direction.coordinateX < 0.0;
        const bool alpineCell = direction.coordinateX >= 0.0 && direction.coordinateY > 0.20;
        const double areaSquareMeters = grid.cellAreasSquareMeters[cellIndex];
        columns->lithosphereThicknessMeters[cellIndex] = 40'000.0;
        columns->surfaceLiquidFraction[cellIndex] = deepCrustLiquidFraction;
        columns->crustTemperatureKelvin[cellIndex] = 1'350.0;
        columns->surfaceIceFraction[cellIndex] = 0.0;
        columns->surfaceIceMassKilograms[cellIndex] = 0.0;
        if (oceanCell) {
            const double depthMeters = direction.coordinateX > -0.25 ? 20.0 : 2'000.0;
            columns->elevationMeters[cellIndex] = -depthMeters;
            columns->waterMassKilograms[cellIndex] =
                depthMeters * areaSquareMeters * simulation::planetColumns::referenceWaterDensityKilogramsPerCubicMeter;
            columns->surfaceTemperatureKelvin[cellIndex] = 285.0;
            columns->felsicMassKilograms[cellIndex] = 0.0;
            columns->brittleDamage[cellIndex] = 0.12;
        } else {
            columns->waterMassKilograms[cellIndex] = 0.0;
            columns->elevationMeters[cellIndex] = alpineCell ? (2'400.0 + 600.0 * direction.coordinateY) : 220.0;
            columns->surfaceTemperatureKelvin[cellIndex] = 280.0;
            columns->felsicMassKilograms[cellIndex] =
                (alpineCell ? 5.0 : 2.5) * std::max(columns->basaltMassKilograms[cellIndex], 1.0);
            if (cellIndex < columns->felsicThicknessMeters.size()) {
                columns->felsicThicknessMeters[cellIndex] = alpineCell ? 35'000.0 : 18'000.0;
            }
            columns->brittleDamage[cellIndex] = alpineCell ? 0.72 : 0.20;
        }
        columns->plateVelocityEastMetersPerSecond[cellIndex] = 0.0;
        if (alpineCell) {
            const double latitudeRadians = std::asin(std::clamp(direction.coordinateY, -1.0, 1.0));
            columns->plateVelocityNorthMetersPerSecond[cellIndex] =
                -1.4e-15 * radiusMeters * (latitudeRadians - std::asin(0.60));
        } else {
            columns->plateVelocityNorthMetersPerSecond[cellIndex] = 0.0;
        }
    }
    return columns;
}

[[nodiscard]] inline bool verifyEffectiveSurfaceLiquidFractionBoundaryCases() {
    using surfaceExplorer::evaluateEffectiveSurfaceLiquidFraction;
    const bool coolThickZero = evaluateEffectiveSurfaceLiquidFraction(280.0, 40'000.0, 0.30) == 0.0;
    const bool exactBoundaryZero = evaluateEffectiveSurfaceLiquidFraction(800.0, 5'000.0, 0.30) == 0.0;
    const bool hotThickAccessible =
        std::abs(evaluateEffectiveSurfaceLiquidFraction(850.0, 40'000.0, 0.30) - 0.30) < 1e-12;
    const bool coolThinAccessible =
        std::abs(evaluateEffectiveSurfaceLiquidFraction(350.0, 2'000.0, 0.50) - 0.50) < 1e-12;
    const bool magmaAccessible =
        std::abs(evaluateEffectiveSurfaceLiquidFraction(1'500.0, 1'000.0, 0.80) - 0.80) < 1e-12;
    const bool nonFiniteZero =
        evaluateEffectiveSurfaceLiquidFraction(std::numeric_limits<double>::quiet_NaN(), 1'000.0, 0.80) == 0.0 &&
        evaluateEffectiveSurfaceLiquidFraction(1'500.0, std::numeric_limits<double>::quiet_NaN(), 0.80) == 0.0 &&
        evaluateEffectiveSurfaceLiquidFraction(1'500.0, 1'000.0, std::numeric_limits<double>::quiet_NaN()) == 0.0;
    if (!coolThickZero || !exactBoundaryZero || !hotThickAccessible || !coolThinAccessible || !magmaAccessible ||
        !nonFiniteZero) {
        std::fprintf(stderr, "[FAIL] SurfaceAccessibleMeltGateTests: boundary predicate check failed\n");
        return false;
    }
    return true;
}

[[nodiscard]] inline bool verifyDirectOpticsAndCoastalMeltGate() {
    surfaceExplorer::GeologicalSurfaceOpticsQuery coolOpticsQuery{};
    coolOpticsQuery.surfaceTemperatureKelvin = 280.0;
    coolOpticsQuery.lithosphereThicknessMeters = 40'000.0;
    coolOpticsQuery.liquidMassFraction = 0.30;
    coolOpticsQuery.hasAtmosphere = true;
    coolOpticsQuery.hasSurfaceHydrosphere = true;
    coolOpticsQuery.process.felsicSilicateFraction = 0.75f;
    coolOpticsQuery.process.grossPrecipitationMetersPerSecond = 3.0e-8f;
    coolOpticsQuery.process.budykoAridityIndex = 0.9f;
    auto solidOpticsReference = coolOpticsQuery;
    solidOpticsReference.liquidMassFraction = 0.0;
    auto hotMagmaOpticsQuery = coolOpticsQuery;
    hotMagmaOpticsQuery.surfaceTemperatureKelvin = 1'500.0;
    hotMagmaOpticsQuery.lithosphereThicknessMeters = 1'000.0;
    hotMagmaOpticsQuery.liquidMassFraction = 0.80;
    const auto coolOptics = surfaceExplorer::evaluateGeologicalSurfaceOptics(coolOpticsQuery);
    const auto solidOptics = surfaceExplorer::evaluateGeologicalSurfaceOptics(solidOpticsReference);
    const auto hotOptics = surfaceExplorer::evaluateGeologicalSurfaceOptics(hotMagmaOpticsQuery);

    surfaceExplorer::CoastalAndAeolianReliefQuery coolCoastalQuery{};
    coolCoastalQuery.preCoastalElevationMeters = 1.5;
    coolCoastalQuery.waterSurfaceElevationMeters = 0.0;
    coolCoastalQuery.significantWaveHeightMeters = 2.0;
    coolCoastalQuery.wetDomainWeight = 1.0;
    coolCoastalQuery.hasNearbyWater = true;
    coolCoastalQuery.hasAtmosphere = true;
    coolCoastalQuery.surfaceTemperatureKelvin = 280.0;
    coolCoastalQuery.lithosphereThicknessMeters = 40'000.0;
    coolCoastalQuery.liquidMassFraction = 0.30;
    coolCoastalQuery.windEastMetersPerSecond = 12.0;
    coolCoastalQuery.process.macroSlopeMagnitude = 0.08f;
    coolCoastalQuery.process.sandAccumulationPotential = 0.80f;
    auto solidCoastalReference = coolCoastalQuery;
    solidCoastalReference.liquidMassFraction = 0.0;
    auto hotMagmaCoastalQuery = coolCoastalQuery;
    hotMagmaCoastalQuery.surfaceTemperatureKelvin = 1'500.0;
    hotMagmaCoastalQuery.lithosphereThicknessMeters = 1'000.0;
    hotMagmaCoastalQuery.liquidMassFraction = 0.80;
    const auto coolCoastal = surfaceExplorer::evaluateCoastalAndAeolianRelief(coolCoastalQuery);
    const auto solidCoastal = surfaceExplorer::evaluateCoastalAndAeolianRelief(solidCoastalReference);
    const auto hotCoastal = surfaceExplorer::evaluateCoastalAndAeolianRelief(hotMagmaCoastalQuery);

    if (!coolOptics.applied || std::abs(coolOptics.blendWeight - 1.0f) > 1.0e-6f ||
        glm::length(coolOptics.matteAlbedoRgb - solidOptics.matteAlbedoRgb) > 1.0e-6f || hotOptics.applied ||
        !(std::abs(coolCoastal.elevationDeltaMeters) > 1.0e-3) ||
        std::abs(coolCoastal.elevationDeltaMeters - solidCoastal.elevationDeltaMeters) > 1.0e-9 ||
        hotCoastal.elevationDeltaMeters != 0.0) {
        std::fprintf(stderr,
                     "[FAIL] SurfaceAccessibleMeltGateTests: direct optics/coastal gate mismatch "
                     "(coolOptics=%d hotOptics=%d coolCoastal=%.4f solidCoastal=%.4f hotCoastal=%.4f)\n",
                     coolOptics.applied ? 1 : 0, hotOptics.applied ? 1 : 0, coolCoastal.elevationDeltaMeters,
                     solidCoastal.elevationDeltaMeters, hotCoastal.elevationDeltaMeters);
        return false;
    }
    return true;
}

[[nodiscard]] inline bool verifyLocalSurfaceFlowOverlayMeltPropagation(
    const std::shared_ptr<const surfaceExplorer::SurfaceRelief>& coolRelief,
    const std::shared_ptr<const surfaceExplorer::SurfaceRelief>& magmaRelief, const glm::dvec3& centerDirectionUnit,
    const glm::dvec3& eastTangentUnit, double planetRadiusMeters) {
    const glm::dvec3 normalizedEast = glm::normalize(eastTangentUnit);
    const glm::dvec3 southTangentUnit = glm::normalize(glm::cross(centerDirectionUnit, normalizedEast));
    constexpr std::uint32_t gridSideCells = 16U;
    constexpr std::size_t cellCount = static_cast<std::size_t>(gridSideCells) * gridSideCells;
    constexpr double cellSpacingMeters = 4.0;
    constexpr double halfExtentMeters = 32.0;
    constexpr double edgeBlendMarginMeters = 8.0;

    const auto makeFlowPatch = [&](surfaceExplorer::SurfaceFlowFluidKind fluidKind, double baseElevationMeters,
                                   bool populateLiquidFraction) {
        auto snapshot = std::make_shared<surfaceExplorer::LocalSurfaceFlowSnapshot>();
        snapshot->centerDirectionUnit = centerDirectionUnit;
        snapshot->eastAxisUnit = normalizedEast;
        snapshot->southAxisUnit = southTangentUnit;
        snapshot->planetRadiusMeters = planetRadiusMeters;
        snapshot->minimumNormalDot = 0.999;
        snapshot->gridSideCells = gridSideCells;
        snapshot->cellSpacingMeters = cellSpacingMeters;
        snapshot->halfExtentMeters = halfExtentMeters;
        snapshot->edgeBlendMarginMeters = edgeBlendMarginMeters;
        snapshot->fluidKind = fluidKind;
        snapshot->hasActiveMobileFlow = true;
        snapshot->surfaceElevationMeters.assign(cellCount, baseElevationMeters);
        snapshot->temperatureKelvin.assign(cellCount, 280.0f);
        snapshot->bulkTemperatureKelvin.assign(cellCount, 280.0f);
        snapshot->mobileDepthMeters.assign(cellCount, 0.0f);
        snapshot->matteAlbedoRgb.assign(cellCount, glm::vec3{0.08f, 0.08f, 0.08f});
        if (populateLiquidFraction) {
            snapshot->liquidMassFraction.assign(cellCount, 0.0f);
        }
        return snapshot;
    };
    const auto directionAtEastOffset = [&](double eastMeters) noexcept {
        return glm::normalize(centerDirectionUnit + normalizedEast * (eastMeters / planetRadiusMeters));
    };
    const auto sampleMeltAtEastOffset = [&](const std::shared_ptr<const surfaceExplorer::SurfaceRelief>& relief,
                                            double eastMeters) noexcept {
        const auto explorer = surfaceExplorer::placeSurfaceExplorer(directionAtEastOffset(eastMeters));
        return surfaceSession::sampleSurfaceExplorerGroundReadings(relief.get(), explorer, planetRadiusMeters)
            .surfaceLiquidMassFraction;
    };

    // (a) Active SWE lava flow on cool dry crust (wet east half at 1450 K / 0.85 melt, dry west half at 280 K / 0.0).
    const double coolBaseElevation =
        surfaceExplorer::sampleSurfaceReliefElevationMeters(*coolRelief, centerDirectionUnit, planetRadiusMeters);
    auto activeMagmaPatch = makeFlowPatch(surfaceExplorer::SurfaceFlowFluidKind::Magma, coolBaseElevation, true);
    for (std::uint32_t row = 0U; row < gridSideCells; ++row) {
        for (std::uint32_t column = gridSideCells / 2U; column < gridSideCells; ++column) {
            const std::size_t cellIndex = static_cast<std::size_t>(row) * gridSideCells + column;
            activeMagmaPatch->surfaceElevationMeters[cellIndex] = coolBaseElevation + 1.5;
            activeMagmaPatch->temperatureKelvin[cellIndex] = 1'450.0f;
            activeMagmaPatch->bulkTemperatureKelvin[cellIndex] = 1'450.0f;
            activeMagmaPatch->mobileDepthMeters[cellIndex] = 1.5f;
            activeMagmaPatch->liquidMassFraction[cellIndex] = 0.85f;
        }
    }
    const auto coolWithActiveLava = surfaceExplorer::attachLocalSurfaceFlowSnapshot(coolRelief, activeMagmaPatch);
    const double wetLavaMelt = sampleMeltAtEastOffset(coolWithActiveLava, 12.0);
    const double marginLavaMelt = sampleMeltAtEastOffset(coolWithActiveLava, 28.0);
    const double dryAdjacentMelt = sampleMeltAtEastOffset(coolWithActiveLava, -12.0);

    // Omitting liquidMassFraction on a Magma patch must never leak the internal 1.0f fallback onto cool solid crust.
    auto missingLiquidMagmaPatch =
        makeFlowPatch(surfaceExplorer::SurfaceFlowFluidKind::Magma, coolBaseElevation, false);
    const auto coolWithMissingLiquid =
        surfaceExplorer::attachLocalSurfaceFlowSnapshot(coolRelief, missingLiquidMagmaPatch);
    const double missingLiquidFallbackMelt = sampleMeltAtEastOffset(coolWithMissingLiquid, 12.0);

    // (b) Solidified SWE magma crust (liquidMassFraction == 0.0f) over a molten planetary column (0.80 melt) must
    //     report 0.0 in the solidified interior and smoothly taper back toward 0.80 across edgeBlendMarginMeters.
    const double magmaBaseElevation =
        surfaceExplorer::sampleSurfaceReliefElevationMeters(*magmaRelief, centerDirectionUnit, planetRadiusMeters);
    auto solidifiedMagmaPatch = makeFlowPatch(surfaceExplorer::SurfaceFlowFluidKind::Magma, magmaBaseElevation, true);
    std::fill(solidifiedMagmaPatch->temperatureKelvin.begin(), solidifiedMagmaPatch->temperatureKelvin.end(), 600.0f);
    std::fill(solidifiedMagmaPatch->bulkTemperatureKelvin.begin(), solidifiedMagmaPatch->bulkTemperatureKelvin.end(),
              600.0f);
    const auto magmaWithSolidifiedCrust =
        surfaceExplorer::attachLocalSurfaceFlowSnapshot(magmaRelief, solidifiedMagmaPatch);
    const double solidifiedInteriorMelt = sampleMeltAtEastOffset(magmaWithSolidifiedCrust, 0.0);
    const double solidifiedMarginMelt = sampleMeltAtEastOffset(magmaWithSolidifiedCrust, 28.0);

    // (c) Active SWE Water patch (liquidMassFraction == 1.0f water flag) must never leak into silicate melt.
    auto activeWaterPatch = makeFlowPatch(surfaceExplorer::SurfaceFlowFluidKind::Water, coolBaseElevation + 4.0, true);
    std::fill(activeWaterPatch->temperatureKelvin.begin(), activeWaterPatch->temperatureKelvin.end(), 285.0f);
    std::fill(activeWaterPatch->mobileDepthMeters.begin(), activeWaterPatch->mobileDepthMeters.end(), 4.0f);
    std::fill(activeWaterPatch->liquidMassFraction.begin(), activeWaterPatch->liquidMassFraction.end(), 1.0f);
    activeWaterPatch->initialWaterMask.assign(cellCount, 1U);
    const auto coolWithActiveWater = surfaceExplorer::attachLocalSurfaceFlowSnapshot(coolRelief, activeWaterPatch);
    const double activeWaterSilicateMelt = sampleMeltAtEastOffset(coolWithActiveWater, 0.0);

    if (std::abs(wetLavaMelt - 0.85) > 1.0e-3 || !(marginLavaMelt > 0.05 && marginLavaMelt < 0.80) ||
        dryAdjacentMelt != 0.0 || missingLiquidFallbackMelt != 0.0 || solidifiedInteriorMelt != 0.0 ||
        !(solidifiedMarginMelt > 0.05 && solidifiedMarginMelt < 0.75) || activeWaterSilicateMelt != 0.0) {
        std::fprintf(stderr,
                     "[FAIL] SurfaceAccessibleMeltGateTests: SWE overlay melt propagation failed "
                     "(wetLava=%.4f marginLava=%.4f dryAdjacent=%.4f missing=%.4f solidInterior=%.4f "
                     "solidMargin=%.4f waterMelt=%.4f)\n",
                     wetLavaMelt, marginLavaMelt, dryAdjacentMelt, missingLiquidFallbackMelt, solidifiedInteriorMelt,
                     solidifiedMarginMelt, activeWaterSilicateMelt);
        return false;
    }
    return true;
}

} // namespace detail

[[nodiscard]] inline bool runSurfaceAccessibleMeltGateTests(const planetRun::Snapshot& baseSnapshot) {
    if (!baseSnapshot.sample || !baseSnapshot.sample->columns || !baseSnapshot.sample->columns->grid) {
        std::fprintf(stderr, "[FAIL] SurfaceAccessibleMeltGateTests: missing columns on base snapshot\n");
        return false;
    }
    if (!detail::verifyEffectiveSurfaceLiquidFractionBoundaryCases() ||
        !detail::verifyDirectOpticsAndCoastalMeltGate()) {
        return false;
    }

    const auto& baseColumns = *baseSnapshot.sample->columns;
    const auto& grid = *baseColumns.grid;
    const double radiusMeters = baseColumns.parameters.referenceRadiusMeters;

    // 1. Cool (280 K, H_L = 40 km) continental planet with deep lower-crustal anatexis (surfaceLiquidFraction = 0.30)
    //    must match a 0.0-melt solid continent bit-for-bit across multiscale landforms, optics, and explorer readings.
    const auto coolAnatexisColumns = detail::buildCoolContinentalAnatexisColumns(baseColumns, 210U, 0.30);
    const auto coolZeroMeltColumns = detail::buildCoolContinentalAnatexisColumns(baseColumns, 211U, 0.0);
    const auto coolAnatexisSnapshot = detail::wrapModifiedColumnsSnapshot(baseSnapshot, coolAnatexisColumns);
    const auto coolZeroMeltSnapshot = detail::wrapModifiedColumnsSnapshot(baseSnapshot, coolZeroMeltColumns);

    const auto coolReliefData = surfaceExplorer::buildAuthoritativeCrustalReliefData(coolAnatexisSnapshot, nullptr);
    const auto coolRelief = surfaceExplorer::prepareSurfaceRelief(coolAnatexisSnapshot);
    const auto zeroRelief = surfaceExplorer::prepareSurfaceRelief(coolZeroMeltSnapshot);
    if (!coolRelief || !coolRelief->planetaryCells || !zeroRelief || !zeroRelief->planetaryCells ||
        !coolReliefData.relief.processFields.valid ||
        !coolReliefData.relief.processFields.hasActiveMultiscaleLandforms ||
        !coolReliefData.relief.processFields.regionalLandscapeCache || coolReliefData.hasAnyPartialMelt ||
        coolReliefData.relief.hasAuthoritativeMoltenSurface || !coolReliefData.relief.cellLiquidMassFractions.empty() ||
        !surfaceVolumetricTerrain::isVolumetricTerrainPlanetEligible(coolRelief.get())) {
        std::fprintf(stderr,
                     "[FAIL] SurfaceAccessibleMeltGateTests: cool continental planet disabled multiscale landforms "
                     "(activeLandforms=%d hasPartialMelt=%d hasMolten=%d)\n",
                     coolReliefData.relief.processFields.hasActiveMultiscaleLandforms ? 1 : 0,
                     coolReliefData.hasAnyPartialMelt ? 1 : 0,
                     coolReliefData.relief.hasAuthoritativeMoltenSurface ? 1 : 0);
        return false;
    }

    std::uint32_t alpineColumnIndex = 0U;
    double bestAlpineScore = -1.0e9;
    for (std::uint32_t cellIndex = 0U; cellIndex < grid.totalCellCount; ++cellIndex) {
        const auto& direction = grid.cellDirections[cellIndex];
        if (direction.coordinateX > 0.35 && direction.coordinateY > 0.45 && direction.coordinateY > bestAlpineScore) {
            bestAlpineScore = direction.coordinateY;
            alpineColumnIndex = cellIndex;
        }
    }
    const core::Vector3Double alpineCoreDirection = grid.cellDirections[alpineColumnIndex];
    const core::Vector3Double alpineEastTangent = grid.cellEastTangents[alpineColumnIndex];
    double minimumSampledElevationMeters = std::numeric_limits<double>::max();
    double maximumSampledElevationMeters = std::numeric_limits<double>::lowest();
    double maximumRegionalDeltaMeters = 0.0;
    double maximumParityDriftMeters = 0.0;
    bool observedRegionalLandscapeActive = false;
    for (int sampleStep = -10; sampleStep <= 10; ++sampleStep) {
        const double offsetRadians = (static_cast<double>(sampleStep) * 2'000.0) / radiusMeters;
        const core::Vector3Double probeCore = core::normalizeVector(
            core::addVectors(alpineCoreDirection, core::scaleVector(alpineEastTangent, offsetRadians)));
        const glm::dvec3 probeDirection{probeCore.coordinateX, probeCore.coordinateY, probeCore.coordinateZ};
        std::uint32_t hintCool = surfaceExplorer::invalidDelaunayTriangleHint;
        std::uint32_t hintZero = surfaceExplorer::invalidDelaunayTriangleHint;
        double coolElevation = 0.0;
        double zeroElevation = 0.0;
        const auto coolSample = surfaceExplorer::samplePlanetarySurfaceWithHint(
            *coolRelief->planetaryCells, probeDirection, hintCool, &coolElevation);
        const auto zeroSample = surfaceExplorer::samplePlanetarySurfaceWithHint(
            *zeroRelief->planetaryCells, probeDirection, hintZero, &zeroElevation);
        minimumSampledElevationMeters = std::min(minimumSampledElevationMeters, coolElevation);
        maximumSampledElevationMeters = std::max(maximumSampledElevationMeters, coolElevation);
        maximumRegionalDeltaMeters =
            std::max(maximumRegionalDeltaMeters, std::abs(coolSample.landformEvaluation.elevationDeltaMeters));
        maximumParityDriftMeters = std::max(maximumParityDriftMeters, std::abs(coolElevation - zeroElevation));
        observedRegionalLandscapeActive =
            observedRegionalLandscapeActive ||
            (coolSample.landformEvaluation.applied && coolSample.landformEvaluation.usedRegionalLandscapeSolver);
        if (coolSample.liquidMassFraction != 0.0f ||
            glm::length(coolSample.matteAlbedoRgb - zeroSample.matteAlbedoRgb) > 1.0e-5f) {
            std::fprintf(stderr,
                         "[FAIL] SurfaceAccessibleMeltGateTests: cool alpine sample leaked melt or optics drift "
                         "(liquid=%.4f albedoDiff=%.6f)\n",
                         static_cast<double>(coolSample.liquidMassFraction),
                         glm::length(coolSample.matteAlbedoRgb - zeroSample.matteAlbedoRgb));
            return false;
        }
    }
    const double reliefSpanMeters = maximumSampledElevationMeters - minimumSampledElevationMeters;
    if (!observedRegionalLandscapeActive || !(maximumRegionalDeltaMeters > 10.0) || !(reliefSpanMeters > 20.0) ||
        maximumParityDriftMeters > 1.0e-9) {
        std::fprintf(stderr,
                     "[FAIL] SurfaceAccessibleMeltGateTests: cool continent collapsed to flat terrain "
                     "(regionalActive=%d maxDelta=%.2f m span=%.2f m parityDrift=%.6e m)\n",
                     observedRegionalLandscapeActive ? 1 : 0, maximumRegionalDeltaMeters, reliefSpanMeters,
                     maximumParityDriftMeters);
        return false;
    }

    const glm::dvec3 alpineDirection{alpineCoreDirection.coordinateX, alpineCoreDirection.coordinateY,
                                     alpineCoreDirection.coordinateZ};
    const auto coolExplorer = surfaceExplorer::placeSurfaceExplorer(alpineDirection);
    const auto coolGroundReadings =
        surfaceSession::sampleSurfaceExplorerGroundReadings(coolRelief.get(), coolExplorer, radiusMeters);
    const auto coolColumnProperties =
        surfaceExplorer::readSurfaceColumnProperties(coolAnatexisSnapshot, alpineColumnIndex);
    const auto coolFlowColumn =
        surfaceFlowPatch::readAuthoritativeFlowColumnData(coolAnatexisSnapshot, alpineColumnIndex);
    const auto coolShallowMelt = seismicMechanics::sampleAuthoritativeShallowMeltAvailability(
        &coolAnatexisSnapshot, coolRelief.get(), alpineDirection);
    const auto coolDatum = surfaceExplorer::sampleAuthoritativeSurfaceDatum(coolAnatexisSnapshot, alpineCoreDirection);
    const auto coolSkinReading = planetView::inspectPosition(
        coolAnatexisSnapshot, core::scaleVector(alpineCoreDirection, coolDatum.surfaceRadiusMeters * (1.0 - 1.0e-12)));
    const auto coolDeepCrustReading = planetView::inspectPosition(
        coolAnatexisSnapshot, core::scaleVector(alpineCoreDirection, coolDatum.surfaceRadiusMeters - 5'000.0));
    const auto coolInventory = planetDiagnostics::readPlanetInventory(coolAnatexisSnapshot.columns());
    const auto coolPointOfInterestCatalog =
        planetPointOfInterest::extractPlanetPointsOfInterest(coolAnatexisSnapshot, 42U, false);
    const bool foundContinentalFaultPointOfInterest =
        std::ranges::any_of(coolPointOfInterestCatalog.pointsOfInterest,
                            [](const planetPointOfInterest::PlanetPointOfInterest& entry) noexcept {
                                return entry.category == planetPointOfInterest::PointOfInterestCategory::Fault;
                            });

    auto coolDeepPercolatingColumns = std::make_shared<simulation::planetColumns::PlanetColumns>(*coolAnatexisColumns);
    coolDeepPercolatingColumns->revision += 1U;
    coolDeepPercolatingColumns->surfaceLiquidFraction[alpineColumnIndex] = 0.45;
    const auto coolDeepPercolatingSnapshot =
        detail::wrapModifiedColumnsSnapshot(baseSnapshot, coolDeepPercolatingColumns);
    const auto coolElastic = seismicMechanics::sampleCrustalElasticPropertiesForCell(&coolDeepPercolatingSnapshot,
                                                                                     nullptr, alpineColumnIndex);
    if (coolGroundReadings.surfaceLiquidMassFraction != 0.0 || coolColumnProperties.liquidFraction != 0.0 ||
        coolFlowColumn.liquidMassFraction != 0.0 || coolFlowColumn.availableLiquidDepthMeters != 0.0 ||
        coolShallowMelt.hasAuthoritativeShallowMelt || !coolSkinReading.occupied ||
        coolSkinReading.liquidMassFraction != 0.0 || !coolDeepCrustReading.occupied ||
        std::abs(coolDeepCrustReading.liquidMassFraction - 0.30) > 1.0e-9 || !coolInventory.thermodynamics ||
        !(coolInventory.thermodynamics->liquidMassKilograms > 0.0) || !foundContinentalFaultPointOfInterest ||
        !(coolElastic.shearWaveSpeedMetersPerSecond > 500.0) || !(coolElastic.cohesionPascals > 0.0)) {
        std::fprintf(stderr,
                     "[FAIL] SurfaceAccessibleMeltGateTests: cool continental gate contract failed "
                     "(groundMelt=%.3f skinMelt=%.3f deepMelt=%.3f columnMelt=%.3f flowMelt=%.3f shallow=%d fault=%d "
                     "shearSpeed=%.1f)\n",
                     coolGroundReadings.surfaceLiquidMassFraction, coolSkinReading.liquidMassFraction,
                     coolDeepCrustReading.liquidMassFraction, coolColumnProperties.liquidFraction,
                     coolFlowColumn.liquidMassFraction, coolShallowMelt.hasAuthoritativeShallowMelt ? 1 : 0,
                     foundContinentalFaultPointOfInterest ? 1 : 0, coolElastic.shearWaveSpeedMetersPerSecond);
        return false;
    }

    // 2. Genuine hot magma ocean control (1500 K, H_L = 1 km, surfaceLiquidFraction = 0.80) must keep molten crust,
    //    magma optics suppression, live magma flow availability, zero-shear liquid elasticity, and 80% HUD melt active.
    auto magmaOceanColumns = std::make_shared<simulation::planetColumns::PlanetColumns>(baseColumns);
    magmaOceanColumns->revision += 215U;
    std::fill(magmaOceanColumns->surfaceTemperatureKelvin.begin(), magmaOceanColumns->surfaceTemperatureKelvin.end(),
              1'500.0);
    std::fill(magmaOceanColumns->crustTemperatureKelvin.begin(), magmaOceanColumns->crustTemperatureKelvin.end(),
              1'500.0);
    std::fill(magmaOceanColumns->lithosphereThicknessMeters.begin(),
              magmaOceanColumns->lithosphereThicknessMeters.end(), 1'000.0);
    std::fill(magmaOceanColumns->surfaceLiquidFraction.begin(), magmaOceanColumns->surfaceLiquidFraction.end(), 0.80);
    std::fill(magmaOceanColumns->waterMassKilograms.begin(), magmaOceanColumns->waterMassKilograms.end(), 0.0);
    const auto magmaOceanSnapshot = detail::wrapModifiedColumnsSnapshot(baseSnapshot, magmaOceanColumns);
    const auto magmaReliefData = surfaceExplorer::buildAuthoritativeCrustalReliefData(magmaOceanSnapshot, nullptr);
    const auto magmaRelief = surfaceExplorer::prepareSurfaceRelief(magmaOceanSnapshot);
    const auto magmaExplorer = surfaceExplorer::placeSurfaceExplorer(alpineDirection);
    const auto magmaGroundReadings =
        surfaceSession::sampleSurfaceExplorerGroundReadings(magmaRelief.get(), magmaExplorer, radiusMeters);
    const auto magmaColumnProperties =
        surfaceExplorer::readSurfaceColumnProperties(magmaOceanSnapshot, alpineColumnIndex);
    const auto magmaFlowColumn =
        surfaceFlowPatch::readAuthoritativeFlowColumnData(magmaOceanSnapshot, alpineColumnIndex);
    const auto magmaShallowMelt = seismicMechanics::sampleAuthoritativeShallowMeltAvailability(
        &magmaOceanSnapshot, magmaRelief.get(), alpineDirection);
    const auto magmaElastic =
        seismicMechanics::sampleCrustalElasticPropertiesForCell(&magmaOceanSnapshot, nullptr, alpineColumnIndex);
    const auto magmaDatum = surfaceExplorer::sampleAuthoritativeSurfaceDatum(magmaOceanSnapshot, alpineCoreDirection);
    const auto magmaSkinReading = planetView::inspectPosition(
        magmaOceanSnapshot, core::scaleVector(alpineCoreDirection, magmaDatum.surfaceRadiusMeters * (1.0 - 1.0e-12)));
    if (!magmaRelief || !magmaRelief->planetaryCells || !magmaReliefData.relief.hasAuthoritativeMoltenSurface ||
        magmaReliefData.relief.processFields.hasActiveMultiscaleLandforms ||
        std::abs(static_cast<double>(magmaReliefData.relief.cellLiquidMassFractions[alpineColumnIndex]) - 0.80) >
            1.0e-5 ||
        std::abs(magmaGroundReadings.surfaceLiquidMassFraction - 0.80) > 1.0e-4 ||
        std::abs(magmaColumnProperties.liquidFraction - 0.80) > 1.0e-9 ||
        std::abs(magmaFlowColumn.liquidMassFraction - 0.80) > 1.0e-9 ||
        !(magmaFlowColumn.availableLiquidDepthMeters > 0.0) || !magmaShallowMelt.hasAuthoritativeShallowMelt ||
        magmaElastic.shearWaveSpeedMetersPerSecond != 0.0 || !magmaSkinReading.occupied ||
        std::abs(magmaSkinReading.liquidMassFraction - 0.80) > 1.0e-9) {
        std::fprintf(stderr,
                     "[FAIL] SurfaceAccessibleMeltGateTests: hot magma ocean control regression "
                     "(hasMolten=%d activeLandforms=%d groundMelt=%.3f skinMelt=%.3f flowDepth=%.2f shallow=%d "
                     "shearSpeed=%.1f)\n",
                     magmaReliefData.relief.hasAuthoritativeMoltenSurface ? 1 : 0,
                     magmaReliefData.relief.processFields.hasActiveMultiscaleLandforms ? 1 : 0,
                     magmaGroundReadings.surfaceLiquidMassFraction, magmaSkinReading.liquidMassFraction,
                     magmaFlowColumn.availableLiquidDepthMeters, magmaShallowMelt.hasAuthoritativeShallowMelt ? 1 : 0,
                     magmaElastic.shearWaveSpeedMetersPerSecond);
        return false;
    }

    // 3. Thin fresh rift lid control (500 K, H_L = 2 km, surfaceLiquidFraction = 0.50) must retain surface-accessible
    //    molten behavior because H_L < 5 km exposes shallow rift melt.
    auto thinRiftColumns = std::make_shared<simulation::planetColumns::PlanetColumns>(*magmaOceanColumns);
    thinRiftColumns->revision += 1U;
    std::fill(thinRiftColumns->surfaceTemperatureKelvin.begin(), thinRiftColumns->surfaceTemperatureKelvin.end(),
              500.0);
    std::fill(thinRiftColumns->lithosphereThicknessMeters.begin(), thinRiftColumns->lithosphereThicknessMeters.end(),
              2'000.0);
    std::fill(thinRiftColumns->surfaceLiquidFraction.begin(), thinRiftColumns->surfaceLiquidFraction.end(), 0.50);
    const auto thinRiftSnapshot = detail::wrapModifiedColumnsSnapshot(baseSnapshot, thinRiftColumns);
    const auto thinRiftRelief = surfaceExplorer::prepareSurfaceRelief(thinRiftSnapshot);
    const auto thinRiftExplorer = surfaceExplorer::placeSurfaceExplorer(alpineDirection);
    const auto thinRiftGround =
        surfaceSession::sampleSurfaceExplorerGroundReadings(thinRiftRelief.get(), thinRiftExplorer, radiusMeters);
    if (!thinRiftRelief || !thinRiftRelief->planetaryCells ||
        !thinRiftRelief->planetaryCells->hasAuthoritativeMoltenSurface ||
        std::abs(thinRiftGround.surfaceLiquidMassFraction - 0.50) > 1.0e-4) {
        std::fprintf(stderr,
                     "[FAIL] SurfaceAccessibleMeltGateTests: thin fresh rift lid failed to expose surface melt "
                     "(groundMelt=%.3f)\n",
                     thinRiftGround.surfaceLiquidMassFraction);
        return false;
    }

    const glm::dvec3 alpineEast{alpineEastTangent.coordinateX, alpineEastTangent.coordinateY,
                                alpineEastTangent.coordinateZ};
    if (!detail::verifyLocalSurfaceFlowOverlayMeltPropagation(coolRelief, magmaRelief, alpineDirection, alpineEast,
                                                              radiusMeters)) {
        return false;
    }

    return true;
}

} // namespace derivean::engine::test
