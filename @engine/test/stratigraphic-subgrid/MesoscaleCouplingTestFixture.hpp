#pragma once

#include "column-stratigraphy/fn/ColumnStratigraphyAccess.hpp"
#include "planet-columns/fn/SyncPlanetColumnStratigraphy.hpp"
#include "planet-run/schema/PlanetModel.hpp"
#include "planet-run/schema/Snapshot.hpp"
#include "regional-landscape/fn/SampleMesoscaleStratifiedTile.hpp"
#include "surface-relief/fn/SphericalTangentFrame.hpp"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <glm/geometric.hpp>
#include <memory>
#include <stop_token>

namespace derivean::engine::test::detail {

[[nodiscard]] inline glm::dvec3 offsetDirectionOnSphere(const glm::dvec3& originUnit, double radiusMeters,
                                                        double eastMeters, double northMeters) noexcept {
    glm::dvec3 eastUnit{1.0, 0.0, 0.0};
    glm::dvec3 northUnit{0.0, 1.0, 0.0};
    surfaceExplorer::detail::computeSphericalEastNorthAxes(originUnit, eastUnit, northUnit);
    return glm::normalize(originUnit + (eastMeters / radiusMeters) * eastUnit +
                          (northMeters / radiusMeters) * northUnit);
}

// Verifies breakline-preserving reconstruction eliminates Catmull-Rom Gibbs ringing across sharp 40 m scarps/benches.
[[nodiscard]] inline bool verifyBreaklineAntiGibbsSharpness() {
    using namespace derivean::engine::regionalLandscape;
    MesoscaleStratifiedTileData syntheticTile{};
    syntheticTile.uniformZero = false;
    syntheticTile.gridSide = 16U;
    syntheticTile.coreOffset = 2U;
    syntheticTile.coreCells = 12U;
    syntheticTile.nodeSpacingMeters = 16.0;
    syntheticTile.nodes.resize(16U * 16U);

    for (std::uint32_t rowIndex = 0U; rowIndex < 16U; ++rowIndex) {
        for (std::uint32_t columnIndex = 0U; columnIndex < 16U; ++columnIndex) {
            const bool isUpperBench = columnIndex >= 8U;
            syntheticTile.nodes[rowIndex * 16U + columnIndex] = MesoscaleStratifiedNode{
                .mesoscaleElevationDeltaMeters = isUpperBench ? 40.0f : 0.0f,
                .exposedHorizonIndex = isUpperBench ? std::uint16_t{2U} : std::uint16_t{1U},
                .breaklineStrengthByte = 255U,
            };
        }
    }

    double minimumObservedMeters = 1.0e9;
    double maximumObservedMeters = -1.0e9;
    double maximumSlopePerMeter = 0.0;
    for (int sampleStep = 0; sampleStep <= 100; ++sampleStep) {
        const double gridU = 6.0 + 4.0 * (static_cast<double>(sampleStep) / 100.0);
        const RegionalTileBlendWeight weight{
            .localGridU = gridU,
            .localGridV = 8.0,
            .localGridUGradientEastNorth = {1.0 / 16.0, 0.0},
            .localGridVGradientEastNorth = {0.0, 1.0 / 16.0},
            .weight = 1.0,
        };
        const MesoscaleStratifiedSample sample = sampleSingleMesoscaleStratifiedTile(syntheticTile, weight);
        minimumObservedMeters = std::min(minimumObservedMeters, sample.elevationDeltaMeters);
        maximumObservedMeters = std::max(maximumObservedMeters, sample.elevationDeltaMeters);
        maximumSlopePerMeter = std::max(maximumSlopePerMeter, glm::length(sample.gradientEastNorth));
    }
    if (!(minimumObservedMeters >= -1.0e-9 && maximumObservedMeters <= 40.0 + 1.0e-9 && maximumSlopePerMeter > 2.0)) {
        std::printf("[MesoscaleCoupling] FAIL: breakline overshoot min=%.4f max=%.4f slope=%.2f\n",
                    minimumObservedMeters, maximumObservedMeters, maximumSlopePerMeter);
        return false;
    }
    return true;
}

// Builds a stratified mountain PlanetRun snapshot with alternating sealing/permeable/competent strata, tectonic
// convergence, brittle damage, and active precipitation for end-to-end 500 m -> 2 km -> 16 m -> InspectPosition tests.
[[nodiscard]] inline planetRun::Snapshot buildStratifiedMountainSnapshot(core::WorkQueue& workQueue) {
    using namespace derivean::simulation::columnStratigraphy;
    using namespace derivean::simulation::planetColumns;
    planetRun::Configuration configuration{};
    configuration.seed = 2026U;
    configuration.surfaceRefinements = 4U;
    configuration.stepCount = 4'568U;
    configuration.targetStep = 0U;
    const auto baseResult = planetRun::PlanetModel::initialize(configuration, 573U, std::stop_token{}, workQueue);
    if (!baseResult || !*baseResult || !(*baseResult)->columns()) {
        return {};
    }

    const planetRun::Snapshot& baseSnapshot = **baseResult;
    auto columns = std::make_shared<PlanetColumns>(*baseSnapshot.columns());
    const std::uint32_t cellCount = columns->columnCount();
    const auto& grid = *columns->grid;
    const glm::dvec3 highlandCenter = glm::normalize(glm::dvec3{1.0, 0.15, 0.12});

    initializeColumnStratigraphyState(columns->stratigraphy, cellCount, 4U);
    columns->parameters.enableAtmosphere = true;
    columns->atmosphere.surfacePressurePascals = 101'325.0;
    columns->atmosphere.scaleHeightMeters = 8'500.0;
    columns->atmosphere.atmosphericNitrogenMassKilograms = 3.9e18;
    columns->atmosphere.atmosphericOxygenMassKilograms = 1.1e18;
    columns->atmosphere.atmosphericWaterVaporMassKilograms = 1.3e16;

    for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        const auto& cellDirection = grid.cellDirections[cellIndex];
        const glm::dvec3 direction{cellDirection.coordinateX, cellDirection.coordinateY, cellDirection.coordinateZ};
        const double angle = std::acos(std::clamp(glm::dot(direction, highlandCenter), -1.0, 1.0));
        const double highlandBell = std::exp(-(angle * angle) / (0.55 * 0.55));
        const double area = grid.cellAreasSquareMeters[cellIndex];
        const double eastOffset = direction.z - highlandCenter.z;

        columns->surfaceTemperatureKelvin[cellIndex] = 288.0 - 8.0 * highlandBell;
        columns->crustTemperatureKelvin[cellIndex] = 380.0;
        columns->surfaceLiquidFraction[cellIndex] = 0.0;
        columns->brittleDamage[cellIndex] = std::clamp(0.75 * highlandBell, 0.0, 1.0);
        columns->strainRatePerSecond[cellIndex] = 2.4e-15 * highlandBell;
        columns->lithosphereFabric[cellIndex] = 0.85 * highlandBell;
        columns->plateVelocityEastMetersPerSecond[cellIndex] = -0.06 * std::tanh(eastOffset * 8.0);
        columns->plateVelocityNorthMetersPerSecond[cellIndex] = 0.012 * highlandBell;
        columns->waterMassKilograms[cellIndex] = highlandBell < 0.25 ? (2'000.0 * 1'000.0 * area) : 0.0;

        columns->stratigraphy.activeUnitCount[cellIndex] = 4U;
        writeStratigraphicHorizonUnit(
            columns->stratigraphy, cellIndex, 0U,
            StratigraphicHorizonUnit{
                .maficSilicateMassPerAreaKilogramsPerSquareMeter = 3.0e7,
                .felsicSilicateMassPerAreaKilogramsPerSquareMeter = 5.5e7 * (0.2 + 0.8 * highlandBell),
                .porosityFraction = 0.01F,
                .cementationFraction = 0.96F,
            });
        writeStratigraphicHorizonUnit(columns->stratigraphy, cellIndex, 1U,
                                      StratigraphicHorizonUnit{
                                          .maficSilicateMassPerAreaKilogramsPerSquareMeter = 8.0e4,
                                          .felsicSilicateMassPerAreaKilogramsPerSquareMeter = 2.6e5,
                                          .fineClasticMassPerAreaKilogramsPerSquareMeter = 3.2e5,
                                          .poreFluidMassPerAreaKilogramsPerSquareMeter = 4.0e3,
                                          .porosityFraction = 0.02F,
                                          .cementationFraction = 0.80F,
                                      });
        writeStratigraphicHorizonUnit(columns->stratigraphy, cellIndex, 2U,
                                      StratigraphicHorizonUnit{
                                          .maficSilicateMassPerAreaKilogramsPerSquareMeter = 2.0e4,
                                          .felsicSilicateMassPerAreaKilogramsPerSquareMeter = 1.6e5,
                                          .coarseClasticMassPerAreaKilogramsPerSquareMeter = 1.7e5,
                                          .poreFluidMassPerAreaKilogramsPerSquareMeter = 3.2e4,
                                          .porosityFraction = 0.30F,
                                          .cementationFraction = 0.24F,
                                          .depositionLocalizationFraction = 0.35F,
                                          .transportSourceAzimuthRadians = 0.5F,
                                      });
        writeStratigraphicHorizonUnit(columns->stratigraphy, cellIndex, 3U,
                                      StratigraphicHorizonUnit{
                                          .maficSilicateMassPerAreaKilogramsPerSquareMeter = 1.4e4,
                                          .felsicSilicateMassPerAreaKilogramsPerSquareMeter = 2.6e4,
                                          .porosityFraction = 0.04F,
                                          .cementationFraction = 0.92F,
                                      });
    }
    refreshAllDerivedColumnAggregatesFromStratigraphy(*columns, &workQueue);
    for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        const auto& cellDirection = grid.cellDirections[cellIndex];
        const glm::dvec3 direction{cellDirection.coordinateX, cellDirection.coordinateY, cellDirection.coordinateZ};
        const double angle = std::acos(std::clamp(glm::dot(direction, highlandCenter), -1.0, 1.0));
        const double highlandBell = std::exp(-(angle * angle) / (0.55 * 0.55));
        columns->elevationMeters[cellIndex] = 2'400.0 * highlandBell - 1'800.0 * (1.0 - highlandBell);
    }
    columns->revision += 12U;

    auto sampleCopy = std::make_shared<std::remove_cvref_t<decltype(*baseSnapshot.sample)>>(*baseSnapshot.sample);
    sampleCopy->columns = columns;
    planetRun::Snapshot snapshot = baseSnapshot;
    snapshot.sample = sampleCopy;
    return snapshot;
}

} // namespace derivean::engine::test::detail
