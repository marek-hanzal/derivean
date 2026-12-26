#pragma once

#include "column-biosphere/fn/EvaluateColumnVegetationTraits.hpp"
#include "math/fn/Smoothstep.hpp"
#include "planet-columns/fn/ColumnCrustProperties.hpp"
#include "planet-columns/fn/DeterministicColumnChunks.hpp"
#include "planet-columns/schema/PlanetColumns.hpp"
#include "surface-relief/constant/GeologicalMaterialOpticsConstants.hpp"
#include "surface-relief/fn/InternalFastOrbitalLiveMoisture.hpp"
#include "surface-relief/fn/PopulateColumnLithologyProcessFields.hpp"
#include "surface-relief/schema/PlanetarySurfaceRelief.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <glm/common.hpp>
#include <glm/vec3.hpp>

namespace derivean::engine::surfaceExplorer::detail {

// Evaluates a fast, zero-PDE per-column orbital diffuse albedo directly from committed PlanetColumns state
// (basalt/felsic/iron crust, crust age, clastics, carbonate, biogenic reefs, evaporites, volcanic edifices,
// pedogenic soil, terrestrial vegetation biomass, and moisture-gated polar snowpack) during live Deep-Time playback.
[[nodiscard]] inline glm::vec3 evaluateFastOrbitalLiveColumnAlbedoRgb(
    const simulation::planetColumns::PlanetColumns& columns, std::uint32_t columnIndex, double cellAreaSquareMeters,
    double waterDepthMeters, double surfaceTemperatureKelvin, double liquidMassFraction, bool hasAtmosphere,
    double snowMoistureSupply, double oxygenationFactor, const glm::vec3& fallbackBaseAlbedoRgb) noexcept {
    if (!std::isfinite(surfaceTemperatureKelvin) || !std::isfinite(liquidMassFraction) ||
        surfaceTemperatureKelvin > geologicalOpticsHotGuardUpperKelvin ||
        liquidMassFraction > geologicalOpticsLiquidGuardUpperFraction) {
        return fallbackBaseAlbedoRgb;
    }

    const double temperatureFade =
        1.0 - simulation::math::evaluateSmoothStep(geologicalOpticsHotGuardLowerKelvin,
                                                   geologicalOpticsHotGuardUpperKelvin, surfaceTemperatureKelvin);
    const double meltFade =
        1.0 - simulation::math::evaluateSmoothStep(geologicalOpticsLiquidGuardLowerFraction,
                                                   geologicalOpticsLiquidGuardUpperFraction, liquidMassFraction);
    const double solidGeologyWeight = std::clamp(temperatureFade * meltFade, 0.0, 1.0);
    if (!(solidGeologyWeight > 1.0e-5)) {
        return fallbackBaseAlbedoRgb;
    }

    const auto bulkCrust = simulation::planetColumns::computeColumnCrustBulkProperties(columns, columnIndex);
    const double felsicWeight = std::pow(std::clamp(bulkCrust.felsicSilicateFraction, 0.0, 1.0), 1.35);
    const double ironFraction = std::clamp(bulkCrust.ironMassFraction, 0.0, 1.0);
    const double crustAgeSeconds = readSafeColumnFieldValue(columns.crustAgeSeconds, columnIndex);
    const double basaltFreshness =
        (columnIndex < columns.crustAgeSeconds.size() && std::isfinite(columns.crustAgeSeconds[columnIndex]) &&
         crustAgeSeconds >= 0.0)
            ? (1.0 - simulation::math::evaluateSmoothStep(freshBasaltAgeLowerSeconds, freshBasaltAgeUpperSeconds,
                                                          crustAgeSeconds))
            : 0.0;
    const double weatheringWeight =
        (hasAtmosphere ? 0.65 : 0.25) * (1.0 - 0.85 * std::clamp(basaltFreshness, 0.0, 1.0));
    const glm::vec3 maficAlbedo =
        glm::mix(freshMaficBasaltAlbedoRgb, weatheredMaficRegolithAlbedoRgb, static_cast<float>(weatheringWeight));
    glm::vec3 surfaceAlbedo = glm::mix(maficAlbedo, coolFelsicGraniteAlbedoRgb, static_cast<float>(felsicWeight));
    if (ironFraction > 1.0e-4) {
        surfaceAlbedo = glm::mix(surfaceAlbedo, metallicIronCrustAlbedoRgb,
                                 static_cast<float>(std::clamp(ironFraction * 2.5, 0.0, 0.85)));
    }

    const double inverseArea =
        (std::isfinite(cellAreaSquareMeters) && cellAreaSquareMeters > 0.0) ? (1.0 / cellAreaSquareMeters) : 0.0;
    const double coarseMeters =
        (std::max(0.0, readSafeColumnFieldValue(columns.coarseSiliciclasticMassKilograms, columnIndex)) * inverseArea) /
        coarseSiliciclasticDensityKilogramsPerCubicMeter;
    const double fineMeters =
        (std::max(0.0, readSafeColumnFieldValue(columns.fineSiliciclasticMassKilograms, columnIndex)) * inverseArea) /
        fineSiliciclasticDensityKilogramsPerCubicMeter;
    const double carbonateMeters =
        (std::max(0.0, readSafeColumnFieldValue(columns.crustCarbonateCarbonDioxideMassKilograms, columnIndex)) *
         calciumCarbonateToCarbonDioxideMassRatio * inverseArea) /
        carbonateRockDensityKilogramsPerCubicMeter;
    const double biogenicCarbonateMeters =
        (std::max(0.0, readSafeColumnFieldValue(columns.biogenicCarbonateCarbonDioxideMassKilograms, columnIndex)) *
         calciumCarbonateToCarbonDioxideMassRatio * inverseArea) /
        carbonateRockDensityKilogramsPerCubicMeter;
    const double sedimentaryMeters = coarseMeters + fineMeters + carbonateMeters;
    const double sedimentaryWeight = simulation::math::evaluateSmoothStep(8.0, 95.0, sedimentaryMeters);
    if (sedimentaryWeight > 1.0e-4 && sedimentaryMeters > 1.0e-3) {
        const double inverseSediment = 1.0 / sedimentaryMeters;
        const glm::vec3 sandstoneAlbedo =
            glm::mix(anoxicDrabSandstoneAlbedoRgb, buffQuartzSandstoneAlbedoRgb, static_cast<float>(oxygenationFactor));
        const glm::vec3 shaleAlbedo = glm::mix(humidDarkShaleAlbedoRgb, aridVariegatedShaleAlbedoRgb,
                                               static_cast<float>(0.45 * oxygenationFactor));
        const double fossilReefWeight = simulation::math::evaluateSmoothStep(2.0, 20.0, biogenicCarbonateMeters);
        const glm::vec3 carbonateAlbedo = glm::mix(weatheredKarstLimestoneAlbedoRgb, fossilReefLimestoneAlbedoRgb,
                                                   static_cast<float>(0.75 * fossilReefWeight));
        const glm::vec3 sedimentAlbedo = static_cast<float>(coarseMeters * inverseSediment) * sandstoneAlbedo +
                                         static_cast<float>(fineMeters * inverseSediment) * shaleAlbedo +
                                         static_cast<float>(carbonateMeters * inverseSediment) * carbonateAlbedo;
        surfaceAlbedo = glm::mix(surfaceAlbedo, sedimentAlbedo, static_cast<float>(0.78 * sedimentaryWeight));
    }

    if (waterDepthMeters > 0.0) {
        const double shallowReefRetention =
            1.0 - simulation::math::evaluateSmoothStep(submergedReefOpticsFullDepthMeters,
                                                       submergedReefOpticsCutoffDepthMeters, waterDepthMeters);
        const double reefWeight =
            simulation::math::evaluateSmoothStep(0.2, 8.0, biogenicCarbonateMeters) * shallowReefRetention;
        if (reefWeight > 1.0e-4) {
            surfaceAlbedo =
                glm::mix(surfaceAlbedo, biogenicReefCoralSandAlbedoRgb, static_cast<float>(0.85 * reefWeight));
        }
        return glm::mix(fallbackBaseAlbedoRgb, glm::clamp(surfaceAlbedo, glm::vec3{0.015f}, glm::vec3{0.95f}),
                        static_cast<float>(solidGeologyWeight));
    }

    const double maficVolcanicMeters =
        std::max(0.0, readSafeColumnFieldValue(columns.maficVolcanicEdificeThicknessMeters, columnIndex));
    const double felsicVolcanicMeters =
        std::max(0.0, readSafeColumnFieldValue(columns.felsicVolcanicEdificeThicknessMeters, columnIndex));
    const double totalVolcanicMeters = maficVolcanicMeters + felsicVolcanicMeters;
    if (totalVolcanicMeters > 100.0) {
        const double volcanicWeight = simulation::math::evaluateSmoothStep(150.0, 2'500.0, totalVolcanicMeters);
        const double felsicVolcanicShare = felsicVolcanicMeters / totalVolcanicMeters;
        const glm::vec3 volcanicAlbedo =
            glm::mix(oxidizedBasaltScoriaAlbedoRgb, andesiticTuffAlbedoRgb, static_cast<float>(felsicVolcanicShare));
        surfaceAlbedo = glm::mix(surfaceAlbedo, volcanicAlbedo, static_cast<float>(0.55 * volcanicWeight));
    }

    const double evaporiteMeters =
        std::max(0.0, readSafeColumnFieldValue(columns.evaporiteThicknessMeters, columnIndex));
    const double evaporiteWeight = simulation::math::evaluateSmoothStep(0.2, 4.0, evaporiteMeters);
    if (evaporiteWeight > 1.0e-4) {
        const glm::vec3 saltAlbedo =
            glm::mix(aridEvaporitePlayaAlbedoRgb, evaporiteSaltPolygonAlbedoRgb, static_cast<float>(evaporiteWeight));
        surfaceAlbedo = glm::mix(surfaceAlbedo, saltAlbedo, static_cast<float>(0.90 * evaporiteWeight));
    }

    const double soilThicknessMeters =
        (std::max(0.0, readSafeColumnFieldValue(columns.soilRegolithMassKilograms, columnIndex)) * inverseArea) /
        soilRegolithDensityKilogramsPerCubicMeter;
    const double biomassDensity =
        std::max(0.0, readSafeColumnFieldValue(columns.vegetationCarbonMassKilograms, columnIndex)) * inverseArea;
    double borealCanopyMask = 0.0;
    const double biosphereMask = (1.0 - simulation::math::evaluateSmoothStep(340.0, 420.0, surfaceTemperatureKelvin)) *
                                 (1.0 - simulation::math::evaluateSmoothStep(0.15, 0.75, evaporiteWeight));
    if (biosphereMask > 1.0e-4 && (soilThicknessMeters > 1.0e-4 || biomassDensity > 1.0e-4)) {
        const auto vegetationTraits = simulation::columnBiosphere::evaluateColumnVegetationTraits(biomassDensity);
        if (soilThicknessMeters > 1.0e-4) {
            const double soilBlend =
                std::clamp(simulation::math::evaluateSmoothStep(0.02, 0.85, soilThicknessMeters) *
                               (0.20 + 0.65 * vegetationTraits.canopyCoverFraction) * biosphereMask,
                           0.0, 0.78);
            surfaceAlbedo = glm::mix(surfaceAlbedo, organicHumusSoilAlbedoRgb, static_cast<float>(soilBlend));
        }
        if (biomassDensity > 1.0e-4) {
            const double meadowBlend = simulation::math::evaluateSmoothStep(0.12, 0.65, biomassDensity);
            const glm::vec3 openGroundcover =
                glm::mix(tundraMossLichenAlbedoRgb, humidMeadowGrassAlbedoRgb, static_cast<float>(meadowBlend));
            const double borealFactor =
                1.0 - simulation::math::evaluateSmoothStep(271.0, 282.0, surfaceTemperatureKelvin);
            const glm::vec3 woodland = glm::mix(temperateWoodlandCanopyAlbedoRgb, borealConiferCanopyAlbedoRgb,
                                                static_cast<float>(borealFactor));
            const glm::vec3 canopyAlbedo =
                glm::mix(openGroundcover, woodland, static_cast<float>(vegetationTraits.woodyFraction));
            const double vegetationBlend =
                std::clamp(vegetationTraits.canopyCoverFraction *
                               simulation::math::evaluateSmoothStep(0.02, 0.15, biomassDensity) * biosphereMask,
                           0.0, 0.92);
            surfaceAlbedo = glm::mix(surfaceAlbedo, canopyAlbedo, static_cast<float>(vegetationBlend));
            borealCanopyMask = std::clamp(
                vegetationTraits.woodyFraction * vegetationTraits.canopyCoverFraction * biosphereMask, 0.0, 1.0);
        }
    }

    if (hasAtmosphere && std::isfinite(snowMoistureSupply) && snowMoistureSupply > 1.0e-4 &&
        surfaceTemperatureKelvin < snowAltitudeCoolingUpperKelvin) {
        const double snowWeight =
            (1.0 - simulation::math::evaluateSmoothStep(snowAltitudeCoolingLowerKelvin, snowAltitudeCoolingUpperKelvin,
                                                        surfaceTemperatureKelvin)) *
            std::clamp(snowMoistureSupply, 0.0, 1.0) * (1.0 - 0.85 * evaporiteWeight);
        if (snowWeight > 1.0e-4) {
            const glm::vec3 snowTarget =
                glm::mix(alpineFineSnowpackAlbedoRgb, borealConiferCanopyAlbedoRgb,
                         static_cast<float>(0.42 * borealCanopyMask * (1.0 - 0.55 * snowWeight)));
            surfaceAlbedo = glm::mix(surfaceAlbedo, snowTarget, static_cast<float>(std::clamp(snowWeight, 0.0, 1.0)));
        }
    }

    return glm::mix(fallbackBaseAlbedoRgb, glm::clamp(surfaceAlbedo, glm::vec3{0.015f}, glm::vec3{0.95f}),
                    static_cast<float>(solidGeologyWeight));
}

inline void populateFastOrbitalLivePlaybackAlbedo(const simulation::planetColumns::PlanetColumns& columns,
                                                  bool anySurfaceWater, std::size_t chunkSize,
                                                  core::WorkQueue* workQueue, PlanetarySurfaceRelief& reliefInOut) {
    if (!columns.grid || columns.columnCount() == 0U) {
        return;
    }
    const auto& grid = *columns.grid;
    const std::uint32_t cellCount = columns.columnCount();
    const bool hasAtmosphere = columns.parameters.enableAtmosphere && columns.atmosphere.surfacePressurePascals > 0.0;
    const double oxygenationFactor =
        hasAtmosphere
            ? simulation::math::evaluateSmoothStep(redbedOxygenationLowerPascals, redbedOxygenationUpperPascals,
                                                   std::max(0.0, columns.atmosphere.oxygenPartialPressurePascals))
            : 0.0;
    const FastOrbitalLiveSnowMoistureContext snowMoistureContext =
        computeFastOrbitalLiveSnowMoistureContext(columns, hasAtmosphere, anySurfaceWater);

    simulation::planetColumns::dispatchDeterministicChunks(
        cellCount, chunkSize, workQueue, [&](std::size_t, std::size_t beginIndex, std::size_t endIndex) noexcept {
            for (std::size_t index = beginIndex; index < endIndex; ++index) {
                const auto columnIndex = static_cast<std::uint32_t>(index);
                const double cellArea =
                    columnIndex < grid.cellAreasSquareMeters.size() ? grid.cellAreasSquareMeters[columnIndex] : 0.0;
                const double waterDepthMeters =
                    columnIndex < reliefInOut.hydrosphere.cellWaterDepthMeters.size()
                        ? std::max(0.0, static_cast<double>(reliefInOut.hydrosphere.cellWaterDepthMeters[columnIndex]))
                        : 0.0;
                const double temperatureKelvin =
                    static_cast<double>(reliefInOut.cellSurfaceTemperaturesKelvin[columnIndex]);
                const double liquidFraction = static_cast<double>(reliefInOut.cellLiquidMassFractions[columnIndex]);
                const double snowMoistureSupply =
                    (hasAtmosphere && !(waterDepthMeters > 0.0) && temperatureKelvin < snowAltitudeCoolingUpperKelvin)
                        ? evaluateFastOrbitalLiveColumnSnowMoistureSupply(columns, snowMoistureContext, columnIndex)
                        : 0.0;
                reliefInOut.cellMatteAlbedoRgb[columnIndex] = evaluateFastOrbitalLiveColumnAlbedoRgb(
                    columns, columnIndex, cellArea, waterDepthMeters, temperatureKelvin, liquidFraction, hasAtmosphere,
                    snowMoistureSupply, oxygenationFactor, reliefInOut.cellMatteAlbedoRgb[columnIndex]);
            }
        });
}

} // namespace derivean::engine::surfaceExplorer::detail
