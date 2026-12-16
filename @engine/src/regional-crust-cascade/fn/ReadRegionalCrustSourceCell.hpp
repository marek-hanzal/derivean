#pragma once

#include "regional-crust-cascade/fn/ReadSurfaceCapMeltingWindow.hpp"
#include "regional-crust-cascade/schema/RegionalCrustSourceView.hpp"
#include "surface-relief/fn/ExtractSingleCrustalCellRelief.hpp"
#include "thermodynamics/fn/ComponentLaws.hpp"
#include "vector/fn/GeographicTangents.hpp"
#include "vector/fn/Vector3DoubleOperations.hpp"
#include "vector/schema/Vector3Double.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>

namespace derivean::engine::regionalCrustCascade {

struct ExtractedSourceCellFields {
    double elevationMeters = 0.0;
    double horizonElevationMeters = 0.0;
    float plasticDamage = 0.0f;
    float skinTemperatureKelvin = 0.0f;
    float strainRateInvariantPerSecond = 0.0f;
    float emplacedFluidThicknessMeters = 0.0f;
    float surfaceFluidDensityKilogramsPerCubicMeter = 2'950.0f;
    float surfaceFluidViscosityPascalSeconds = 100.0f;
    float surfaceRockCohesionPascals = 20.0e6f;
    float surfaceThermalExpansionPerKelvin = 3.0e-5f;
    float surfaceBulkModulusPascals = 75.0e9f;
    float surfaceSolidusKelvin = 1'320.0f;
    float surfaceLiquidusKelvin = 1'520.0f;
    float surfaceThermalEmissivity = 0.92f;
    float totalCrustalThicknessMeters = 12'000.0f;
    core::Vector3Double plateVelocity3DMetersPerSecond{0.0, 0.0, 0.0};
    surfaceExplorer::CellStratigraphySummary stratigraphy{};
};

// Reads authoritative L_surface cell fields identically whether backed by PlanetarySurfaceRelief's extracted vectors
// or lazily evaluated directly from CrustalSurfaceState in UnifiedAuthoritativeElevationSampler.
[[nodiscard]] inline ExtractedSourceCellFields readRegionalCrustSourceCell(
    const RegionalCrustSourceView& sourceView, const simulation::crustalSurface::SpeciesPropertyLookup& speciesLookup,
    std::uint32_t cellIndex) noexcept {
    ExtractedSourceCellFields fields{};
    if (sourceView.surfaceGrid == nullptr || cellIndex >= sourceView.surfaceGrid->totalCellCount) {
        return fields;
    }

    const std::size_t cellCount = sourceView.surfaceGrid->totalCellCount;
    if (sourceView.cellElevationsMeters.size() == cellCount) {
        fields.elevationMeters = sourceView.cellElevationsMeters[cellIndex];
        fields.horizonElevationMeters = sourceView.cellHorizonElevationsMeters.size() == cellCount
                                            ? sourceView.cellHorizonElevationsMeters[cellIndex]
                                            : fields.elevationMeters;
        fields.plasticDamage =
            sourceView.cellPlasticDamages.size() == cellCount ? sourceView.cellPlasticDamages[cellIndex] : 0.0f;
        fields.skinTemperatureKelvin = sourceView.cellSurfaceTemperaturesKelvin.size() == cellCount
                                           ? sourceView.cellSurfaceTemperaturesKelvin[cellIndex]
                                           : 0.0f;
        if (sourceView.cellStratigraphy.size() == cellCount) {
            fields.stratigraphy = sourceView.cellStratigraphy[cellIndex];
        } else {
            fields.stratigraphy.layerCompetence = {0.75f, 0.75f, 0.75f, 0.75f};
        }
    } else if (sourceView.crustalSurface != nullptr && sourceView.opticalLookup != nullptr) {
        const auto summary = surfaceExplorer::extractSingleCrustalCellReliefSummary(
            *sourceView.crustalSurface, *sourceView.surfaceGrid, speciesLookup, *sourceView.opticalLookup,
            sourceView.planetRadiusMeters, cellIndex);
        fields.elevationMeters = summary.elevationMeters;
        fields.horizonElevationMeters = summary.horizonElevationMeters;
        fields.plasticDamage = summary.plasticDamage;
        fields.skinTemperatureKelvin = static_cast<float>(summary.skinTemperatureKelvin);
        fields.stratigraphy = summary.stratigraphy;
    }

    if (sourceView.crustalSurface != nullptr && sourceView.crustalSurface->cellCount == cellCount) {
        const auto& crustal = *sourceView.crustalSurface;
        if (cellIndex < crustal.strainRateInvariantPerSecond.size() &&
            std::isfinite(crustal.strainRateInvariantPerSecond[cellIndex])) {
            fields.strainRateInvariantPerSecond = std::max(crustal.strainRateInvariantPerSecond[cellIndex], 0.0f);
        }
        if (cellIndex < crustal.emplacedSurfaceFluidThicknessMeters.size() &&
            std::isfinite(crustal.emplacedSurfaceFluidThicknessMeters[cellIndex])) {
            fields.emplacedFluidThicknessMeters =
                std::max(crustal.emplacedSurfaceFluidThicknessMeters[cellIndex], 0.0f);
        }
        if (cellIndex < crustal.plateVelocityEastMetersPerSecond.size() &&
            cellIndex < crustal.plateVelocityNorthMetersPerSecond.size()) {
            const float rawEast = crustal.plateVelocityEastMetersPerSecond[cellIndex];
            const float rawNorth = crustal.plateVelocityNorthMetersPerSecond[cellIndex];
            const double velocityEast = std::isfinite(rawEast) ? static_cast<double>(rawEast) : 0.0;
            const double velocityNorth = std::isfinite(rawNorth) ? static_cast<double>(rawNorth) : 0.0;
            if (velocityEast != 0.0 || velocityNorth != 0.0) {
                core::Vector3Double eastTangent{};
                core::Vector3Double northTangent{};
                core::computeGeographicEastNorthTangents(sourceView.surfaceGrid->cellDirections[cellIndex], eastTangent,
                                                         northTangent);
                fields.plateVelocity3DMetersPerSecond = core::addVectors(
                    core::scaleVector(eastTangent, velocityEast), core::scaleVector(northTangent, velocityNorth));
            }
        }
        // Data-driven EOS density & liquid viscosity for the topmost active surface-cap species (material-agnostic).
        // Reads the complete multi-species CSR inventory first (exact linear volume-mix density and log-volume-mix
        // viscosity across 3+ species), falling back to the synchronized top-2 summary only for single-species cells.
        const std::uint32_t capLayer = simulation::crustalSurface::surfaceCapLayerIndex;
        const auto readSpeciesFluidProperties = [&](std::uint8_t speciesKey, double& densityOut,
                                                    double& viscosityOut) noexcept {
            if (speciesKey < simulation::crustalSurface::maximumIndexedSpeciesKey &&
                speciesLookup.equations[speciesKey] != nullptr) {
                const auto& equation = *speciesLookup.equations[speciesKey];
                densityOut = std::max(equation.referenceDensityKilogramsPerCubicMeter, 100.0);
                viscosityOut = std::max(equation.liquidViscosityPascalSeconds, 1.0e-4);
            } else {
                densityOut = speciesLookup.defaultMantleDensityKilogramsPerCubicMeter;
                viscosityOut = 100.0;
            }
        };

        bool resolvedFromMultiSpeciesInventory = false;
        double totalThickness = 0.0;
        double weightedDensitySum = 0.0;
        double weightedLogViscositySum = 0.0;
        if (visitSurfaceCapMultiSpeciesInventory(crustal, cellIndex,
                                                 [&](std::uint8_t speciesKey, double thicknessMeters) noexcept {
                                                     double entryDensity = 0.0;
                                                     double entryViscosity = 0.0;
                                                     readSpeciesFluidProperties(speciesKey, entryDensity,
                                                                                entryViscosity);
                                                     totalThickness += thicknessMeters;
                                                     weightedDensitySum += thicknessMeters * entryDensity;
                                                     weightedLogViscositySum +=
                                                         thicknessMeters * std::log(entryViscosity);
                                                 }) &&
            totalThickness > 0.0) {
            fields.surfaceFluidDensityKilogramsPerCubicMeter = static_cast<float>(weightedDensitySum / totalThickness);
            fields.surfaceFluidViscosityPascalSeconds =
                static_cast<float>(std::exp(weightedLogViscositySum / totalThickness));
            resolvedFromMultiSpeciesInventory = true;
        }
        if (!resolvedFromMultiSpeciesInventory && cellIndex < crustal.layerPrimarySpeciesKeys[capLayer].size()) {
            const std::uint8_t primaryKey = crustal.layerPrimarySpeciesKeys[capLayer][cellIndex];
            const std::uint8_t secondaryKey = crustal.layerSecondarySpeciesKeys[capLayer][cellIndex];
            const double secondaryFraction =
                static_cast<double>(crustal.layerSecondaryFractionBytes[capLayer][cellIndex]) / 255.0;
            double primaryDensity = 0.0;
            double primaryViscosity = 0.0;
            readSpeciesFluidProperties(primaryKey, primaryDensity, primaryViscosity);
            if (secondaryKey != 0U && secondaryFraction > 0.0) {
                double secondaryDensity = 0.0;
                double secondaryViscosity = 0.0;
                readSpeciesFluidProperties(secondaryKey, secondaryDensity, secondaryViscosity);
                fields.surfaceFluidDensityKilogramsPerCubicMeter = static_cast<float>(
                    (1.0 - secondaryFraction) * primaryDensity + secondaryFraction * secondaryDensity);
                fields.surfaceFluidViscosityPascalSeconds =
                    static_cast<float>(std::exp((1.0 - secondaryFraction) * std::log(primaryViscosity) +
                                                secondaryFraction * std::log(secondaryViscosity)));
            } else {
                fields.surfaceFluidDensityKilogramsPerCubicMeter = static_cast<float>(primaryDensity);
                fields.surfaceFluidViscosityPascalSeconds = static_cast<float>(primaryViscosity);
            }
        }

        const auto meltingWindow = readSurfaceCapMeltingWindowKelvin(&crustal, speciesLookup, cellIndex);
        fields.surfaceSolidusKelvin = static_cast<float>(meltingWindow.solidusKelvin);
        fields.surfaceLiquidusKelvin = static_cast<float>(meltingWindow.liquidusKelvin);
        const auto thermalProperties =
            simulation::crustalSurface::computeLayerThermalProperties(crustal, speciesLookup, capLayer, cellIndex);
        fields.surfaceThermalEmissivity = static_cast<float>(std::clamp(thermalProperties.thermalEmissivity, 0.2, 1.0));
        if (cellIndex < crustal.layerPrimarySpeciesKeys[capLayer].size()) {
            const std::uint8_t primaryKey = crustal.layerPrimarySpeciesKeys[capLayer][cellIndex];
            if (primaryKey < simulation::crustalSurface::maximumIndexedSpeciesKey &&
                speciesLookup.equations[primaryKey] != nullptr) {
                const auto& equation = *speciesLookup.equations[primaryKey];
                if (equation.cohesionPascals > 1.0e4) {
                    fields.surfaceRockCohesionPascals = static_cast<float>(equation.cohesionPascals);
                }
                if (equation.thermalExpansionCoefficientPerKelvin > 0.0) {
                    fields.surfaceThermalExpansionPerKelvin =
                        static_cast<float>(equation.thermalExpansionCoefficientPerKelvin);
                }
                if (equation.referenceBulkModulusPascals > 1.0e8) {
                    fields.surfaceBulkModulusPascals = static_cast<float>(equation.referenceBulkModulusPascals);
                }
            }
        }

        float thicknessSum = 0.0f;
        for (std::uint32_t layerIndex = 0U; layerIndex < simulation::crustalSurface::crustalStratigraphyLayerCount;
             ++layerIndex) {
            if (cellIndex < crustal.layerThicknessMeters[layerIndex].size()) {
                const float rawThickness = crustal.layerThicknessMeters[layerIndex][cellIndex];
                if (std::isfinite(rawThickness) && rawThickness > 0.0f) {
                    thicknessSum += rawThickness;
                }
            }
        }
        if (thicknessSum > 100.0f) {
            fields.totalCrustalThicknessMeters = thicknessSum;
        }
    }
    return fields;
}

// Evaluates C^1-smooth EOS rock mechanical competence at arbitrary stratigraphic depth below horizonElevationMeters.
[[nodiscard]] inline float evaluateStratigraphicCompetenceAtDepth(
    double depthBelowHorizonMeters, const std::array<float, 3U>& upperLayerThicknessesMeters,
    const std::array<float, surfaceExplorer::surfaceStratigraphyLayerCount>& layerCompetence,
    float contactTransitionHalfWidthMeters = 4.0f) noexcept {
    const float safeDepth = static_cast<float>(std::max(depthBelowHorizonMeters, 0.0));
    const float capEnd = std::max(upperLayerThicknessesMeters[0U], 0.0f);
    const float safeHalfWidth = std::max(contactTransitionHalfWidthMeters, 0.5f);
    if (capEnd > 0.1f && safeDepth <= capEnd - safeHalfWidth) {
        return std::clamp(layerCompetence[0U], 0.10f, 1.0f);
    }
    const float upperEnd = capEnd + std::max(upperLayerThicknessesMeters[1U], 0.0f);
    const float lowerEnd = upperEnd + std::max(upperLayerThicknessesMeters[2U], 0.0f);
    const float inverseSpan = 0.5f / safeHalfWidth;

    const auto smoothBlend = [&](float contactDepth) noexcept {
        const float ratio = std::clamp((safeDepth - contactDepth) * inverseSpan + 0.5f, 0.0f, 1.0f);
        return ratio * ratio * (3.0f - 2.0f * ratio);
    };

    float competence = std::clamp(layerCompetence[0U], 0.10f, 1.0f);
    if (capEnd <= 0.1f) {
        competence = std::clamp(layerCompetence[1U], 0.10f, 1.0f);
    } else {
        competence += smoothBlend(capEnd) * (std::clamp(layerCompetence[1U], 0.10f, 1.0f) - competence);
    }
    if (upperEnd <= capEnd + 0.1f) {
        if (capEnd <= 0.1f) {
            competence = std::clamp(layerCompetence[2U], 0.10f, 1.0f);
        }
    } else {
        competence += smoothBlend(upperEnd) * (std::clamp(layerCompetence[2U], 0.10f, 1.0f) - competence);
    }
    if (lowerEnd > upperEnd + 0.1f) {
        competence += smoothBlend(lowerEnd) * (std::clamp(layerCompetence[3U], 0.10f, 1.0f) - competence);
    } else if (upperEnd <= 0.1f) {
        competence = std::clamp(layerCompetence[3U], 0.10f, 1.0f);
    }
    return std::clamp(competence, 0.10f, 1.0f);
}

} // namespace derivean::engine::regionalCrustCascade
