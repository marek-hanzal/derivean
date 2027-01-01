#pragma once

#include "meso-evolution/constant/MesoEvolutionRecipePresets.hpp"
#include "reference-grid/schema/CatalogReferenceGridUniforms.hpp"
#include "specimen/schema/CatalogSpecimenDescriptor.hpp"
#include "turntable/fn/CatalogCameraMath.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <format>
#include <string>

namespace derivean::catalog {

[[nodiscard]] inline float computeCatalogReferenceGridDomainSpanMeters(
    const CatalogSpecimenDescriptor& descriptor) noexcept {
    const float horizontalFullSpanMeters =
        2.0f * std::max(descriptor.boundingBoxHalfExtentsMeters.x, descriptor.boundingBoxHalfExtentsMeters.z);
    if (descriptor.isMacroLandscape) {
        return std::max(horizontalFullSpanMeters, 1.0f);
    }
    const float clampedSpanMeters = std::max(horizontalFullSpanMeters, 1.0f);
    const float powerOfTwoExponent = std::ceil(std::log2(clampedSpanMeters) - 1.0e-4f);
    return std::exp2(std::max(powerOfTwoExponent, 0.0f));
}

[[nodiscard]] inline float computeCatalogReferenceGridPlaneElevationMeters(
    const CatalogSpecimenDescriptor& descriptor) noexcept {
    if (!descriptor.isMacroLandscape) {
        return 0.0f;
    }
    const terrain::meso_evolution::MesoEvolutionRecipe recipe =
        terrain::meso_evolution::resolveMesoEvolutionRecipePreset(descriptor.macroReliefRegimeIndex);
    if (recipe.standingWaterDatumMeters > 1.0f) {
        return recipe.standingWaterDatumMeters;
    }
    if (recipe.tectonicUpliftAndFault.weight > 0.0f && recipe.tectonicUpliftAndFault.baseElevationMeters > 0.0f) {
        return recipe.tectonicUpliftAndFault.baseElevationMeters;
    }
    return 48.0f;
}

[[nodiscard]] inline CatalogReferenceGridUniforms packCatalogReferenceGridUniforms(
    const CatalogSpecimenDescriptor& descriptor, const CatalogCameraState& camera, float viewportOriginX,
    float viewportOriginY, float viewportWidthPixels, float viewportHeightPixels, float displayDensityScale) noexcept {
    const CatalogCameraBasis cameraBasis = computeCatalogCameraBasis(camera);
    const float safeWidthPixels = std::max(viewportWidthPixels, 1.0f);
    const float safeHeightPixels = std::max(viewportHeightPixels, 1.0f);
    const float aspectRatio = safeWidthPixels / safeHeightPixels;
    const float verticalHalfTangent = std::tan(0.5f * camera.verticalFieldOfViewRadians);
    const float domainSpanMeters = computeCatalogReferenceGridDomainSpanMeters(descriptor);
    const float planeElevationMeters = computeCatalogReferenceGridPlaneElevationMeters(descriptor);
    const float pixelScaleFactor = std::clamp(displayDensityScale, 1.0f, 3.0f);

    return CatalogReferenceGridUniforms{
        .cameraOriginAndVerticalHalfTangent = {cameraBasis.originMeters, verticalHalfTangent},
        .cameraForwardAndAspectRatio = {cameraBasis.forwardUnit, aspectRatio},
        .cameraRightUnitAndDomainSpanMeters = {cameraBasis.rightUnit, domainSpanMeters},
        .cameraUpUnitAndPlaneElevationMeters = {cameraBasis.upUnit, planeElevationMeters},
        .viewportOriginAndSizePixels = {viewportOriginX, viewportOriginY, safeWidthPixels, safeHeightPixels},
        .opacityAndPixelScaleParameters = {1.0f, pixelScaleFactor, 0.0f, 0.0f},
    };
}

[[nodiscard]] inline std::string formatReferenceGridScalarCompact(float value) {
    const float nearestInteger = std::round(value);
    if (std::fabs(value - nearestInteger) < 1.0e-3f) {
        return std::format("{:.0f}", nearestInteger);
    }
    const float scaledTen = value * 10.0f;
    if (std::fabs(scaledTen - std::round(scaledTen)) < 1.0e-2f) {
        return std::format("{:.1f}", value);
    }
    const float scaledHundred = value * 100.0f;
    if (std::fabs(scaledHundred - std::round(scaledHundred)) < 1.0e-2f) {
        return std::format("{:.2f}", value);
    }
    return std::format("{:.3f}", value);
}

[[nodiscard]] inline std::string formatCatalogReferenceGridScaleSummary(float domainSpanMeters) {
    const std::array<float, 5U> halvingStepsMeters{
        domainSpanMeters,          domainSpanMeters * 0.5f,    domainSpanMeters * 0.25f,
        domainSpanMeters * 0.125f, domainSpanMeters * 0.0625f,
    };
    std::string summary = "Grid ";
    for (std::size_t stepIndex = 0U; stepIndex < halvingStepsMeters.size(); ++stepIndex) {
        const float currentMeters = halvingStepsMeters[stepIndex];
        const bool currentIsKilometers = currentMeters >= 1000.0f - 1.0e-3f;
        const bool nextHasSameUnit = (stepIndex + 1U < halvingStepsMeters.size()) &&
                                     ((halvingStepsMeters[stepIndex + 1U] >= 1000.0f - 1.0e-3f) == currentIsKilometers);
        if (stepIndex == 1U) {
            summary += " → ";
        } else if (stepIndex > 1U) {
            summary += " · ";
        }
        const float displayValue = currentIsKilometers ? (currentMeters * 0.001f) : currentMeters;
        summary += formatReferenceGridScalarCompact(displayValue);
        if (stepIndex == 0U || !nextHasSameUnit) {
            summary += currentIsKilometers ? " km" : " m";
        }
    }
    return summary;
}

} // namespace derivean::catalog
