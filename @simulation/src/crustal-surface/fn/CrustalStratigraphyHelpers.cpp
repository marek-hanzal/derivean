#include "crustal-surface/fn/CrustalStratigraphyHelpers.hpp"

#include "voronoi-sphere/constant/PlanetaryGridResolution.hpp"

#include <algorithm>
#include <cmath>

namespace derivean::simulation::crustalSurface {
namespace {

[[nodiscard]] const thermodynamics::MaterialEquationOfState* resolveSpeciesEquation(const SpeciesPropertyLookup& lookup,
                                                                                    std::uint8_t speciesKey) noexcept {
    if (speciesKey < maximumIndexedSpeciesKey && lookup.equations[speciesKey] != nullptr) {
        return lookup.equations[speciesKey];
    }
    if (lookup.defaultMantleSpeciesKey < maximumIndexedSpeciesKey) {
        return lookup.equations[lookup.defaultMantleSpeciesKey];
    }
    return nullptr;
}

} // namespace

std::uint32_t computeCrustalSurfaceSubdivisionLevel(std::uint32_t mantleSubdivisionLevel) noexcept {
    const std::uint32_t targetLevel = mantleSubdivisionLevel + 2U;
    return std::clamp(targetLevel, world::voronoiSphere::minimumPlanetarySubdivisionLevel,
                      world::voronoiSphere::maximumPlanetarySubdivisionLevel);
}

SpeciesPropertyLookup buildSpeciesPropertyLookup(std::span<const thermodynamics::ComponentLaw> laws) noexcept {
    SpeciesPropertyLookup lookup{};
    double heaviestSilicateDensity = 0.0;
    for (const auto& law : laws) {
        if (law.component < maximumIndexedSpeciesKey) {
            lookup.equations[law.component] = &law.equationOfState;
            const double density = std::max(law.equationOfState.referenceDensityKilogramsPerCubicMeter, 1.0);
            lookup.referenceDensitiesKilogramsPerCubicMeter[law.component] = density;
            if (law.equationOfState.partialMeltProductComponent != 0U &&
                law.equationOfState.metamorphicProductComponent == 0U && density > heaviestSilicateDensity) {
                heaviestSilicateDensity = density;
                lookup.defaultMantleSpeciesKey = static_cast<std::uint8_t>(law.component);
                lookup.defaultMantleDensityKilogramsPerCubicMeter = density;
            }
        }
    }
    if (lookup.defaultMantleSpeciesKey == 0U && !laws.empty()) {
        const auto& fallback = laws.back().equationOfState;
        lookup.defaultMantleSpeciesKey = static_cast<std::uint8_t>(std::min<std::uint32_t>(fallback.component, 255U));
        lookup.defaultMantleDensityKilogramsPerCubicMeter =
            std::max(fallback.referenceDensityKilogramsPerCubicMeter, 1.0);
    }
    return lookup;
}

double speciesReferenceDensity(const SpeciesPropertyLookup& lookup, std::uint8_t speciesKey) noexcept {
    if (speciesKey < maximumIndexedSpeciesKey && lookup.referenceDensitiesKilogramsPerCubicMeter[speciesKey] > 0.0) {
        return lookup.referenceDensitiesKilogramsPerCubicMeter[speciesKey];
    }
    return lookup.defaultMantleDensityKilogramsPerCubicMeter;
}

double computeLayerDensityKilogramsPerCubicMeter(const CrustalSurfaceState& state, const SpeciesPropertyLookup& lookup,
                                                 std::uint32_t layerIndex, std::uint32_t cellIndex) noexcept {
    const std::uint8_t primaryKey = state.layerPrimarySpeciesKeys[layerIndex][cellIndex];
    const std::uint8_t secondaryKey = state.layerSecondarySpeciesKeys[layerIndex][cellIndex];
    const double secondaryFraction =
        static_cast<double>(state.layerSecondaryFractionBytes[layerIndex][cellIndex]) / 255.0;
    const double primaryDensity = speciesReferenceDensity(lookup, primaryKey);
    if (secondaryKey == 0U || !(secondaryFraction > 0.0)) {
        return primaryDensity;
    }
    const double secondaryDensity = speciesReferenceDensity(lookup, secondaryKey);
    return (1.0 - secondaryFraction) * primaryDensity + secondaryFraction * secondaryDensity;
}

SurfaceLayerThermalProperties computeLayerThermalProperties(const CrustalSurfaceState& state,
                                                            const SpeciesPropertyLookup& lookup,
                                                            std::uint32_t layerIndex,
                                                            std::uint32_t cellIndex) noexcept {
    SurfaceLayerThermalProperties properties{};
    const std::uint8_t primaryKey = state.layerPrimarySpeciesKeys[layerIndex][cellIndex];
    const auto* primaryEquation = resolveSpeciesEquation(lookup, primaryKey);
    if (primaryEquation == nullptr) {
        return properties;
    }

    const double primaryEmissivity = std::clamp(primaryEquation->surfaceThermalEmissivity, 0.05, 1.0);
    const double primaryVolumetricHeatCapacity =
        std::max(primaryEquation->referenceDensityKilogramsPerCubicMeter, 1.0) *
        std::max(primaryEquation->specificHeatCapacityJoulesPerKilogramKelvin, 1.0);

    const std::uint8_t secondaryKey = state.layerSecondarySpeciesKeys[layerIndex][cellIndex];
    const double secondaryFraction =
        static_cast<double>(state.layerSecondaryFractionBytes[layerIndex][cellIndex]) / 255.0;
    const auto* secondaryEquation =
        (secondaryKey != 0U && secondaryFraction > 0.0) ? resolveSpeciesEquation(lookup, secondaryKey) : nullptr;
    if (secondaryEquation == nullptr) {
        properties.thermalEmissivity = primaryEmissivity;
        properties.volumetricHeatCapacityJoulesPerCubicMeterKelvin = primaryVolumetricHeatCapacity;
        return properties;
    }

    const double secondaryEmissivity = std::clamp(secondaryEquation->surfaceThermalEmissivity, 0.05, 1.0);
    const double secondaryVolumetricHeatCapacity =
        std::max(secondaryEquation->referenceDensityKilogramsPerCubicMeter, 1.0) *
        std::max(secondaryEquation->specificHeatCapacityJoulesPerKilogramKelvin, 1.0);
    const double primaryFraction = 1.0 - secondaryFraction;
    properties.thermalEmissivity = primaryFraction * primaryEmissivity + secondaryFraction * secondaryEmissivity;
    properties.volumetricHeatCapacityJoulesPerCubicMeterKelvin =
        primaryFraction * primaryVolumetricHeatCapacity + secondaryFraction * secondaryVolumetricHeatCapacity;
    return properties;
}

void mixLayerMultiSpeciesComposition(CrustalSurfaceState& state, std::uint32_t layerIndex, std::uint32_t cellIndex,
                                     double existingThicknessMeters,
                                     std::span<const SpeciesThicknessContribution> incomingContributions) noexcept {
    const double safeExisting = std::max(existingThicknessMeters, 0.0);
    double safeIncomingTotal = 0.0;
    for (const auto& entry : incomingContributions) {
        if (entry.thicknessMeters > 0.0) {
            safeIncomingTotal += entry.thicknessMeters;
        }
    }
    const double totalThickness = safeExisting + safeIncomingTotal;
    if (!(totalThickness > 0.0)) {
        state.layerThicknessMeters[layerIndex][cellIndex] = 0.0F;
        state.layerSecondaryFractionBytes[layerIndex][cellIndex] = 0U;
        return;
    }

    std::array<std::uint8_t, maximumIndexedSpeciesKey> keys{};
    std::array<double, maximumIndexedSpeciesKey> thicknesses{};
    std::uint32_t entryCount = 0U;

    const auto accumulateSpecies = [&](std::uint8_t key, double thickness) noexcept {
        if (key == 0U || !(thickness > 0.0)) {
            return;
        }
        for (std::uint32_t index = 0U; index < entryCount; ++index) {
            if (keys[index] == key) {
                thicknesses[index] += thickness;
                return;
            }
        }
        if (entryCount < maximumIndexedSpeciesKey) {
            keys[entryCount] = key;
            thicknesses[entryCount] = thickness;
            ++entryCount;
        }
    };

    if (safeExisting > 0.0) {
        const std::uint8_t existingPrimary = state.layerPrimarySpeciesKeys[layerIndex][cellIndex];
        const std::uint8_t existingSecondary = state.layerSecondarySpeciesKeys[layerIndex][cellIndex];
        const double existingSecondaryFraction =
            static_cast<double>(state.layerSecondaryFractionBytes[layerIndex][cellIndex]) / 255.0;
        accumulateSpecies(existingPrimary, safeExisting * (1.0 - existingSecondaryFraction));
        accumulateSpecies(existingSecondary, safeExisting * existingSecondaryFraction);
    }
    for (const auto& entry : incomingContributions) {
        accumulateSpecies(entry.speciesKey, entry.thicknessMeters);
    }

    std::uint32_t bestPrimary = 0U;
    std::uint32_t bestSecondary = entryCount;
    for (std::uint32_t index = 1U; index < entryCount; ++index) {
        if (thicknesses[index] > thicknesses[bestPrimary] ||
            (thicknesses[index] == thicknesses[bestPrimary] && keys[index] < keys[bestPrimary])) {
            bestPrimary = index;
        }
    }
    for (std::uint32_t index = 0U; index < entryCount; ++index) {
        if (index == bestPrimary) {
            continue;
        }
        if (bestSecondary == entryCount || thicknesses[index] > thicknesses[bestSecondary] ||
            (thicknesses[index] == thicknesses[bestSecondary] && keys[index] < keys[bestSecondary])) {
            bestSecondary = index;
        }
    }

    state.layerThicknessMeters[layerIndex][cellIndex] = static_cast<float>(totalThickness);
    if (entryCount == 0U) {
        state.layerSecondaryFractionBytes[layerIndex][cellIndex] = 0U;
        return;
    }

    state.layerPrimarySpeciesKeys[layerIndex][cellIndex] = keys[bestPrimary];
    if (bestSecondary < entryCount && thicknesses[bestSecondary] > 0.0) {
        const double combinedTopTwo = thicknesses[bestPrimary] + thicknesses[bestSecondary];
        const double secondaryFraction =
            combinedTopTwo > 0.0 ? std::clamp(thicknesses[bestSecondary] / combinedTopTwo, 0.0, 0.5) : 0.0;
        const std::uint8_t quantized =
            static_cast<std::uint8_t>(std::clamp<long>(std::lround(secondaryFraction * 255.0), 0L, 127L));
        state.layerSecondarySpeciesKeys[layerIndex][cellIndex] = quantized > 0U ? keys[bestSecondary] : 0U;
        state.layerSecondaryFractionBytes[layerIndex][cellIndex] = quantized;
    } else {
        state.layerSecondarySpeciesKeys[layerIndex][cellIndex] = 0U;
        state.layerSecondaryFractionBytes[layerIndex][cellIndex] = 0U;
    }
}

void mixLayerComposition(CrustalSurfaceState& state, std::uint32_t layerIndex, std::uint32_t cellIndex,
                         double existingThicknessMeters, double incomingThicknessMeters,
                         std::uint8_t incomingPrimaryKey, std::uint8_t incomingSecondaryKey,
                         double incomingSecondaryFraction) noexcept {
    const double safeIncoming = std::max(incomingThicknessMeters, 0.0);
    const double clampedSecondary = std::clamp(incomingSecondaryFraction, 0.0, 1.0);
    const std::array<SpeciesThicknessContribution, 2> incomingContributions{{
        {.speciesKey = incomingPrimaryKey, .thicknessMeters = safeIncoming * (1.0 - clampedSecondary)},
        {.speciesKey = incomingSecondaryKey, .thicknessMeters = safeIncoming * clampedSecondary},
    }};
    mixLayerMultiSpeciesComposition(state, layerIndex, cellIndex, existingThicknessMeters, incomingContributions);
}

double computeCellAiryElevationMeters(const CrustalSurfaceState& state, const SpeciesPropertyLookup& lookup,
                                      std::uint32_t cellIndex,
                                      double ambientMantleDensityKilogramsPerCubicMeter) noexcept {
    const double mantleDensity = std::max(ambientMantleDensityKilogramsPerCubicMeter, 1.0);
    double airyElevationMeters = 0.0;
    for (std::uint32_t layerIndex = lowerCrustLayerIndex; layerIndex < crustalStratigraphyLayerCount; ++layerIndex) {
        const double thickness = std::max(static_cast<double>(state.layerThicknessMeters[layerIndex][cellIndex]), 0.0);
        if (!(thickness > 0.0)) {
            continue;
        }
        const double layerDensity = computeLayerDensityKilogramsPerCubicMeter(state, lookup, layerIndex, cellIndex);
        airyElevationMeters += ((mantleDensity - layerDensity) / mantleDensity) * thickness;
    }
    return airyElevationMeters;
}

double computeCellNegativeBuoyancyMassPerSquareMeter(const CrustalSurfaceState& state,
                                                     const SpeciesPropertyLookup& lookup, std::uint32_t cellIndex,
                                                     double ambientMantleDensityKilogramsPerCubicMeter) noexcept {
    const double mantleDensity = std::max(ambientMantleDensityKilogramsPerCubicMeter, 1.0);
    double negativeBuoyancyMass = 0.0;
    for (std::uint32_t layerIndex = lowerCrustLayerIndex; layerIndex < crustalStratigraphyLayerCount; ++layerIndex) {
        const double thickness = std::max(static_cast<double>(state.layerThicknessMeters[layerIndex][cellIndex]), 0.0);
        if (!(thickness > 0.0)) {
            continue;
        }
        const double layerDensity = computeLayerDensityKilogramsPerCubicMeter(state, lookup, layerIndex, cellIndex);
        if (layerDensity > mantleDensity) {
            negativeBuoyancyMass += (layerDensity - mantleDensity) * thickness;
        }
    }
    return negativeBuoyancyMass;
}

} // namespace derivean::simulation::crustalSurface
