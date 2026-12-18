// Cohesive crustal-stratigraphy property helpers (382 lines): species equation lookup, multi-species density and
// thermal aggregation, EOS slab/buoyant-endmember queries, layer mixing wrappers, unified igneous damage annealing,
// and Airy isostasy helpers.
#include "crustal-surface/fn/CrustalStratigraphyHelpers.hpp"

#include "crustal-surface/fn/StratigraphyMultiSpeciesInventory.hpp"
#include "thermodynamics/constant/ComponentKeys.hpp"
#include "thermodynamics/fn/MaterialEvaluation.hpp"
#include "voronoi-sphere/constant/PlanetaryGridResolution.hpp"

#include <algorithm>
#include <cmath>
#include <vector>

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

double computeSolidLithosphereBaseTemperatureKelvin(const SpeciesPropertyLookup& lookup, double skinTemperatureKelvin,
                                                    double mantleTemperatureKelvin,
                                                    double mantleDensityKilogramsPerCubicMeter,
                                                    double gravityMetersPerSecondSquared,
                                                    double lithosphereThicknessMeters) noexcept {
    double solidLithosphereBaseTemperature = mantleTemperatureKelvin;
    const auto* basementEquation = (lookup.defaultMantleSpeciesKey < maximumIndexedSpeciesKey)
                                       ? lookup.equations[lookup.defaultMantleSpeciesKey]
                                       : nullptr;
    if (basementEquation != nullptr) {
        const double lithosphereBasePressure =
            mantleDensityKilogramsPerCubicMeter * gravityMetersPerSecondSquared * lithosphereThicknessMeters;
        const double solidusKelvin =
            thermodynamics::solidusTemperatureKelvin(*basementEquation, lithosphereBasePressure);
        const double liquidusKelvin =
            thermodynamics::liquidusTemperatureKelvin(*basementEquation, lithosphereBasePressure);
        const double lockupKelvin = solidusKelvin + std::clamp(basementEquation->meltPercolationThreshold, 0.0, 1.0) *
                                                        std::max(0.0, liquidusKelvin - solidusKelvin);
        if (lockupKelvin > skinTemperatureKelvin) {
            solidLithosphereBaseTemperature = std::min(mantleTemperatureKelvin, lockupKelvin);
        }
    }
    return solidLithosphereBaseTemperature;
}

bool isSpeciesBuoyantEndmember(const SpeciesPropertyLookup& lookup, std::uint8_t speciesKey,
                               double ambientMantleDensityKilogramsPerCubicMeter) noexcept {
    if (speciesKey == 0U || speciesKey >= maximumIndexedSpeciesKey || lookup.equations[speciesKey] == nullptr) {
        return false;
    }
    const auto& equation = *lookup.equations[speciesKey];
    if (equation.conservedChemicalFamily == thermodynamics::volatileChemicalFamily ||
        equation.conservedChemicalFamily == thermodynamics::hydrousChemicalFamily ||
        equation.volatileCondensationTemperatureKelvin > 0.0) {
        return false;
    }
    const double slabDensity = speciesSubductedSlabDensityKilogramsPerCubicMeter(lookup, speciesKey);
    return equation.referenceDensityKilogramsPerCubicMeter < ambientMantleDensityKilogramsPerCubicMeter &&
           slabDensity < ambientMantleDensityKilogramsPerCubicMeter && equation.partialMeltProductComponent == 0U;
}

double speciesSubductedSlabDensityKilogramsPerCubicMeter(const SpeciesPropertyLookup& lookup,
                                                         std::uint8_t speciesKey) noexcept {
    const double referenceDensity = speciesReferenceDensity(lookup, speciesKey);
    if (speciesKey == 0U || speciesKey >= maximumIndexedSpeciesKey || lookup.equations[speciesKey] == nullptr) {
        return referenceDensity;
    }
    const auto& equation = *lookup.equations[speciesKey];
    if (equation.metamorphicConvertsAbovePressure && equation.metamorphicProductComponent > 0U &&
        equation.metamorphicProductComponent < maximumIndexedSpeciesKey &&
        lookup.equations[equation.metamorphicProductComponent] != nullptr) {
        return std::max(referenceDensity, speciesReferenceDensity(
                                              lookup, static_cast<std::uint8_t>(equation.metamorphicProductComponent)));
    }
    return referenceDensity;
}

double computeCellBuoyantDifferentiatedThicknessMeters(const CrustalSurfaceState& state,
                                                       const SpeciesPropertyLookup& lookup, std::uint32_t cellIndex,
                                                       double ambientMantleDensityKilogramsPerCubicMeter) noexcept {
    double buoyantThickness = 0.0;
    std::array<SpeciesThicknessContribution, maximumIndexedSpeciesKey> entries{};
    for (std::uint32_t layerIndex = lowerCrustLayerIndex; layerIndex < crustalStratigraphyLayerCount; ++layerIndex) {
        if (!(state.layerThicknessMeters[layerIndex][cellIndex] > 0.0F)) {
            continue;
        }
        const std::uint32_t entryCount = readLayerSpeciesThicknesses(state, layerIndex, cellIndex, entries);
        for (std::uint32_t slot = 0U; slot < entryCount; ++slot) {
            if (isSpeciesBuoyantEndmember(lookup, entries[slot].speciesKey,
                                          ambientMantleDensityKilogramsPerCubicMeter)) {
                buoyantThickness += entries[slot].thicknessMeters;
            }
        }
    }
    return buoyantThickness;
}

double computeLayerDensityKilogramsPerCubicMeterWithSlot(const CrustalSurfaceState& state,
                                                         const SpeciesPropertyLookup& lookup, std::uint32_t layerIndex,
                                                         std::uint32_t cellIndex, std::uint32_t knownInventorySlot,
                                                         bool useKnownSlot) noexcept {
    const auto& inventory = state.layerMultiSpeciesInventories[layerIndex];
    if (!inventory.cellIndices.empty()) {
        const std::uint32_t slot = useKnownSlot ? knownInventorySlot : findLayerMultiSpeciesSlot(inventory, cellIndex);
        if (slot != invalidStratigraphyInventorySlot && slot + 1U < inventory.entryOffsets.size()) {
            const std::uint32_t beginOffset = inventory.entryOffsets[slot];
            const std::uint32_t endOffset = inventory.entryOffsets[slot + 1U];
            double weightedDensity = 0.0;
            double totalThickness = 0.0;
            for (std::uint32_t entryIndex = beginOffset; entryIndex < endOffset; ++entryIndex) {
                const auto& entry = inventory.speciesEntries[entryIndex];
                const double thickness = std::max(static_cast<double>(entry.thicknessMeters), 0.0);
                if (entry.speciesKey != 0U && thickness > 0.0) {
                    weightedDensity += thickness * speciesReferenceDensity(lookup, entry.speciesKey);
                    totalThickness += thickness;
                }
            }
            if (totalThickness > 0.0) {
                return weightedDensity / totalThickness;
            }
        }
    }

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

double computeLayerDensityKilogramsPerCubicMeter(const CrustalSurfaceState& state, const SpeciesPropertyLookup& lookup,
                                                 std::uint32_t layerIndex, std::uint32_t cellIndex) noexcept {
    return computeLayerDensityKilogramsPerCubicMeterWithSlot(state, lookup, layerIndex, cellIndex,
                                                             invalidStratigraphyInventorySlot, false);
}

SurfaceLayerThermalProperties computeLayerThermalPropertiesWithSlot(const CrustalSurfaceState& state,
                                                                    const SpeciesPropertyLookup& lookup,
                                                                    std::uint32_t layerIndex, std::uint32_t cellIndex,
                                                                    std::uint32_t knownInventorySlot,
                                                                    bool useKnownSlot) noexcept {
    SurfaceLayerThermalProperties properties{};
    const auto& inventory = state.layerMultiSpeciesInventories[layerIndex];
    if (!inventory.cellIndices.empty()) {
        const std::uint32_t slot = useKnownSlot ? knownInventorySlot : findLayerMultiSpeciesSlot(inventory, cellIndex);
        if (slot != invalidStratigraphyInventorySlot && slot + 1U < inventory.entryOffsets.size()) {
            const std::uint32_t beginOffset = inventory.entryOffsets[slot];
            const std::uint32_t endOffset = inventory.entryOffsets[slot + 1U];
            double weightedEmissivity = 0.0;
            double weightedVolumetricHeatCapacity = 0.0;
            double totalThickness = 0.0;
            for (std::uint32_t entryIndex = beginOffset; entryIndex < endOffset; ++entryIndex) {
                const auto& entry = inventory.speciesEntries[entryIndex];
                const double thickness = std::max(static_cast<double>(entry.thicknessMeters), 0.0);
                const auto* equation = (entry.speciesKey != 0U && thickness > 0.0)
                                           ? resolveSpeciesEquation(lookup, entry.speciesKey)
                                           : nullptr;
                if (equation == nullptr) {
                    continue;
                }
                weightedEmissivity += thickness * std::clamp(equation->surfaceThermalEmissivity, 0.05, 1.0);
                weightedVolumetricHeatCapacity += thickness *
                                                  std::max(equation->referenceDensityKilogramsPerCubicMeter, 1.0) *
                                                  std::max(equation->specificHeatCapacityJoulesPerKilogramKelvin, 1.0);
                totalThickness += thickness;
            }
            if (totalThickness > 0.0) {
                properties.thermalEmissivity = weightedEmissivity / totalThickness;
                properties.volumetricHeatCapacityJoulesPerCubicMeterKelvin =
                    weightedVolumetricHeatCapacity / totalThickness;
                return properties;
            }
        }
    }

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

SurfaceLayerThermalProperties computeLayerThermalProperties(const CrustalSurfaceState& state,
                                                            const SpeciesPropertyLookup& lookup,
                                                            std::uint32_t layerIndex,
                                                            std::uint32_t cellIndex) noexcept {
    return computeLayerThermalPropertiesWithSlot(state, lookup, layerIndex, cellIndex, invalidStratigraphyInventorySlot,
                                                 false);
}

void mixLayerMultiSpeciesComposition(CrustalSurfaceState& state, std::uint32_t layerIndex, std::uint32_t cellIndex,
                                     double existingThicknessMeters,
                                     std::span<const SpeciesThicknessContribution> incomingContributions) {
    std::vector<StratigraphyCellSpeciesUpdate> updates;
    updates.reserve(1U);
    mixLayerMultiSpeciesCompositionIntoBuffer(state, layerIndex, cellIndex, existingThicknessMeters,
                                              incomingContributions, updates);
    applyStratigraphyMultiSpeciesUpdates(state.layerMultiSpeciesInventories[layerIndex], updates);
}

void mixLayerComposition(CrustalSurfaceState& state, std::uint32_t layerIndex, std::uint32_t cellIndex,
                         double existingThicknessMeters, double incomingThicknessMeters,
                         std::uint8_t incomingPrimaryKey, std::uint8_t incomingSecondaryKey,
                         double incomingSecondaryFraction) {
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
    if (!state.pendingMobileSurfaceFluid.cells.empty()) {
        const auto& pendingCells = state.pendingMobileSurfaceFluid.cells;
        const auto iterator =
            std::ranges::lower_bound(pendingCells, cellIndex, {}, &PendingMobileSurfaceFluidCell::cellIndex);
        if (iterator != pendingCells.end() && iterator->cellIndex == cellIndex && iterator->thicknessMeters > 0.0) {
            airyElevationMeters += ((mantleDensity - iterator->fluidDensityKilogramsPerCubicMeter) / mantleDensity) *
                                   iterator->thicknessMeters;
        }
    }
    return airyElevationMeters;
}

CrustalColumnThicknessBreakdown computeCellCrustalColumnThicknessBreakdown(
    const CrustalSurfaceState& state, std::uint32_t cellIndex, double pendingMobileFluidThicknessMeters) noexcept {
    CrustalColumnThicknessBreakdown breakdown{};
    if (cellIndex < state.layerThicknessMeters[lowerCrustLayerIndex].size()) {
        breakdown.lowerCrustThicknessMeters =
            std::max(static_cast<double>(state.layerThicknessMeters[lowerCrustLayerIndex][cellIndex]), 0.0);
    }
    double upperAndSurfaceThickness = std::max(pendingMobileFluidThicknessMeters, 0.0);
    for (std::uint32_t layerIndex = upperCrustLayerIndex; layerIndex < crustalStratigraphyLayerCount; ++layerIndex) {
        if (cellIndex < state.layerThicknessMeters[layerIndex].size()) {
            upperAndSurfaceThickness +=
                std::max(static_cast<double>(state.layerThicknessMeters[layerIndex][cellIndex]), 0.0);
        }
    }
    breakdown.upperAndSurfaceThicknessMeters = upperAndSurfaceThickness;
    return breakdown;
}

double computeCellTotalCrustalThicknessMeters(const CrustalSurfaceState& state, std::uint32_t cellIndex) noexcept {
    return computeCellCrustalColumnThicknessBreakdown(state, cellIndex, 0.0).totalThicknessMeters();
}

double annealDamageFromNewIntactCrustalEmplacement(double currentDamage, double mechanicalLithosphereThicknessMeters,
                                                   double addedIntactThicknessMeters) noexcept {
    constexpr double minimumLoadBearingLithosphereMeters = 1000.0;
    const double clampedDamage = std::clamp(currentDamage, 0.0, 1.0);
    const double safeAddedThickness = std::max(addedIntactThicknessMeters, 0.0);
    if (!(clampedDamage > 0.0) || !(safeAddedThickness > 0.0)) {
        return clampedDamage;
    }
    const double loadBearingColumnThickness =
        std::max(mechanicalLithosphereThicknessMeters, minimumLoadBearingLithosphereMeters);
    const double retainedFraction = loadBearingColumnThickness / (loadBearingColumnThickness + safeAddedThickness);
    return std::clamp(clampedDamage * retainedFraction, 0.0, 1.0);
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
    if (!state.pendingMobileSurfaceFluid.cells.empty()) {
        const auto& pendingCells = state.pendingMobileSurfaceFluid.cells;
        const auto iterator =
            std::ranges::lower_bound(pendingCells, cellIndex, {}, &PendingMobileSurfaceFluidCell::cellIndex);
        if (iterator != pendingCells.end() && iterator->cellIndex == cellIndex && iterator->thicknessMeters > 0.0 &&
            iterator->fluidDensityKilogramsPerCubicMeter > mantleDensity) {
            negativeBuoyancyMass +=
                (iterator->fluidDensityKilogramsPerCubicMeter - mantleDensity) * iterator->thicknessMeters;
        }
    }
    return negativeBuoyancyMass;
}

} // namespace derivean::simulation::crustalSurface
