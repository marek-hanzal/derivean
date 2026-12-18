// Cohesive initial L_surface crustal stratigraphy builder (~310 lines): extracts per-column EOS species inventories
// into 4 stratigraphic layers with full multi-species preservation, initial conductive lithosphere thickness, and Airy
// isostatic elevations.
#include "crustal-surface/fn/InitializeCrustalSurface.hpp"

#include "crustal-impacts/fn/EvolveCrustalImpacts.hpp"
#include "crustal-surface/fn/CrustalStratigraphyHelpers.hpp"
#include "crustal-surface/fn/StratigraphyMultiSpeciesInventory.hpp"
#include "crustal-surface/fn/TransportCrustalProvenance.hpp"
#include "matter/fn/ColumnGeometry.hpp"
#include "matter/fn/MaterialFields.hpp"
#include "spherical-multigrid/fn/AcquireSphericalGridHierarchy.hpp"

#include <algorithm>
#include <cmath>
#include <vector>

namespace derivean::simulation::crustalSurface {
namespace {

constexpr double defaultBasementThicknessMeters = 20000.0;

struct LayerSpeciesAccumulator {
    std::array<SpeciesThicknessContribution, maximumIndexedSpeciesKey> contributions{};
    std::uint32_t entryCount = 0U;
    double totalThickness = 0.0;

    void add(std::uint8_t key, double thickness) noexcept {
        if (key == 0U || !(thickness > 0.0)) {
            return;
        }
        totalThickness += thickness;
        for (std::uint32_t index = 0U; index < entryCount; ++index) {
            if (contributions[index].speciesKey == key) {
                contributions[index].thicknessMeters += thickness;
                return;
            }
        }
        if (entryCount < maximumIndexedSpeciesKey) {
            contributions[entryCount++] = SpeciesThicknessContribution{
                .speciesKey = key,
                .thicknessMeters = thickness,
            };
        }
    }
};

struct ColumnCrustalInventory {
    std::uint8_t basementSpecies = 0U;
    double mantleDensity = 3300.0;
    double initialThermalLithosphereMeters = 0.0;
    LayerSpeciesAccumulator lower{};
    LayerSpeciesAccumulator upper{};
    LayerSpeciesAccumulator surfaceCap{};
};

[[nodiscard]] ColumnCrustalInventory extractColumnInventory(const world::MaterialFields& fields,
                                                            std::span<const thermodynamics::ThermodynamicState> states,
                                                            const SpeciesPropertyLookup& lookup,
                                                            std::uint32_t columnIndex) noexcept {
    ColumnCrustalInventory inventory{};
    const std::uint32_t layerCount = fields.radialLayerCount;
    const std::uint32_t surfaceCell = world::surfaceCellIndex(columnIndex, layerCount);
    const std::uint32_t upperMantleLayer = layerCount >= 2U ? (layerCount - 2U) : 0U;
    const std::uint32_t mantleCell = world::columnCellIndex(columnIndex, upperMantleLayer, layerCount);

    inventory.basementSpecies = lookup.defaultMantleSpeciesKey;
    inventory.mantleDensity = std::max(states[mantleCell].densityKilogramsPerCubicMeter, 1.0);

    double bestMantleVolume = 0.0;
    for (const auto& phase : states[mantleCell].components) {
        const double volume = phase.solidVolumeCubicMeters + phase.liquidVolumeCubicMeters;
        if (volume > bestMantleVolume && phase.component < maximumIndexedSpeciesKey) {
            bestMantleVolume = volume;
            inventory.basementSpecies = static_cast<std::uint8_t>(phase.component);
        }
    }
    if (inventory.basementSpecies < maximumIndexedSpeciesKey &&
        lookup.equations[inventory.basementSpecies] != nullptr) {
        inventory.mantleDensity =
            std::max(inventory.mantleDensity,
                     lookup.equations[inventory.basementSpecies]->referenceDensityKilogramsPerCubicMeter);
    }

    const double surfaceShellThickness =
        std::max(fields.outerRadiusMeters[surfaceCell] - fields.innerRadiusMeters[surfaceCell], 1.0);
    double totalSurfaceVolume = 0.0;
    double liquidSurfaceVolume = 0.0;
    for (const auto& phase : states[surfaceCell].components) {
        totalSurfaceVolume += phase.solidVolumeCubicMeters + phase.liquidVolumeCubicMeters;
        liquidSurfaceVolume += phase.liquidVolumeCubicMeters;
    }
    if (!(totalSurfaceVolume > 0.0)) {
        return inventory;
    }
    const double liquidFraction = std::clamp(liquidSurfaceVolume / totalSurfaceVolume, 0.0, 1.0);
    const double percolationThreshold =
        (inventory.basementSpecies < maximumIndexedSpeciesKey && lookup.equations[inventory.basementSpecies] != nullptr)
            ? std::clamp(lookup.equations[inventory.basementSpecies]->meltPercolationThreshold, 0.05, 0.95)
            : 0.40;
    const double initialSolidCoherence = std::clamp(1.0 - liquidFraction / percolationThreshold, 0.0, 1.0);
    // Initialize solid conductive oceanic lid thickness (~12 km on cool solid crust, tapering to 0 on molten magma
    // oceans; Parsons & Sclater 1977; Stein & Stein 1992).
    inventory.initialThermalLithosphereMeters = 12000.0 * initialSolidCoherence;

    // Partition differentiated crustal species strictly by data-driven EOS properties (zero species-name checks):
    // - Refractory species lighter than mantle with no further melt product -> Upper Crust (buoyant differentiated
    // rock)
    // - Refractory species lighter than mantle with a melt product, metamorphic species, or same-family dense
    //   refractory crust -> Lower Crust
    // - Volatile condensing species stay dissolved in deep interior at init until exsolved volcanically
    const double basementReferenceDensity = speciesReferenceDensity(lookup, inventory.basementSpecies);
    const std::uint32_t basementChemicalFamily =
        (inventory.basementSpecies < maximumIndexedSpeciesKey && lookup.equations[inventory.basementSpecies] != nullptr)
            ? lookup.equations[inventory.basementSpecies]->conservedChemicalFamily
            : 0U;
    double dominantSurfaceVolume = 0.0;
    std::uint8_t dominantSurfaceSpecies = inventory.basementSpecies;
    for (const auto& phase : states[surfaceCell].components) {
        const double speciesVolume = phase.solidVolumeCubicMeters + phase.liquidVolumeCubicMeters;
        if (speciesVolume > dominantSurfaceVolume && phase.component < maximumIndexedSpeciesKey &&
            lookup.equations[phase.component] != nullptr &&
            lookup.equations[phase.component]->volatileCondensationTemperatureKelvin <= 0.0) {
            dominantSurfaceVolume = speciesVolume;
            dominantSurfaceSpecies = static_cast<std::uint8_t>(phase.component);
        }
    }
    if (dominantSurfaceVolume > 0.0 && lookup.equations[dominantSurfaceSpecies] != nullptr &&
        lookup.equations[dominantSurfaceSpecies]->conservedChemicalFamily != basementChemicalFamily) {
        // Core-exposed or non-silicate-dominated surface shell uses its dominant exposed refractory species as
        // basement rather than silently dropping dense non-silicate surface constituents.
        inventory.basementSpecies = dominantSurfaceSpecies;
    }
    const std::uint32_t resolvedBasementFamily =
        (inventory.basementSpecies < maximumIndexedSpeciesKey && lookup.equations[inventory.basementSpecies] != nullptr)
            ? lookup.equations[inventory.basementSpecies]->conservedChemicalFamily
            : basementChemicalFamily;

    for (const auto& phase : states[surfaceCell].components) {
        const double speciesVolume = phase.solidVolumeCubicMeters + phase.liquidVolumeCubicMeters;
        if (!(speciesVolume > 0.0) || phase.component >= maximumIndexedSpeciesKey) {
            continue;
        }
        const auto* equation = lookup.equations[phase.component];
        if (equation == nullptr) {
            continue;
        }
        const double equivalentThickness = surfaceShellThickness * (speciesVolume / totalSurfaceVolume);
        const std::uint8_t key = static_cast<std::uint8_t>(phase.component);

        if (equation->volatileCondensationTemperatureKelvin > 0.0 &&
            equation->volcanicExsolutionPartitionFactor > 0.0) {
            // Bulk dissolved mantle volatiles stay inside the deep interior at initialization; surface volatile caps
            // form only where buoyant ascent exsolves and condenses them onto cool surfaces.
            continue;
        }
        if (key == inventory.basementSpecies) {
            continue;
        }
        const double speciesDensity = equation->referenceDensityKilogramsPerCubicMeter;
        const bool isBuoyantEndmember = isSpeciesBuoyantEndmember(lookup, key, basementReferenceDensity);
        if (isBuoyantEndmember) {
            inventory.upper.add(key, equivalentThickness);
        } else if (speciesDensity < basementReferenceDensity || equation->metamorphicProductComponent != 0U ||
                   equation->conservedChemicalFamily == resolvedBasementFamily) {
            inventory.lower.add(key, equivalentThickness);
        }
    }
    return inventory;
}

} // namespace

std::expected<CrustalSurfaceState, std::string> initializeCrustalSurface(
    const world::MaterialFields& fields, std::span<const thermodynamics::ThermodynamicState> states,
    std::span<const thermodynamics::ComponentLaw> laws,
    std::span<const double> columnRadiatingSurfaceTemperaturesKelvin) {
    if (!fields.grid || fields.radialLayerCount == 0U || states.size() != world::cellCount(fields)) {
        return std::unexpected("Crustal surface initialization requires consistent material fields and states");
    }
    const auto& mantleGrid = *fields.grid;
    const std::uint32_t mantleColumnCount = mantleGrid.totalCellCount;
    if (columnRadiatingSurfaceTemperaturesKelvin.size() != mantleColumnCount) {
        return std::unexpected("Crustal surface initialization received mismatched skin temperature count");
    }

    const std::uint32_t mantleLevel = mantleGrid.subdivisionLevel;
    const std::uint32_t surfaceLevel = computeCrustalSurfaceSubdivisionLevel(mantleLevel);
    const auto hierarchy = sphericalMultigrid::acquireSphericalGridHierarchy(surfaceLevel);
    const auto mapping = sphericalMultigrid::acquireMantleToSurfaceGridMapping(mantleLevel, surfaceLevel);
    if (!hierarchy || !mapping || hierarchy->gridsByLevel.empty()) {
        return std::unexpected("Crustal surface initialization failed to acquire Voronoi surface hierarchy");
    }

    const auto& surfaceGrid = *hierarchy->gridsByLevel.back();
    const std::uint32_t surfaceCellCount = surfaceGrid.totalCellCount;
    const SpeciesPropertyLookup lookup = buildSpeciesPropertyLookup(laws);

    double meanPlanetRadiusMeters = 0.0;
    double totalMantleSolidAngle = 0.0;
    for (std::uint32_t columnIndex = 0U; columnIndex < mantleColumnCount; ++columnIndex) {
        const double solidAngle = mantleGrid.cellSolidAnglesSteradians[columnIndex];
        meanPlanetRadiusMeters += solidAngle * fields.surfaceRadiusMeters[columnIndex];
        totalMantleSolidAngle += solidAngle;
    }
    meanPlanetRadiusMeters =
        totalMantleSolidAngle > 0.0 ? (meanPlanetRadiusMeters / totalMantleSolidAngle) : mantleGrid.planetRadiusMeters;

    std::vector<ColumnCrustalInventory> inventories(mantleColumnCount);
    for (std::uint32_t columnIndex = 0U; columnIndex < mantleColumnCount; ++columnIndex) {
        inventories[columnIndex] = extractColumnInventory(fields, states, lookup, columnIndex);
    }

    CrustalSurfaceState state{};
    state.subdivisionLevel = surfaceLevel;
    state.mantleSubdivisionLevel = mantleLevel;
    state.cellCount = surfaceCellCount;
    state.revision = fields.revision;
    state.planetRadiusMeters = meanPlanetRadiusMeters;

    for (std::uint32_t layerIndex = 0U; layerIndex < crustalStratigraphyLayerCount; ++layerIndex) {
        state.layerThicknessMeters[layerIndex].assign(surfaceCellCount, 0.0F);
        state.layerPrimarySpeciesKeys[layerIndex].assign(surfaceCellCount, lookup.defaultMantleSpeciesKey);
        state.layerSecondarySpeciesKeys[layerIndex].assign(surfaceCellCount, 0U);
        state.layerSecondaryFractionBytes[layerIndex].assign(surfaceCellCount, 0U);
        state.layerBoundWaterMassPerSquareMeter[layerIndex].assign(surfaceCellCount, 0.0F);
    }
    state.surfaceElevationMeters.assign(surfaceCellCount, 0.0F);
    state.plateVelocityEastMetersPerSecond.assign(surfaceCellCount, 0.0F);
    state.plateVelocityNorthMetersPerSecond.assign(surfaceCellCount, 0.0F);
    state.plasticDamage.assign(surfaceCellCount, 0.0F);
    state.strainRateInvariantPerSecond.assign(surfaceCellCount, 0.0F);
    state.surfaceSkinTemperatureKelvin.assign(surfaceCellCount, 260.0F);
    state.emplacedSurfaceFluidThicknessMeters.assign(surfaceCellCount, 0.0F);
    state.surfaceFluidHeatFluxWattsPerSquareMeter.assign(surfaceCellCount, 0.0F);
    state.thermalLithosphereThicknessMeters.assign(surfaceCellCount, 0.0F);
    state.depletedMantleKeelThicknessMeters.assign(surfaceCellCount, 0.0F);
    state.totalDegassedWaterMassKilograms = 0.0;
    state.totalMantleRecycledWaterMassKilograms = 0.0;
    state.subductedSlabNegativeBuoyancyKilogramsPerSquareMeter.assign(surfaceCellCount, 0.0F);
    state.subductedSlabPullDirectionEast.assign(surfaceCellCount, 0.0F);
    state.subductedSlabPullDirectionNorth.assign(surfaceCellCount, 0.0F);
    state.impactCatalog = crustalImpacts::initializeImpactCraterCatalog(fields, surfaceGrid);

    std::vector<double> rawAiryElevations(surfaceCellCount, 0.0);
    double airyAreaSum = 0.0;
    double surfaceSolidAngleSum = 0.0;

    std::array<std::vector<StratigraphyCellSpeciesUpdate>, crustalStratigraphyLayerCount> layerSpeciesUpdates{};
    const auto applyBarycentricInitialLayer =
        [&](std::uint32_t layerIndex, std::uint32_t cellIndex, const std::array<std::uint32_t, 3>& stencilColumns,
            const std::array<double, 3>& stencilWeights, std::uint8_t fallbackSpecies) {
            LayerSpeciesAccumulator blended{};
            for (std::size_t corner = 0U; corner < 3U; ++corner) {
                const double weight = stencilWeights[corner];
                if (!(weight > 0.0)) {
                    continue;
                }
                const auto& cornerInventory = inventories[stencilColumns[corner]];
                const auto& sourceLayer =
                    (layerIndex == lowerCrustLayerIndex)
                        ? cornerInventory.lower
                        : ((layerIndex == upperCrustLayerIndex) ? cornerInventory.upper : cornerInventory.surfaceCap);
                for (std::uint32_t entryIndex = 0U; entryIndex < sourceLayer.entryCount; ++entryIndex) {
                    blended.add(sourceLayer.contributions[entryIndex].speciesKey,
                                weight * sourceLayer.contributions[entryIndex].thicknessMeters);
                }
            }
            if (blended.totalThickness > 0.0 && blended.entryCount > 0U) {
                commitLayerSpeciesComposition(
                    state, layerIndex, cellIndex,
                    std::span<const SpeciesThicknessContribution>(blended.contributions.data(), blended.entryCount),
                    layerSpeciesUpdates[layerIndex], false);
            } else {
                state.layerPrimarySpeciesKeys[layerIndex][cellIndex] = fallbackSpecies;
            }
        };

    for (std::uint32_t cellIndex = 0U; cellIndex < surfaceCellCount; ++cellIndex) {
        const std::uint32_t parentColumn = mapping->parentMantleColumnBySurfaceCell[cellIndex];
        const auto& inventory = inventories[parentColumn];
        const auto& stencilColumns = mapping->barycentricMantleColumns[cellIndex];
        const auto& stencilWeights = mapping->barycentricMantleWeights[cellIndex];
        state.layerThicknessMeters[basementLayerIndex][cellIndex] = static_cast<float>(defaultBasementThicknessMeters);
        state.layerPrimarySpeciesKeys[basementLayerIndex][cellIndex] = inventory.basementSpecies;
        applyBarycentricInitialLayer(lowerCrustLayerIndex, cellIndex, stencilColumns, stencilWeights,
                                     inventory.basementSpecies);
        applyBarycentricInitialLayer(upperCrustLayerIndex, cellIndex, stencilColumns, stencilWeights,
                                     inventory.basementSpecies);
        applyBarycentricInitialLayer(surfaceCapLayerIndex, cellIndex, stencilColumns, stencilWeights,
                                     inventory.basementSpecies);

        double interpolatedSkinTemperature = 0.0;
        double interpolatedThermalLithosphere = 0.0;
        for (std::size_t corner = 0U; corner < 3U; ++corner) {
            const std::uint32_t mantleColumn = stencilColumns[corner];
            interpolatedSkinTemperature +=
                stencilWeights[corner] * columnRadiatingSurfaceTemperaturesKelvin[mantleColumn];
            interpolatedThermalLithosphere +=
                stencilWeights[corner] * inventories[mantleColumn].initialThermalLithosphereMeters;
        }

        state.surfaceSkinTemperatureKelvin[cellIndex] = static_cast<float>(std::max(interpolatedSkinTemperature, 1.0));
        state.thermalLithosphereThicknessMeters[cellIndex] =
            static_cast<float>(std::max(interpolatedThermalLithosphere, 0.0));
    }
    for (std::uint32_t layerIndex = lowerCrustLayerIndex; layerIndex < crustalStratigraphyLayerCount; ++layerIndex) {
        applyStratigraphyMultiSpeciesUpdates(state.layerMultiSpeciesInventories[layerIndex],
                                             layerSpeciesUpdates[layerIndex]);
    }
    for (std::uint32_t cellIndex = 0U; cellIndex < surfaceCellCount; ++cellIndex) {
        const auto& stencilColumns = mapping->barycentricMantleColumns[cellIndex];
        const auto& stencilWeights = mapping->barycentricMantleWeights[cellIndex];
        double interpolatedMantleDensity = 0.0;
        for (std::size_t corner = 0U; corner < 3U; ++corner) {
            interpolatedMantleDensity += stencilWeights[corner] * inventories[stencilColumns[corner]].mantleDensity;
        }
        rawAiryElevations[cellIndex] =
            computeCellAiryElevationMeters(state, lookup, cellIndex, interpolatedMantleDensity);

        const double solidAngle = surfaceGrid.cellSolidAnglesSteradians[cellIndex];
        airyAreaSum += solidAngle * rawAiryElevations[cellIndex];
        surfaceSolidAngleSum += solidAngle;
    }

    const double meanAiryElevation = surfaceSolidAngleSum > 0.0 ? (airyAreaSum / surfaceSolidAngleSum) : 0.0;
    for (std::uint32_t cellIndex = 0U; cellIndex < surfaceCellCount; ++cellIndex) {
        state.surfaceElevationMeters[cellIndex] = static_cast<float>(rawAiryElevations[cellIndex] - meanAiryElevation);
    }
    state.provenanceState = initializeCrustalProvenanceState(surfaceGrid, lookup, state, 0.0);

    return state;
}

} // namespace derivean::simulation::crustalSurface
