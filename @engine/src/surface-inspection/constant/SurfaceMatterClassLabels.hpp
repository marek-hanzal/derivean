#pragma once

#include "surface-anchor-slot/schema/SurfaceAnchorAvailabilityMask.hpp"
#include "surface-anchor-slot/schema/SurfaceAnchorSlotScaleBand.hpp"
#include "surface-relief/constant/SurfaceMatterClassConstants.hpp"
#include "terrain-archetypes/schema/ArchetypeIdentifier.hpp"

#include <algorithm>
#include <array>
#include <cstdint>
#include <string>
#include <string_view>

namespace derivean::engine::surfaceInspection {

// Observer-layer metadata for the canonical 28-row surface matter inventory (synced 1:1 with
// SurfaceMatterClassConstants.hpp and SurfaceMatterOpticalTable.hpp; never used by physics branches).
struct SurfaceMatterClassDescriptor {
    std::string_view stableKey;
    std::string_view displayName;
    double nominalPorosity = 0.05;
};

inline constexpr std::array<SurfaceMatterClassDescriptor, surfaceExplorer::surfaceMatterClassCount>
    surfaceMatterClassDescriptors{{
        {"igneous-granite", "Igneous Granite", 0.02},
        {"sandstone-sedimentary", "Sandstone Sedimentary", 0.16},
        {"mafic-crystalline", "Mafic Crystalline", 0.03},
        {"carbonate-limestone", "Carbonate Limestone", 0.10},
        {"shale-fine", "Fine Shale", 0.08},
        {"evaporite-salt", "Evaporite Salt", 0.05},
        {"talus-scree", "Talus Scree", 0.34},
        {"soil-clay-loam", "Soil Clay Loam", 0.42},
        {"sand-aeolian", "Aeolian Sand", 0.38},
        {"organic-turf-moss", "Organic Turf Moss", 0.48},
        {"snow-firn", "Snow Firn", 0.55},
        {"glacial-blue-ice", "Glacial Blue Ice", 0.04},
        {"molten-silicate-crust", "Molten Silicate Crust", 0.06},
        {"metamorphic-gneiss", "Metamorphic Gneiss", 0.02},
        {"metamorphic-marble", "Metamorphic Marble", 0.01},
        {"metamorphic-quartzite", "Metamorphic Quartzite", 0.01},
        {"dark-slate", "Dark Slate", 0.03},
        {"peat-humus", "Peat Humus", 0.56},
        {"carbonaceous-coal-seam", "Carbonaceous Coal Seam", 0.05},
        {"ferruginous-laterite", "Ferruginous Laterite", 0.28},
        {"iron-oxide-hematite", "Iron Oxide Hematite", 0.04},
        {"crystalline-quartz-vein", "Crystalline Quartz Vein", 0.01},
        {"copper-sulfide-ore", "Copper Sulfide Ore", 0.03},
        {"native-metal-quartz-vein", "Native Metal Quartz Vein", 0.02},
        {"river-cobble-gravel", "River Cobble Gravel", 0.32},
        {"chalk-travertine", "Chalk Travertine", 0.26},
        {"volcanic-tuff-scoria", "Volcanic Tuff Scoria", 0.30},
        {"desiccated-clay-crust", "Desiccated Clay Crust", 0.22},
    }};

[[nodiscard]] constexpr const SurfaceMatterClassDescriptor& lookupSurfaceMatterClassDescriptor(
    std::uint8_t materialRowIndex) noexcept {
    const auto clampedIndex = std::min<std::uint32_t>(materialRowIndex, surfaceExplorer::surfaceMatterClassCount - 1U);
    return surfaceMatterClassDescriptors[clampedIndex];
}

[[nodiscard]] constexpr std::string_view surfaceAnchorScaleBandLabel(
    surfaceAnchorSlot::SurfaceAnchorSlotScaleBand scaleBand) noexcept {
    switch (scaleBand) {
    case surfaceAnchorSlot::SurfaceAnchorSlotScaleBand::Micro:
        return "Micro";
    case surfaceAnchorSlot::SurfaceAnchorSlotScaleBand::Medium:
        return "Medium";
    case surfaceAnchorSlot::SurfaceAnchorSlotScaleBand::Macro:
        break;
    }
    return "Macro";
}

[[nodiscard]] inline std::string formatSurfaceAnchorMechanismName(
    surfaceAnchorSlot::SurfaceAnchorAvailabilityFlags availabilityMask) {
    using namespace surfaceAnchorSlot;
    if (availabilityMask == surfaceAnchorAvailabilityNone) {
        return "None";
    }

    struct MechanismEntry {
        SurfaceAnchorAvailabilityFlags flag;
        std::string_view label;
    };

    static constexpr std::array<MechanismEntry, 8U> entries{{
        {surfaceAnchorAvailabilityNaturalSpanArch, "NaturalSpanArch"},
        {surfaceAnchorAvailabilityOverhangUndercutAlcove, "OverhangUndercut"},
        {surfaceAnchorAvailabilityDissolutionCavityEntrance, "DissolutionCavity"},
        {surfaceAnchorAvailabilityCascadeDropLip, "CascadeDropLip"},
        {surfaceAnchorAvailabilityOutcropBenchLedge, "OutcropBench"},
        {surfaceAnchorAvailabilityTalusApronDeposit, "TalusApron"},
        {surfaceAnchorAvailabilityMineralFissureVein, "MineralFissure"},
        {surfaceAnchorAvailabilitySurfaceClastScatter, "SurfaceClast"},
    }};
    std::string combined;
    for (const MechanismEntry& entry : entries) {
        if ((availabilityMask & entry.flag) != 0U) {
            if (!combined.empty()) {
                combined += '+';
            }
            combined += entry.label;
        }
    }
    return combined.empty() ? std::string{"None"} : combined;
}

[[nodiscard]] constexpr std::string_view defaultSandboxSceneIdentifierForArchetype(
    terrainArchetypes::ArchetypeIdentifier identifier) noexcept {
    using terrainArchetypes::ArchetypeIdentifier;
    switch (identifier) {
    case ArchetypeIdentifier::JointedArenitePillarField:
        return "jointed-arenite-pillars";
    case ArchetypeIdentifier::CarbonateCascadeTerrace:
        return "carbonate-cascade-terrace";
    case ArchetypeIdentifier::StratifiedFluvialIncision:
        return "stratified-fluvial-canyon";
    case ArchetypeIdentifier::OrogenicFoldBelt:
        return "orogenic-fold-belt";
    case ArchetypeIdentifier::GlacialCryosphereTrough:
        return "glacial-cryosphere-trough";
    case ArchetypeIdentifier::BolideImpactField:
        return "bolide-impact-field";
    case ArchetypeIdentifier::HumusCanopyFloor:
        return "humus-canopy-floor";
    case ArchetypeIdentifier::LiquidWaterOcean:
        return "coral-shoal-lagoon";
    case ArchetypeIdentifier::MoltenSilicateOcean:
        return "prismatic-basalt-outcrop";
    case ArchetypeIdentifier::Fallback:
        break;
    }
    return "equatorial-transition-island";
}

[[nodiscard]] constexpr std::string_view defaultCatalogSpecimenForArchetypeAndMaterial(
    terrainArchetypes::ArchetypeIdentifier identifier, std::uint8_t primaryMaterialRowIndex,
    bool bandAOverhangActive) noexcept {
    using namespace surfaceExplorer;
    using terrainArchetypes::ArchetypeIdentifier;
    if (primaryMaterialRowIndex == surfaceMatterClassNativeMetalQuartzVein) {
        return "material_native_metal_vein";
    }
    if (primaryMaterialRowIndex == surfaceMatterClassCopperSulfideOre) {
        return "material_copper_sulfide";
    }
    if (primaryMaterialRowIndex == surfaceMatterClassIronOxideHematite) {
        return "material_iron_hematite";
    }
    if (primaryMaterialRowIndex == surfaceMatterClassCarbonaceousCoalSeam) {
        return "material_carbonaceous_coal";
    }
    if (bandAOverhangActive) {
        return "rocky_ridge_arch";
    }
    switch (identifier) {
    case ArchetypeIdentifier::JointedArenitePillarField:
        return "sandstone_pillar_tower";
    case ArchetypeIdentifier::StratifiedFluvialIncision:
        return "stratified_canyon_wall";
    case ArchetypeIdentifier::OrogenicFoldBelt:
        return "macro_alpine_massif";
    case ArchetypeIdentifier::GlacialCryosphereTrough:
        return "macro_exfoliation_dome";
    case ArchetypeIdentifier::CarbonateCascadeTerrace:
        return "macro_soluble_towers";
    case ArchetypeIdentifier::HumusCanopyFloor:
        return "macro_rolling_foothills";
    case ArchetypeIdentifier::BolideImpactField:
        return "macro_caldera_cone";
    case ArchetypeIdentifier::LiquidWaterOcean:
        return "macro_coastal_headland";
    case ArchetypeIdentifier::MoltenSilicateOcean:
        return "macro_effusive_fissure";
    case ArchetypeIdentifier::Fallback:
        break;
    }
    return "material_sphere";
}

} // namespace derivean::engine::surfaceInspection
