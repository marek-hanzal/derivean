#pragma once

#include "material/constant/Materials.hpp"

#include <array>
#include <cstddef>
#include <cstdint>
#include <string_view>

namespace derivean {

// The simulation module owns every material and its physical definition. The engine keeps only
// the per-voxel view its support, grain and liquid systems read, indexed by the same voxel id.
using Material = material::Material;

enum class Matter { Gas, Solid, Granular, Liquid };

struct MaterialInfo {
    std::string_view name;
    uint32_t color;
    float roughness;
    float density;             // kg / m³
    float support;             // kg carried per face at the current voxel size
    float friction;
    Matter matter{Matter::Solid};
    float angleOfRepose{};       // degrees, for loose grains
    float dynamicViscosity{};    // Pa·s, for liquids
    float surfaceTension{};      // N/m, for liquids
    float porosity{};            // 0..1 void fraction for groundwater infiltration
    float conductivity{};        // m/s saturated hydraulic conductivity
};

constexpr Matter matterOf(material::Phase phase) {
    switch (phase) {
        case material::Phase::Gas: return Matter::Gas;
        case material::Phase::Granular: return Matter::Granular;
        case material::Phase::Liquid: return Matter::Liquid;
        case material::Phase::Solid: break;
    }
    return Matter::Solid;
}

constexpr MaterialInfo materialInfoOf(const material::MaterialDefinition& definition) {
    const Matter matter = matterOf(definition.phase);
    return {
        definition.name,
        definition.color,
        definition.roughness,
        definition.density,
        definition.loadCapacity,
        definition.slidingFriction,
        matter,
        // A solid's friction angle is its internal strength, not a slope loose grains settle to.
        matter == Matter::Granular ? definition.frictionAngle : 0.0f,
        definition.dynamicViscosity,
        definition.surfaceTension,
        definition.porosity,
        definition.conductivity,
    };
}

inline constexpr std::array<MaterialInfo, material::MaterialCount> Materials = [] {
    std::array<MaterialInfo, material::MaterialCount> materials{};
    for (size_t id = 0; id < materials.size(); ++id) materials[id] = materialInfoOf(*material::MaterialDefinitions[id]);
    return materials;
}();

inline constexpr auto MoltenMaterials = [] {
    auto materials = Materials;
    const auto& liquid = Materials[size_t(Material::Magma)];
    for (auto& material : materials) {
        material.matter = Matter::Liquid;
        material.support = material.friction = material.angleOfRepose = 0.0f;
        material.porosity = material.conductivity = 0.0f;
        material.dynamicViscosity = liquid.dynamicViscosity;
        material.surfaceTension = liquid.surfaceTension;
    }
    return materials;
}();

inline constexpr const MaterialInfo& materialInfo(Material material) {
    if (uint8_t(material) & material::MoltenPhase) return MoltenMaterials[size_t(material::voxelLithology(material))];
    return Materials[static_cast<size_t>(material)];
}

} // namespace derivean
