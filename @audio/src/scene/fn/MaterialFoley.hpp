#pragma once

#include "codec/type/AudioClip.hpp"
#include "voxel/constant/Materials.hpp"

#include <algorithm>
#include <cmath>
#include <cstdint>

namespace derivean::audio {

enum class FoleySurface : uint8_t { Rock = 0, Dirt = 1, Snow = 2, Liquid = 3 };

enum class FoleyAction : uint8_t { Step = 0, Land = 1, Dig = 2, Place = 3, Collapse = 4 };

// Physical acoustic profile mapping each of DeRivean's 43 simulation materials to its real CC0
// field-recording family plus physically derived timbre modulation (pitch & brightness cutoff).
struct MaterialFoleySpec {
    FoleySurface surface{FoleySurface::Rock};
    float pitchScale{1.0f};       // subtle material stiffness/density pitch scaling (~0.86..1.16)
    float brightnessHz{12000.0f}; // natural material spectral brightness before ISO 9613-1 air absorption
    float gainScale{1.0f};        // relative acoustic loudness (hard stone crisper than soft snow/soil)
};

[[nodiscard]] inline MaterialFoleySpec foleySpecForMaterial(Material mat) noexcept {
    const size_t idx = static_cast<size_t>(material::voxelLithology(mat));
    if (idx >= material::MaterialCount || mat == Material::Air) {
        return {FoleySurface::Dirt, 0.95f, 7500.0f, 0.85f};
    }
    const material::MaterialDefinition& def = *material::MaterialDefinitions[idx];
    if (material::voxelIsMolten(mat) || def.phase == material::Phase::Liquid || def.phase == material::Phase::Gas) {
        return {FoleySurface::Liquid, 1.0f, 14000.0f, 1.0f};
    }
    if (mat == Material::Snow) {
        return {FoleySurface::Snow, 1.0f, 9200.0f, 0.92f};
    }
    if (mat == Material::Ice) {
        return {FoleySurface::Rock, 1.15f, 15500.0f, 1.05f};
    }
    if (def.phase == material::Phase::Granular || def.origin == material::Origin::Unconsolidated
        || mat == Material::Moss || mat == Material::Leaf) {
        if (mat == Material::Gravel) return {FoleySurface::Dirt, 1.06f, 11500.0f, 1.05f};
        if (mat == Material::Sand)   return {FoleySurface::Dirt, 0.96f, 7600.0f, 0.90f};
        if (mat == Material::Moss || mat == Material::Leaf) {
            return {FoleySurface::Dirt, 0.90f, 5400.0f, 0.78f}; // soft muffled forest floor / moss
        }
        return {FoleySurface::Dirt, 0.91f, 6400.0f, 0.92f}; // soil, clay, silt, till, regolith
    }

    // Solid rock/mineral: modulate real stone recording pitch & high-frequency crispness from
    // compressive strength, density, and porosity (hard granite crisper than soft porous chalk/clay).
    const float rho = std::clamp(def.density, 400.0f, 8500.0f);
    const float strengthNorm = std::clamp(std::sqrt(std::max(def.compressiveStrength, 1.0f) / (rho * 0.001f)) / 10.5f, 0.0f, 1.0f);
    const float solidity = std::clamp(1.0f - def.porosity * 1.4f, 0.25f, 1.0f);
    const float hardness = std::clamp(strengthNorm * (0.45f + 0.55f * solidity), 0.0f, 1.0f);
    return {
        FoleySurface::Rock,
        0.88f + 0.18f * hardness,
        6800.0f + 7800.0f * hardness,
        0.88f + 0.20f * hardness,
    };
}

// Selects a real CC0 recording from the surface/action pool without repeating `lastClip` consecutively.
[[nodiscard]] inline SoundId selectFoleyClip(FoleyAction action, FoleySurface surface,
                                             uint32_t& rngState, SoundId& lastClip) noexcept {
    rngState = rngState * 1664525u + 1013904223u;
    const uint32_t pick = rngState >> 8;

    auto chooseFrom = [&](const SoundId* pool, size_t count) noexcept -> SoundId {
        const size_t idx = pick % count;
        SoundId chosen = pool[idx];
        if (count > 1 && chosen == lastClip) {
            const size_t step = 1u + ((rngState >> 16) % (count - 1u));
            chosen = pool[(idx + step) % count];
        }
        lastClip = chosen;
        return chosen;
    };

    switch (action) {
        case FoleyAction::Step:
        case FoleyAction::Land:
            if (surface == FoleySurface::Snow) {
                constexpr SoundId kSnow[4] = {SoundId::StepSnow01, SoundId::StepSnow02, SoundId::StepSnow03, SoundId::StepSnow04};
                return chooseFrom(kSnow, 4);
            }
            if (surface == FoleySurface::Dirt) {
                constexpr SoundId kDirt[4] = {SoundId::StepDirt01, SoundId::StepDirt02, SoundId::StepDirt03, SoundId::StepDirt04};
                return chooseFrom(kDirt, 4);
            }
            {
                constexpr SoundId kRock[4] = {SoundId::StepRock01, SoundId::StepRock02, SoundId::StepRock03, SoundId::StepRock04};
                return chooseFrom(kRock, 4);
            }

        case FoleyAction::Dig:
            if (surface == FoleySurface::Dirt || surface == FoleySurface::Snow) {
                constexpr SoundId kDigDirt[3] = {SoundId::DigDirt01, SoundId::DigDirt02, SoundId::DigDirt03};
                return chooseFrom(kDigDirt, 3);
            }
            {
                constexpr SoundId kDigRock[3] = {SoundId::DigRock01, SoundId::DigRock02, SoundId::DigRock03};
                return chooseFrom(kDigRock, 3);
            }

        case FoleyAction::Place:
            if (surface == FoleySurface::Dirt || surface == FoleySurface::Snow) {
                constexpr SoundId kDigDirt[3] = {SoundId::DigDirt01, SoundId::DigDirt02, SoundId::DigDirt03};
                return chooseFrom(kDigDirt, 3);
            }
            lastClip = SoundId::PlaceRock;
            return SoundId::PlaceRock;

        case FoleyAction::Collapse: {
            constexpr SoundId kCollapse[2] = {SoundId::CollapseRock01, SoundId::CollapseRock02};
            return chooseFrom(kCollapse, 2);
        }
    }
    return SoundId::StepRock01;
}

} // namespace derivean::audio
