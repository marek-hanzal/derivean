#pragma once

#include "stratified-continuum/schema/StratifiedContinuumMaterialCatalog.hpp"

#include <cstdint>

namespace derivean::engine::stratifiedContinuum {

// Convenience row indices into the default data-driven catalog (never branched on by physics laws).
inline constexpr std::uint32_t permeableGranularSolidRowIndex = 0U;
inline constexpr std::uint32_t lowPermeabilitySealSolidRowIndex = 1U;
inline constexpr std::uint32_t solubleCrystallineSolidRowIndex = 2U;
inline constexpr std::uint32_t ferruginousCementedCapSolidRowIndex = 3U;
inline constexpr std::uint32_t fracturedCrystallineSolidRowIndex = 4U;

inline constexpr std::uint32_t aqueousCarrierFluidRowIndex = 0U;
inline constexpr std::uint32_t salineBrineCarrierFluidRowIndex = 1U;
inline constexpr std::uint32_t silicateMeltCarrierFluidRowIndex = 2U;

inline constexpr std::uint32_t retrogradeSolubleSpeciesRowIndex = 0U;
inline constexpr std::uint32_t progradeSilicaSpeciesRowIndex = 1U;
inline constexpr std::uint32_t ferricOxideSpeciesRowIndex = 2U;
inline constexpr std::uint32_t evaporiteSaltSpeciesRowIndex = 3U;

// Constructs the default data-driven solid, carrier fluid, and reactive solute tables from published SI values.
[[nodiscard]] StratifiedContinuumMaterialCatalog buildDefaultStratifiedContinuumCatalog() noexcept;

} // namespace derivean::engine::stratifiedContinuum
