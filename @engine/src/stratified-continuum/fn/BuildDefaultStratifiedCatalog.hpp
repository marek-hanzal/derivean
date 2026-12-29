#pragma once

#include "stratified-continuum/schema/StratifiedContinuumMaterialCatalog.hpp"

#include <cstdint>

namespace derivean::engine::stratifiedContinuum {

// Physical constituent end-member row indices into the default data-driven catalog (never branched on by physics laws).
// Order matches ColumnStratigraphy and StratigraphicSubgridHorizonUnit constituent channels [0..6].
inline constexpr std::uint32_t maficSilicateEndMemberSolidRowIndex = 0U;
inline constexpr std::uint32_t felsicSilicateEndMemberSolidRowIndex = 1U;
inline constexpr std::uint32_t coarseSiliciclasticEndMemberSolidRowIndex = 2U;
inline constexpr std::uint32_t fineArgillaceousEndMemberSolidRowIndex = 3U;
inline constexpr std::uint32_t carbonateCrystallineEndMemberSolidRowIndex = 4U;
inline constexpr std::uint32_t evaporiteCrystallineEndMemberSolidRowIndex = 5U;
inline constexpr std::uint32_t ironOxideEndMemberSolidRowIndex = 6U;

inline constexpr std::uint32_t aqueousCarrierFluidRowIndex = 0U;
inline constexpr std::uint32_t salineBrineCarrierFluidRowIndex = 1U;
inline constexpr std::uint32_t silicateMeltCarrierFluidRowIndex = 2U;

inline constexpr std::uint32_t retrogradeSolubleSpeciesRowIndex = 0U;
inline constexpr std::uint32_t progradeSilicaSpeciesRowIndex = 1U;
inline constexpr std::uint32_t ferricOxideSpeciesRowIndex = 2U;
inline constexpr std::uint32_t evaporiteSaltSpeciesRowIndex = 3U;

// Constructs the default data-driven solid end-member, carrier fluid, and reactive solute tables from published SI
// values.
[[nodiscard]] StratifiedContinuumMaterialCatalog buildDefaultStratifiedContinuumCatalog() noexcept;

} // namespace derivean::engine::stratifiedContinuum
