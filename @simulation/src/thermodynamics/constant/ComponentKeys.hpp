#pragma once
#include <cstdint>

namespace derivean::simulation::thermodynamics {
inline constexpr std::uint32_t noComponentKey = 0U;
inline constexpr std::uint32_t ironComponent = 2U;
inline constexpr std::uint32_t forsteriteComponent = 3U;
inline constexpr std::uint32_t basaltComponent = 4U;
inline constexpr std::uint32_t felsicComponent = 5U;
inline constexpr std::uint32_t eclogiteComponent = 6U;
inline constexpr std::uint32_t sulfurComponent = 7U;
inline constexpr std::uint32_t waterComponent = 8U;
inline constexpr std::uint32_t carbonDioxideComponent = 9U;
inline constexpr std::uint32_t nitrogenComponent = 10U;
inline constexpr std::uint32_t evaporiteComponent = 11U;

// Conserved chemical families for exact mass conservation across petrologic reactions.
inline constexpr std::uint32_t metallicChemicalFamily = 1U;
inline constexpr std::uint32_t silicateChemicalFamily = 2U;
inline constexpr std::uint32_t volatileChemicalFamily = 3U;
inline constexpr std::uint32_t hydrousChemicalFamily = 4U;
} // namespace derivean::simulation::thermodynamics
