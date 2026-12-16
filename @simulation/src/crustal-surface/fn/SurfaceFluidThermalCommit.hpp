#pragma once

#include "crustal-surface/fn/AdvanceSurfaceFluidGravityCurrent.hpp"
#include "crustal-surface/fn/CrustalStratigraphyHelpers.hpp"
#include "crustal-surface/schema/CrustalSurfaceState.hpp"
#include "crustal-surface/schema/SurfaceFluidSourceRecord.hpp"

#include <array>
#include <cstdint>
#include <span>

namespace derivean::simulation::crustalSurface {

[[nodiscard]] double resolveSurfaceFluidSpreadDurationSeconds(const SurfaceFluidSourceRecord& record,
                                                              double stepDurationSeconds) noexcept;

[[nodiscard]] SurfaceFluidRheologyParameters buildSurfaceFluidRecordRheology(const SurfaceFluidSourceRecord& record,
                                                                             double lockupFraction) noexcept;

[[nodiscard]] std::uint32_t resolveSourceRefractorySpecies(
    const SurfaceFluidSourceRecord& record, const SpeciesPropertyLookup& lookup,
    std::array<SurfaceFluidSpeciesComponent, maximumSurfaceFluidSpeciesCount>& resolvedOut) noexcept;

void commitDepositedSurfaceFluidCell(const SurfaceFluidRheologyParameters& rheology,
                                     std::span<const SpeciesThicknessContribution> speciesContributions,
                                     std::uint32_t cellIndex, double depositedThickness,
                                     double initialFluidTemperatureKelvin, double stepDurationSeconds,
                                     CrustalSurfaceState& stateInOut) noexcept;

} // namespace derivean::simulation::crustalSurface
