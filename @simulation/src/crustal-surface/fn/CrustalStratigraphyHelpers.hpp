#pragma once

#include "crustal-surface/schema/CrustalSurfaceState.hpp"
#include "thermodynamics/schema/ComponentLaw.hpp"

#include <array>
#include <cstdint>
#include <span>

namespace derivean::simulation::crustalSurface {

inline constexpr std::uint32_t maximumIndexedSpeciesKey = 32U;

// Compact dense lookup table indexed by species component key (< 32) for zero-branch inner loops.
struct SpeciesPropertyLookup {
    std::array<const thermodynamics::MaterialEquationOfState*, maximumIndexedSpeciesKey> equations{};
    std::array<double, maximumIndexedSpeciesKey> referenceDensitiesKilogramsPerCubicMeter{};
    std::uint8_t defaultMantleSpeciesKey = 0U;
    double defaultMantleDensityKilogramsPerCubicMeter = 3300.0;
};

[[nodiscard]] std::uint32_t computeCrustalSurfaceSubdivisionLevel(std::uint32_t mantleSubdivisionLevel) noexcept;

[[nodiscard]] SpeciesPropertyLookup buildSpeciesPropertyLookup(
    std::span<const thermodynamics::ComponentLaw> laws) noexcept;

[[nodiscard]] double speciesReferenceDensity(const SpeciesPropertyLookup& lookup, std::uint8_t speciesKey) noexcept;

[[nodiscard]] double computeLayerDensityKilogramsPerCubicMeter(const CrustalSurfaceState& state,
                                                               const SpeciesPropertyLookup& lookup,
                                                               std::uint32_t layerIndex,
                                                               std::uint32_t cellIndex) noexcept;

// Mixes an incoming volume of (incomingPrimary, incomingSecondary, incomingSecondaryFraction) into a cell's
// stratigraphic layer, preserving total thickness and retaining the two highest-volume species deterministically.
void mixLayerComposition(CrustalSurfaceState& state, std::uint32_t layerIndex, std::uint32_t cellIndex,
                         double existingThicknessMeters, double incomingThicknessMeters,
                         std::uint8_t incomingPrimaryKey, std::uint8_t incomingSecondaryKey,
                         double incomingSecondaryFraction) noexcept;

// Computes Airy isostatic elevation for a single cell from its 3 crustal layers above mantle basement.
[[nodiscard]] double computeCellAiryElevationMeters(const CrustalSurfaceState& state,
                                                    const SpeciesPropertyLookup& lookup, std::uint32_t cellIndex,
                                                    double ambientMantleDensityKilogramsPerCubicMeter) noexcept;

// Computes excess negative buoyancy mass per unit area [kg/m^2] from any stratigraphic layer denser than mantle.
[[nodiscard]] double computeCellNegativeBuoyancyMassPerSquareMeter(
    const CrustalSurfaceState& state, const SpeciesPropertyLookup& lookup, std::uint32_t cellIndex,
    double ambientMantleDensityKilogramsPerCubicMeter) noexcept;

} // namespace derivean::simulation::crustalSurface
