#pragma once

#include "crustal-tectonics/schema/TectonicSurfaceState.hpp"

#include <cstddef>
#include <cstdint>
#include <expected>
#include <span>
#include <string>
#include <vector>

namespace derivean::engine::planetArchive {

// Serializes committed per-column tectonic diagnostics (fault regimes, stresses, BDT depths, volcanic eruption rates,
// convective heat flux for local surface-flow substrate transfer) and TectonicsLedger losslessly in binary64.
[[nodiscard]] std::expected<std::vector<std::byte>, std::string> encodeTectonicSurfaceState(
    const simulation::crustalTectonics::TectonicSurfaceState& surfaceState);

// Decodes and validates a binary64 TectonicSurfaceState archive record matching the restored Voronoi column count.
[[nodiscard]] std::expected<simulation::crustalTectonics::TectonicSurfaceState, std::string> decodeTectonicSurfaceState(
    std::span<const std::byte> bytes, std::uint32_t expectedColumnCount);

} // namespace derivean::engine::planetArchive
