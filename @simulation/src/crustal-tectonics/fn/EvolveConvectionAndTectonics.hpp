#pragma once

#include "crustal-surface/schema/CrustalSurfaceState.hpp"
#include "crustal-tectonics/schema/CrustalTectonicsConfiguration.hpp"
#include "crustal-tectonics/schema/CrustalTectonicsResult.hpp"
#include "crustal-tectonics/schema/PlanetaryMorphologyMemory.hpp"
#include "matter/schema/MaterialFields.hpp"
#include "sample-time/schema/PhysicalInterval.hpp"
#include "thermodynamics/schema/ComponentLaw.hpp"
#include "thermodynamics/schema/ThermodynamicState.hpp"

#include <expected>
#include <span>
#include <stop_token>
#include <string>

namespace derivean::core {
class WorkQueue;
} // namespace derivean::core

namespace derivean::simulation::history {
class CausalHistoryLedger;
} // namespace derivean::simulation::history

namespace derivean::simulation::crustalTectonics {

[[nodiscard]] CrustalTectonicsConfiguration makeDefaultCrustalTectonicsConfiguration() noexcept;

// Evolves coupled 3D quasi-static mantle convection, data-driven 6-rock petrologic differentiation and
// metamorphism, lithospheric stress evaluation, conservative crustal thickening & rifting, McKenzie Darcy
// buoyant magma ascent & volcanism, authoritative L_surface 2D visco-plastic plate tectonics / 4-layer
// stratigraphy / viscous lava emplacement, and ALE radial hydrostatic re-equilibration across one interval.
// Strictly conserves chemical-family & total mass (< 1e-13) and coupled first-law internal energy, and is
// bitwise identical across WorkQueue thread counts.
[[nodiscard]] std::expected<CrustalTectonicsResult, std::string> evolveConvectionAndTectonics(
    const world::MaterialFields& fields, std::span<const thermodynamics::ThermodynamicState> initialStates,
    const time::PhysicalInterval& interval, std::span<const thermodynamics::ComponentLaw> laws,
    const CrustalTectonicsConfiguration& configuration, std::stop_token cancellation = {},
    core::WorkQueue* workQueue = nullptr, const PlanetaryMorphologyMemory* priorMorphologyMemory = nullptr,
    const crustalSurface::CrustalSurfaceState* priorCrustalSurface = nullptr,
    history::CausalHistoryLedger* historyLedger = nullptr, std::uint64_t historyRunIdentifier = 0U,
    std::uint64_t historyPublishSequence = 0U);

// Convenience overload using the default planetary equations of state and orbit configuration.
[[nodiscard]] std::expected<CrustalTectonicsResult, std::string> evolveConvectionAndTectonics(
    const world::MaterialFields& fields, std::span<const thermodynamics::ThermodynamicState> initialStates,
    const time::PhysicalInterval& interval, std::stop_token cancellation = {}, core::WorkQueue* workQueue = nullptr,
    const PlanetaryMorphologyMemory* priorMorphologyMemory = nullptr,
    const crustalSurface::CrustalSurfaceState* priorCrustalSurface = nullptr,
    history::CausalHistoryLedger* historyLedger = nullptr, std::uint64_t historyRunIdentifier = 0U,
    std::uint64_t historyPublishSequence = 0U);

} // namespace derivean::simulation::crustalTectonics
