#pragma once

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

namespace derivean::simulation::crustalTectonics {

[[nodiscard]] CrustalTectonicsConfiguration makeDefaultCrustalTectonicsConfiguration() noexcept;

// Evolves coupled 3D quasi-static mantle convection, Anderson/Byerlee lithospheric faulting,
// conservative mountain building & rifting with thin-plate flexural spreading, McKenzie Darcy
// buoyant magma ascent & volcanism, and ALE radial hydrostatic re-equilibration across one
// physical interval. Strictly conserves every species mass (< 1e-13), linear momentum, and
// coupled first-law internal energy, and is bitwise identical across WorkQueue thread counts.
[[nodiscard]] std::expected<CrustalTectonicsResult, std::string> evolveConvectionAndTectonics(
    const world::MaterialFields& fields, std::span<const thermodynamics::ThermodynamicState> initialStates,
    const time::PhysicalInterval& interval, std::span<const thermodynamics::ComponentLaw> laws,
    const CrustalTectonicsConfiguration& configuration, std::stop_token cancellation = {},
    core::WorkQueue* workQueue = nullptr, const PlanetaryMorphologyMemory* priorMorphologyMemory = nullptr);

// Convenience overload using the default planetary equations of state and orbit configuration.
[[nodiscard]] std::expected<CrustalTectonicsResult, std::string> evolveConvectionAndTectonics(
    const world::MaterialFields& fields, std::span<const thermodynamics::ThermodynamicState> initialStates,
    const time::PhysicalInterval& interval, std::stop_token cancellation = {}, core::WorkQueue* workQueue = nullptr,
    const PlanetaryMorphologyMemory* priorMorphologyMemory = nullptr);

} // namespace derivean::simulation::crustalTectonics
