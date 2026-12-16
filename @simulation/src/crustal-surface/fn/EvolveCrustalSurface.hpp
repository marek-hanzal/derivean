#pragma once

#include "crustal-surface/schema/CrustalSurfaceConfiguration.hpp"
#include "crustal-surface/schema/CrustalSurfaceResult.hpp"
#include "crustal-surface/schema/CrustalSurfaceState.hpp"
#include "crustal-tectonics/fn/AdvanceVolcanicColumn.hpp"
#include "matter/schema/MaterialFields.hpp"
#include "thermodynamics/schema/ComponentLaw.hpp"
#include "thermodynamics/schema/ThermodynamicState.hpp"
#include "vector/schema/Vector3Double.hpp"

#include <expected>
#include <span>
#include <stop_token>
#include <string>
#include <vector>

namespace derivean::core {
class WorkQueue;
} // namespace derivean::core

namespace derivean::simulation::crustalSurface {

// Purely continuous, category-free physical inputs from the 3D mantle column step (zero FaultRegime fields).
struct MantleColumnCouplingInputs {
    std::span<const core::Vector3Double> basalVelocitiesMetersPerSecond;
    std::span<const double> upperMantleViscositiesPascalSeconds;
    std::span<const double> basalShearThicknessesMeters;
    std::span<const double> conductiveCrustThicknessesMeters;
    std::span<const double> intactYieldStressPascals;
    std::span<const double> lithosphereCreepViscositiesPascalSeconds;
    std::span<const double> surfaceFluidMobilityFactors;
    std::span<const double> columnRadiatingSurfaceTemperaturesKelvin;
    std::span<const crustalTectonics::VolcanicColumnEruptionRecord> volcanicEruptions;
    std::span<const double> columnNewLowerCrustThicknessMeters;
    std::span<const std::uint8_t> columnNewLowerCrustSpeciesKeys;
    std::span<const double> columnNewUpperCrustThicknessMeters;
    std::span<const std::uint8_t> columnNewUpperCrustSpeciesKeys;
};

// Evolves the authoritative L_surface 2D crustal tier across one physical step:
// 1. Barycentrically interpolates continuous 3D mantle/lithosphere fields onto L_surface.
// 2. Solves 2D spherical visco-plastic thin-shell plate motion via geometric multigrid PCG + damage evolution.
// 3. Conservatively advects 4-layer stratigraphy, runs data-driven metamorphism/anatexis, updates Airy isostasy.
// 4. Emplaces physically erupted lava (continuous tensor fissures/conduits + Huppert viscous downhill spread +
//    radiative solidification + volatile condensation) and updates outer radiating surfaceSkinTemperatureKelvin.
[[nodiscard]] std::expected<CrustalSurfaceResult, std::string> evolveCrustalSurface(
    const world::MaterialFields& fields, std::span<const thermodynamics::ThermodynamicState> states,
    std::span<const thermodynamics::ComponentLaw> laws, const MantleColumnCouplingInputs& mantleInputs,
    double durationSeconds, const CrustalSurfaceConfiguration& configuration,
    const CrustalSurfaceState* priorState = nullptr, std::stop_token cancellation = {},
    core::WorkQueue* workQueue = nullptr);

// Refreshes L_surface outer radiating skin temperatures from updated Stefan conductive-lid column temperatures
// combined with active lava temperatures, and returns exact Stefan-Boltzmann area-aggregated per-column temperatures.
[[nodiscard]] std::vector<double> refreshSurfaceSkinTemperaturesAndAggregateColumns(
    std::span<const double> columnStefanSkinTemperaturesKelvin, CrustalSurfaceState& stateInOut);

} // namespace derivean::simulation::crustalSurface
