#pragma once

#include "crustal-surface/schema/ColumnCrustDifferentiationIncrement.hpp"
#include "crustal-surface/schema/CrustalSurfaceConfiguration.hpp"
#include "crustal-surface/schema/CrustalSurfaceResult.hpp"
#include "crustal-surface/schema/CrustalSurfaceState.hpp"
#include "crustal-surface/schema/SurfaceFluidSourceRecord.hpp"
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

namespace derivean::simulation::history {
class CausalHistoryLedger;
} // namespace derivean::simulation::history

namespace derivean::simulation::crustalSurface {

struct SpeciesPropertyLookup;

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
    std::span<const SurfaceFluidSourceRecord> surfaceFluidSources;
    std::span<const ColumnCrustDifferentiationIncrement> columnDifferentiatedCrustIncrements;
    std::span<const double> upperMantleDynamicPressurePascals{};
    std::span<const double> upperMantleHorizontalDivergencesPerSecond{};
    history::CausalHistoryLedger* historyLedger = nullptr;
    std::uint64_t historyRunIdentifier = 0U;
    std::uint64_t historyPublishSequence = 0U;
};

// Evolves the authoritative L_surface 2D crustal tier across one physical step:
// 1. Barycentrically interpolates continuous 3D mantle/lithosphere fields onto L_surface.
// 2. Solves 2D spherical visco-plastic thin-shell plate motion via geometric multigrid PCG + damage evolution.
// 3. Decays residual prior-step surface fluid heat flux using EOS surface-cap thermal properties and refreshes
//    surfaceSkinTemperatureKelvin BEFORE stratigraphic metamorphism reads it.
// 4. Conservatively advects 4-layer stratigraphy, deposits differentiated column volumes, runs data-driven
//    metamorphism/anatexis/delamination with explicit root recycling ledger, and updates Airy isostasy.
// 5. Evolves material-agnostic multi-species surface fluid transport and uniformly compacts Surface Cap.
[[nodiscard]] std::expected<CrustalSurfaceResult, std::string> evolveCrustalSurface(
    const world::MaterialFields& fields, std::span<const thermodynamics::ThermodynamicState> states,
    std::span<const thermodynamics::ComponentLaw> laws, const MantleColumnCouplingInputs& mantleInputs,
    double durationSeconds, const CrustalSurfaceConfiguration& configuration,
    const CrustalSurfaceState* priorState = nullptr, std::stop_token cancellation = {},
    core::WorkQueue* workQueue = nullptr);

// Refreshes L_surface outer radiating skin temperatures from updated Stefan conductive-lid column temperatures
// combined with surface fluid radiative heat flux (using EOS surface-cap emissivity when lookup is supplied),
// and returns exact Stefan-Boltzmann area-aggregated per-column temperatures.
[[nodiscard]] std::vector<double> refreshSurfaceSkinTemperaturesAndAggregateColumns(
    std::span<const double> columnStefanSkinTemperaturesKelvin, CrustalSurfaceState& stateInOut,
    const SpeciesPropertyLookup* lookup = nullptr, core::WorkQueue* workQueue = nullptr);

} // namespace derivean::simulation::crustalSurface
