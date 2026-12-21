#pragma once

#include "column-impacts/schema/ColumnImpactStepSummary.hpp"
#include "column-impacts/schema/ColumnImpactSurfaceResurfacing.hpp"
#include "column-impacts/schema/NewlyCreatedMacroCraters.hpp"
#include "crustal-impacts/schema/PhysicalBolideImpactEvent.hpp"
#include "planet-columns/schema/PlanetColumns.hpp"
#include "sample-time/schema/PhysicalInterval.hpp"

#include <cstdint>
#include <expected>
#include <span>
#include <stop_token>
#include <string>
#include <vector>

namespace derivean::core {
class WorkQueue;
} // namespace derivean::core

namespace derivean::simulation::columnImpacts {

// Initializes ImpactCraterCatalog arrays on PlanetColumns to match the carrier VoronoiSphereGrid and initial thermal
// competence (even generation for solid crust, odd generation for super-solidus magma ocean).
void initializeColumnImpactCatalog(planetColumns::PlanetColumns& columns) noexcept;

// Generates the sorted deterministic stream of incoming bolide events inside exact [begin, end) once per coupled step
// so sub-windowed magma-ocean evolution can slice contiguous arrival spans without regenerating 25 kyr stream buckets.
[[nodiscard]] std::vector<crustalImpacts::PhysicalBolideImpactEvent> generateColumnBolideEventsInInterval(
    const planetColumns::PlanetColumns& columns, const time::PhysicalInterval& interval);

// Enumerates sorted unique whole-second arrival timestamps of incoming bolides inside exact [begin, end) so rapid
// fluid-lid solidification sub-windows can advance thermal state cleanly to each phase-crossing impact's arrival time.
[[nodiscard]] std::vector<std::int64_t> listExactBolideArrivalWholeSeconds(const planetColumns::PlanetColumns& columns,
                                                                           const time::PhysicalInterval& interval);

// Phase 1 (Transactional impulse): Delivers exact dt-invariant physical bolides over [begin, end), conserving
// constituent mass (metallic iron vs silicate), incoming enthalpy, shock heating, linear/angular momentum, basin
// excavation, and O'Neill through-lithosphere plate cracking. Guarantees transactional atomicity on capacity overflow
// and cancellation so neither columns nor newlyCreatedOut are partially mutated on error.
[[nodiscard]] std::expected<ColumnImpactStepSummary, std::string> applyIncomingColumnBolides(
    planetColumns::PlanetColumns& columns, const time::PhysicalInterval& interval,
    NewlyCreatedMacroCraters* newlyCreatedOut = nullptr, std::stop_token cancellation = {},
    core::WorkQueue* workQueue = nullptr);

// Candidate-owned fast path for orchestrators (such as AdvancePlanetColumns) that already own a disposable candidate
// PlanetColumns copy and discard it entirely on error or cancellation, avoiding redundant candidate cloning.
[[nodiscard]] std::expected<ColumnImpactStepSummary, std::string> applyIncomingColumnBolidesToCandidate(
    planetColumns::PlanetColumns& candidateColumns, const time::PhysicalInterval& interval,
    NewlyCreatedMacroCraters* newlyCreatedOut = nullptr, std::stop_token cancellation = {},
    core::WorkQueue* workQueue = nullptr);

// Applies a pre-generated span of bolide impact events directly to a disposable candidate PlanetColumns, refreshing
// hydrostatic atmosphere pressures per bolide and radiative transfer once at the end of the batch.
[[nodiscard]] std::expected<ColumnImpactStepSummary, std::string> applyBolideImpactEventsToCandidate(
    planetColumns::PlanetColumns& candidateColumns, std::span<const crustalImpacts::PhysicalBolideImpactEvent> events,
    NewlyCreatedMacroCraters* newlyCreatedOut = nullptr, std::stop_token cancellation = {},
    core::WorkQueue* workQueue = nullptr);

// Phase 2 (Post-tectonics catalog advection & relaxation): Runs double-buffered parallel deterministic RK2
// semi-Lagrangian advection of material origins, surface generations, fluence, burial, degradation, and cohort history
// tracks; applies dt-independent physical resurfacing survival & volcanic burial; and advances macro craters causally
// with conservative host-cell gardening eviction beyond the retention bound.
[[nodiscard]] std::expected<void, std::string> advectAndRelaxColumnImpactCatalog(
    planetColumns::PlanetColumns& columns, const time::PhysicalInterval& interval,
    const ColumnImpactSurfaceResurfacing& surfaceResurfacing = {},
    const NewlyCreatedMacroCraters* newlyCreated = nullptr, std::stop_token cancellation = {},
    core::WorkQueue* workQueue = nullptr);

// Standalone convenience wrapper combining applyIncomingColumnBolides and advectAndRelaxColumnImpactCatalog.
[[nodiscard]] std::expected<ColumnImpactStepSummary, std::string> evolveColumnImpacts(
    planetColumns::PlanetColumns& columns, const time::PhysicalInterval& interval, std::stop_token cancellation = {},
    core::WorkQueue* workQueue = nullptr, const ColumnImpactSurfaceResurfacing& surfaceResurfacing = {});

} // namespace derivean::simulation::columnImpacts
