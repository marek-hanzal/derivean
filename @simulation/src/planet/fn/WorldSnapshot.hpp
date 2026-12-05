#pragma once

#include "geometry/type/Vec3.hpp"
#include "grid/type/PlanetaryGrids.hpp"
#include "planet/type/EventLedger.hpp"
#include "planet/type/Planet.hpp"
#include "planet/type/World.hpp"
#include "planet/type/WorldSnapshot.hpp"
#include "volcanism/type/VolcanicTerrain.hpp"

#include <memory>
#include <vector>

namespace derivean::planet {

// Single authoritative production grid profile owned inside @simulation.
[[nodiscard]] grid::PlanetaryGridSpec productionGridSpec() noexcept;

// Returns the semantic grid specification backing a planet instance.
[[nodiscard]] grid::PlanetaryGridSpec planetGridSpec(const Planet& planet) noexcept;

// Checks whether a planet uses the active production grid profile or an explicit grid spec.
[[nodiscard]] bool matchesProductionProfile(const Planet& planet) noexcept;
[[nodiscard]] bool matchesGridSpec(const Planet& planet, grid::PlanetaryGridSpec spec) noexcept;

// O(1) scalar planetary metadata (zero grid-cell iteration; safe on 120 Hz and per-cell hot paths).
// Leaves `landFraction` at 0.0; call `computeLandFraction` or `summarizePlanet` when telemetry needs land area.
[[nodiscard]] PlanetSummary planetMeta(const Planet& planet) noexcept;

// Computes Voronoi-area-weighted dry land fraction in [0, 1] over TectonicGrid cells.
[[nodiscard]] double computeLandFraction(const Planet& planet) noexcept;

// Computes full semantic planetary telemetry including Voronoi-area-weighted landFraction.
[[nodiscard]] PlanetSummary summarizePlanet(const Planet& planet);

// Synchronizes planetary rotation rate and day length to committed geological time.
void syncPlanetRotationClock(Planet& planet);

// Clears sub-step pending years on a committed planet (used after stopping/finalizing evolution).
void resetPlanetPendingYears(Planet& planet) noexcept;

// Reports whether derived ocean/climate surface fields are already populated on a committed planet.
[[nodiscard]] bool hasPublishedSurface(const Planet& planet) noexcept;

// Lightweight immutable preview snapshot owned by @simulation for live globe streaming & UI hover.
[[nodiscard]] std::shared_ptr<const Planet> makeGlobePreviewSnapshot(const Planet& planet);

// Read-only semantic accessors for UI & engine inspection without touching internal Planet sub-structs.
[[nodiscard]] const std::vector<PlanetaryEvent>& planetEvents(const Planet& planet) noexcept;
[[nodiscard]] const std::vector<volcanism::VolcanicVent>& planetVolcanicVents(const Planet& planet) noexcept;
[[nodiscard]] const volcanism::VolcanicDepositSnapshot* planetVolcanicDeposits(const Planet& planet) noexcept;

// Returns the eagerly published immutable WorldSnapshot with complete temporal provenance metadata.
// Strictly const with zero lazy cache mutation on read (populated at makeWorld and each geology commit).
[[nodiscard]] WorldSnapshot currentWorldSnapshot(
    const World& world, FieldValidityKind validityKind = FieldValidityKind::Instantaneous);

// Compatibility aliases for `currentWorldSnapshot`.
[[nodiscard]] WorldSnapshot publishWorldSnapshot(
    const World& world, FieldValidityKind validityKind = FieldValidityKind::Instantaneous);
[[nodiscard]] WorldSnapshot publishWorldSnapshot(
    World& world, FieldValidityKind validityKind = FieldValidityKind::Instantaneous);

// Re-publishes a parent-basin/regional river crossing contract (e.g. impoundment, damming, breach),
// producing a new immutable crossing block and advancing `world.snapshotRevision` without mutating prior snapshots.
void republishRiverCrossing(World& world, const RiverCrossingContract& updated);

// Projects planetary material, structural, process, and fluvial contracts into a regional cascade patch.
// Supports both live World queries and direct sampling from any retained historical WorldSnapshot.
[[nodiscard]] RegionalFieldPatch sampleRegionalPatch(
    const WorldSnapshot& snapshot, geometry::Vec3 centerDir, double radiusM,
    double requestedTimeYears = -1.0);
[[nodiscard]] RegionalFieldPatch sampleRegionalPatch(
    World& world, geometry::Vec3 centerDir, double radiusM,
    double requestedTimeYears = -1.0,
    FieldValidityKind validityKind = FieldValidityKind::Instantaneous);
[[nodiscard]] RegionalFieldPatch sampleRegionalPatch(
    const World& world, geometry::Vec3 centerDir, double radiusM,
    double requestedTimeYears = -1.0,
    FieldValidityKind validityKind = FieldValidityKind::Instantaneous);

} // namespace derivean::planet
