#pragma once

#include "geometry/type/Vec3.hpp"
#include "tectonics/type/StructuralFabric.hpp"
#include "tectonics/type/TectonicsContext.hpp"

#include <array>
#include <cstddef>
#include <cstdint>
#include <span>

namespace derivean::core { class Workers; }
namespace derivean::grid { struct IcoGrid; }

namespace derivean::tectonics {

// Andersonian (1951) characteristic fault/fracture dip angle (rad) for a boundary class.
float andersonDipForBoundary(BoundaryClass boundary);

// Parallel-transports tangent vector `v` from unit normal `from` to unit normal `to` on S^2.
geometry::Vec3 parallelTransportTangentS2(geometry::Vec3 v, geometry::Vec3 from, geometry::Vec3 to);

// Records or merges one structural/fracture family into `cell` without collapsing orthogonal or
// conjugate 3D sets (merges only when unoriented 3D plane normals agree within 25 deg).
void recordStructuralFamily(CellFabric& cell, geometry::Vec3 cellNormal, const StructuralFamily& incoming);

// Builds and records a deformation-induced structural family for an active tectonic edge on `cell`.
void recordEdgeDeformationFamily(CellFabric& cell, geometry::Vec3 cellNormal, geometry::Vec3 strikeAtCell,
                                 BoundaryClass boundary, float dipAzimuthSign, double edgeGain, double ageYears);

// Weighted multi-family merge (used by conservative transport and barycentric terrain queries)
// preserving distinct orthogonal families rather than collapsing them to an isotropic average.
void mergeWeightedFamilies(std::array<StructuralFamily, MaxStructuralFamilies>& dst,
                           std::array<double, MaxStructuralFamilies>& dstWeight,
                           uint8_t& dstCount,
                           geometry::Vec3 targetNormal,
                           const StructuralFamily& src,
                           double srcWeight);
void mergeWeightedFamiliesCached(std::array<StructuralFamily, MaxStructuralFamilies>& dst,
                                 std::array<double, MaxStructuralFamilies>& dstWeight,
                                 uint8_t& dstCount,
                                 std::array<geometry::Vec3, MaxStructuralFamilies>& dstNormals,
                                 uint8_t& cachedNormalCount,
                                 geometry::Vec3 targetNormal,
                                 const StructuralFamily& src,
                                 double srcWeight);

// Deterministic sort by descending intensity, tie-breaking on (kind, dipRad).
void sortStructuralFamilies(std::array<StructuralFamily, MaxStructuralFamilies>& fams, uint8_t count);

// Synchronizes material-advected fault segments from active dual-edge kinematics while preserving
// fossil advected faults and rebuilding the deterministic cell->fault CSR lookup index.
void syncAdvectedFaultsFromEdges(const TectonicsContext& ctx, double dtYears,
                                 std::span<const uint8_t> edgeActiveMask, core::Workers* workers = nullptr);

// Rigidly advects all material-bound faults on S^2 with the plate velocity field (midpoint RK2),
// detaching migrated faults from static grid edges so fossil faults travel with drifting continents.
void advectFaults(const CrustTransportContext& ctx, double dtYears, core::Workers* workers = nullptr,
                  bool rebuildIndex = true);

// Rebuilds the deterministic CSR cell->fault index on `fabric` (called after sync, advect, and load).
void rebuildFaultIndex(const grid::IcoGrid& grid, StructuralFabric& fabric, core::Workers* workers = nullptr);

// Deposits a stratigraphic unit onto the top of `cell.strata`, merging adjacent compatible episodes
// when full while conserving total solid-rock equivalent thickness.
void depositStratigraphicUnit(CellFabric& cell, const StratigraphicUnit& deposit);

// Erodes `erodedM` strictly from the topmost stratigraphic units downward, recording truncated
// unit IDs so finer layers never regenerate removed beds from coarse parent averages.
void erodeStratigraphicColumn(CellFabric& cell, double erodedM);

// Stamps a contact-metamorphic intrusive or hydrothermal fluid-thermal alteration pulse onto
// affected stratigraphic units without erasing their depositional history.
void applyHydrothermalIntrusivePulse(CellFabric& cell, double pulseTempK, double alterationStrength,
                                     double ageYears, double affectedDepthM, bool fromBase = false);

// Updates overburden compaction (Athy / Sclater-Christie), diagenetic cementation, competence,
// monotonic peak P-T, and tectonic bedding tilt across all units in `cell.strata`.
// When `recordedPoreWaterM >= 0`, allocates the conserved cell pore-water stock (m water column)
// proportionally across compacted layer pore capacity (capped at full saturation); otherwise uses
// `poreSaturation` in [0, 1]. `surfacePressurePa` includes atmosphere plus standing water overburden.
void updateStratigraphicBurialAndDiagenesis(CellFabric& cell, double surfaceTempK, double geothermKPerM,
                                            double surfacePressurePa, double tectonicTiltRad,
                                            geometry::Vec3 tiltStrike, double dtYears,
                                            double poreSaturation = 1.0, double recordedPoreWaterM = -1.0);

// Derives normalized coarse FaciesShare directly from the persistent stratigraphic stack.
void syncFaciesFromStrata(CellFabric& cell);

// Default intrinsic mechanical competence [0..1] for a stratigraphic lithology and cementation.
float lithologyCompetence(StratigraphicLithology lithology, float cementation, float peakTempK,
                          float intrusivePulseTempK);

// Surface competence (topmost unit) and maximum adjacent-unit competence contrast (knickpoint/cliff driver).
float surfaceCompetenceOf(const CellFabric& cell);
float maxCompetenceContrastOf(const CellFabric& cell);

} // namespace derivean::tectonics
