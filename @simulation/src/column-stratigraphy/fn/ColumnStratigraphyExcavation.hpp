#pragma once

#include "column-stratigraphy/schema/ColumnStratigraphyState.hpp"
#include "column-stratigraphy/schema/ExplicitConstituentRemovalResult.hpp"
#include "column-stratigraphy/schema/StratigraphicExcavationResult.hpp"

#include <cstddef>

namespace derivean::simulation::columnStratigraphy {

// Top-down preview of mafic vs. felsic silicate provenance detached from the exposed surface units (zero mutation).
// Shared cleanly by column-erosion and column-aeolian, breaking the column-aeolian -> column-erosion SCC include edge.
struct TopDownSilicateCompositionSplit {
    double maficSilicateMassPerAreaKilogramsPerSquareMeter = 0.0;
    double felsicSilicateMassPerAreaKilogramsPerSquareMeter = 0.0;
    double coarseClasticMassPerAreaKilogramsPerSquareMeter = 0.0;
    double fineClasticMassPerAreaKilogramsPerSquareMeter = 0.0;
};

[[nodiscard]] TopDownSilicateCompositionSplit previewTopDownSilicateCompositionSplit(
    const ColumnStratigraphyState& state, std::size_t columnIndex,
    double requestedSilicateMassPerAreaKilogramsPerSquareMeter) noexcept;

// Excavates up to requestedSilicateMassPerAreaKilogramsPerSquareMeter (and proportional carbonate/evaporite/iron/pore
// fluid within each traversed horizon) strictly from the exposed top unit downward, stripping depleted surface units
// to exhume underlying lithified basement and returning exact conserved solid & liberated pore fluid areal densities.
[[nodiscard]] StratigraphicExcavationResult excavateColumnStratigraphyTopDown(
    ColumnStratigraphyState& state, std::size_t columnIndex, double requestedSilicateMassPerAreaKilogramsPerSquareMeter,
    bool excavateSurfaceIron, bool markErosionHiatus = true, double maximumCarbonateRemovalFraction = 1.0) noexcept;

// Excavates explicit target areal masses of (mafic, felsic, surfaceIron, carbonate, evaporite) top-down across exposed
// horizons, returning exact actually-removed constituent masses and liberated pore fluid & solutes [kg/m^2] so no
// caller can ever credit a destination with more mass than was removed from stratigraphy.
[[nodiscard]] ExplicitConstituentRemovalResult removeExplicitConstituentsTopDownFromColumnStratigraphy(
    ColumnStratigraphyState& state, std::size_t columnIndex, double removedMaficPerArea, double removedFelsicPerArea,
    double removedCoarsePerArea, double removedFinePerArea, double removedCarbonatePerArea,
    double removedEvaporitePerArea, double removedIronPerArea, bool markErosionHiatus = true) noexcept;

// Withdraws crystalline felsic mass strictly from basal horizons (unit 0..k, bottom-up) for Bird (1991) lower-crustal
// ductile Poiseuille spreading without disturbing surficial sediments, carbonates, evaporites, or pore fluid.
double withdrawBasalFelsicFromColumnStratigraphy(ColumnStratigraphyState& state, std::size_t columnIndex,
                                                 double requestedFelsicMassPerAreaKilogramsPerSquareMeter) noexcept;

// Computes total basal crystalline felsic areal mass density available for ductile lower-crustal spreading.
[[nodiscard]] double computeAvailableCrystallineFelsicMassPerAreaKilogramsPerSquareMeter(
    const ColumnStratigraphyState& state, std::size_t columnIndex) noexcept;

// Removes delaminated mafic lower-crustal root strictly from basal horizons (unit 0..k), returning exact liberated
// basal pore fluid, dissolved solutes, deep-buried carbonate CO2, evaporite salt, and co-segregated metallic iron
// areal mass densities [kg/m^2].
struct BasalRemovalVolatileOutput {
    double removedCarbonateCarbonDioxideMassPerAreaKilogramsPerSquareMeter = 0.0;
    double removedEvaporiteMassPerAreaKilogramsPerSquareMeter = 0.0;
    double removedPoreFluidMassPerAreaKilogramsPerSquareMeter = 0.0;
    double removedCarbonateSoluteMassPerAreaKilogramsPerSquareMeter = 0.0;
    double removedSilicaAndIronSoluteMassPerAreaKilogramsPerSquareMeter = 0.0;
    double removedHaliteSaltsSoluteMassPerAreaKilogramsPerSquareMeter = 0.0;
    double removedSurfaceIronMassPerAreaKilogramsPerSquareMeter = 0.0;
};

[[nodiscard]] BasalRemovalVolatileOutput removeBasalDelaminatedMaficFromColumnStratigraphy(
    ColumnStratigraphyState& state, std::size_t columnIndex,
    double removedMaficMassPerAreaKilogramsPerSquareMeter) noexcept;

// Removes dense metallic iron strictly bottom-up across horizons (unit 0..k, deepest diapiric horizons first) so
// foundering/delaminating metallic slabs sink conservatively while preserving thin surficial oxidized veneers.
[[nodiscard]] BasalRemovalVolatileOutput removeBasalSurfaceIronFromColumnStratigraphy(
    ColumnStratigraphyState& state, std::size_t columnIndex,
    double requestedSurfaceIronMassPerAreaKilogramsPerSquareMeter) noexcept;

// Removes a subducted or ridge-resurfaced fraction across the column's stratigraphic horizons (explicitly carrying
// the actual local carbonate, pore fluid, and dense metallic iron residing in those subducted/recycled horizons!).
[[nodiscard]] BasalRemovalVolatileOutput recycleSubductedColumnStratigraphyFraction(
    ColumnStratigraphyState& state, std::size_t columnIndex, double maficRemovedFraction, double felsicRemovedFraction,
    double volatileRemovedFraction, double surfaceIronRemovedFraction = 0.0) noexcept;

// Removes empty trailing/interior zero-mass units so activeUnitCount stays compact after stripping or delamination.
void compactEmptyStratigraphicHorizons(ColumnStratigraphyState& state, std::size_t columnIndex) noexcept;

} // namespace derivean::simulation::columnStratigraphy
