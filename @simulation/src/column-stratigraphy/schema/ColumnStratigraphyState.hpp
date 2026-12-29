#pragma once

#include "column-stratigraphy/schema/ColumnStratigraphyEvaporiteAndSoluteTotals.hpp"
#include "column-stratigraphy/schema/ExposedSurfaceHorizonSummary.hpp"
#include "column-stratigraphy/schema/StratigraphicHorizonLayer.hpp"

#include <cstdint>
#include <vector>

namespace derivean::simulation::columnStratigraphy {

// Integral authoritative Structure-of-Arrays owner of solid crustal horizons and conserved crustal pore fluid across
// all Voronoi columns. Layers grow dynamically from 1 up to maximumStratigraphicUnitsPerColumn (16) as columns
// accumulate distinct strata, keeping L6 resident memory compact (~5-15 MB in typical runs).
struct ColumnStratigraphyState {
    std::uint32_t columnCount = 0U;
    std::vector<std::uint8_t> activeUnitCount;
    // Nonzero when the column experienced surface erosion since its last depositional event, marking the next
    // depositional horizon with basalUnconformitySharpness = 1.0.
    std::vector<std::uint8_t> erosionHiatusPending;
    std::vector<StratigraphicHorizonLayer> layers;
    ExposedSurfaceHorizonSummary exposedSurface{};
    ColumnStratigraphyEvaporiteAndSoluteTotals evaporiteAndSoluteTotals{};
    // Transient flag set only inside multi-substep advection/differentiation loops to defer exposed-surface mask
    // recomputation until one final pass after the loop completes; always false at committed boundaries.
    bool deferExposedSurfaceRefresh = false;
};

} // namespace derivean::simulation::columnStratigraphy
