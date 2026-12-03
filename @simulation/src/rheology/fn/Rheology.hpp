#pragma once

#include "geometry/type/Vec3.hpp"
#include "tectonics/fn/ColumnLoad.hpp"
#include "tectonics/fn/LidCooling.hpp"

#include <cstdint>
#include <memory>
#include <span>
#include <vector>

namespace derivean::planet {
struct Planet;
} // namespace derivean::planet

namespace derivean::core { class Workers; }

namespace derivean::rheology {

struct RheologyWorkspace;

struct RheologyWorkspaceDeleter {
    void operator()(RheologyWorkspace* ws) const noexcept;
};
using RheologyWorkspacePtr = std::unique_ptr<RheologyWorkspace, RheologyWorkspaceDeleter>;

struct LidFlow {
    std::vector<double> flux;                      // m²/yr, positive from IcoEdge::left to IcoEdge::right
    std::vector<double> compression;               // N/m of available normal compression at a closed contact
    std::vector<double> localizedClosing;          // m/yr of excess plastic shortening localized on each edge
    std::vector<double> localizedOpening;          // m/yr of excess plastic extension on continental planets
    std::vector<uint8_t> openedCells;              // throughgoing mechanical attachments break during an open phase
    std::vector<tectonics::ColumnLoad> columnLoads; // cached per-cell column loads for substep 0 subduction
};

struct SlabForcingView {
    std::span<const double> cachedLid;
    std::span<const geometry::Vec3> basalTarget;
    std::span<const double> localMantleK;
    std::span<const tectonics::ColumnLoad> columnLoads;
    std::span<const uint8_t> openedCells;
};

struct SlabForcingResult {
    std::vector<geometry::Vec3>& slabPull;
    std::vector<double>& passiveDragScale;
    std::vector<double>& triCompliance;
    std::vector<double>& donorStressGuide;
};

using SlabForcingFn = void (*)(planet::Planet& planet, const SlabForcingView& view,
                               SlabForcingResult& out, core::Workers* workers);

// Allocates a reusable rheology + GMG-PCG workspace bound to the caller's lifetime (zero thread_local RAM).
RheologyWorkspacePtr makeRheologyWorkspace();

// Diagnostic motion, transport and contact compression from the same force balance.
void solveRheology(planet::Planet& planet, double dtYears, tectonics::LidHeat lidHeat, core::Workers* workers,
                   LidFlow& flow, RheologyWorkspace* ws = nullptr, SlabForcingFn slabForcing = nullptr);
LidFlow solveRheology(planet::Planet& planet, double dtYears, tectonics::LidHeat lidHeat, core::Workers* workers,
                      SlabForcingFn slabForcing = nullptr);

} // namespace derivean::rheology
