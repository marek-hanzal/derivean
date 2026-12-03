#pragma once

#include "geometry/type/Vec3.hpp"
#include "rheology/fn/Rheology.hpp"
#include "tectonics/fn/ColumnLoad.hpp"
#include "tectonics/type/MegathrustRupture.hpp"
#include "tectonics/type/SubductionScratch.hpp"
#include "tectonics/type/TectonicsState.hpp"

#include <cstddef>
#include <cstdint>
#include <optional>
#include <span>
#include <vector>

namespace derivean::planet {
struct Planet;
} // namespace derivean::planet

namespace derivean::core { class Workers; }

namespace derivean::tectonics {

SubductionScratchPtr makeSubductionScratch();

// Integrated tangential force (N) on the downgoing column at the start of the step.
geometry::Vec3 slabPullForceAt(const planet::Planet& planet, std::size_t cell, std::span<const uint8_t> openedCells = {});

// Callback supplied to rheology::solveRheology to populate slab pull, overriding trench suction,
// megathrust compliance, and donor stress-guide fields without creating a rheology -> tectonics cycle.
void computeSlabForcing(planet::Planet& planet, const rheology::SlabForcingView& view,
                        rheology::SlabForcingResult& out, core::Workers* workers);

std::vector<ArcSupply> subductCrust(planet::Planet& planet, double dtYears, core::Workers* workers = nullptr,
                                    std::span<const double> compression = {}, std::span<const uint8_t> openedCells = {},
                                    std::span<double> edgeFlux = {}, std::span<const double> localizedClosing = {},
                                    std::vector<double>* edgeSlipAccumM = nullptr,
                                    std::vector<MegathrustRupture>* outRuptures = nullptr);

void subductCrustInto(planet::Planet& planet, double dtYears, std::vector<ArcSupply>& arcSupply,
                      core::Workers* workers = nullptr,
                      std::span<const double> compression = {}, std::span<const uint8_t> openedCells = {},
                      std::span<double> edgeFlux = {}, std::span<const double> localizedClosing = {},
                      std::vector<double>* edgeSlipAccumM = nullptr,
                      SubductionScratch* scratch = nullptr,
                      std::span<const ColumnLoad> cachedColumnLoads = {},
                      bool finalizePaths = true,
                      std::span<const double> precomputedEdgeClosing = {},
                      bool isFirstSubstep = true,
                      bool accumulateArc = false,
                      std::vector<MegathrustRupture>* outRuptures = nullptr);

// Pure detection of a great megathrust rupture (Mw >= 8.3) from accumulated edge slip.
std::optional<MegathrustRupture> detectStepMegathrustRupture(const planet::Planet& planet,
                                                             std::span<const double> edgeSlipM,
                                                             core::Workers* workers = nullptr);

// Records a detected megathrust rupture into planet.events subject to the 24 Myr residence cooldown.
void recordMegathrustRupture(planet::Planet& planet, const MegathrustRupture& rupture);

void recordStepMegathrustQuake(planet::Planet& planet, std::span<const double> edgeSlipM,
                               core::Workers* workers = nullptr,
                               std::vector<MegathrustRupture>* outRuptures = nullptr);

} // namespace derivean::tectonics
