#pragma once

#include "geometry/type/Vec3.hpp"
#include "tectonics/fn/ColumnLoad.hpp"
#include "tectonics/type/MegathrustRupture.hpp"
#include "tectonics/type/SubductionScratch.hpp"
#include "tectonics/type/TectonicsContext.hpp"
#include "tectonics/type/TectonicsState.hpp"

#include <cstddef>
#include <cstdint>
#include <optional>
#include <span>
#include <vector>

namespace derivean::core { class Workers; }

namespace derivean::tectonics {

struct SlabForcingView {
    std::span<const double> cachedLid;
    std::span<const geometry::Vec3> basalTarget;
    std::span<const double> localMantleK;
    std::span<const ColumnLoad> columnLoads;
    std::span<const uint8_t> openedCells;
};

struct SlabForcingResult {
    std::vector<geometry::Vec3>& slabPull;
    std::vector<double>& passiveDragScale;
    std::vector<double>& triCompliance;
    std::vector<double>& donorStressGuide;
};

SubductionScratchPtr makeSubductionScratch();

// Elsasser (1969); Bott (1993): intact Byerlee-Anderson tensile stress-guide capacity (N/m)
// of a subducting or overriding lithosphere of thickness `lidM`.
double plateTensileGuideNPerM(double lidM);

// Integrated tangential force (N) on the downgoing column at the start of the step.
geometry::Vec3 slabPullForceAt(const grid::IcoGrid& grid, const rheology::LidState& lid,
                               const TectonicsState& tectonics, double lithosphereM,
                               std::size_t cell, std::span<const uint8_t> openedCells = {});

// Populates slab pull, overriding trench suction, megathrust compliance, and donor stress-guide fields.
void computeSlabForcing(const SlabForcingContext& ctx, const SlabForcingView& view,
                        SlabForcingResult& out, core::Workers* workers);

std::vector<ArcSupply> subductCrust(const SubductionContext& ctx, double dtYears, core::Workers* workers = nullptr,
                                    std::span<const double> compression = {}, std::span<const uint8_t> openedCells = {},
                                    std::span<double> edgeFlux = {}, std::span<const double> localizedClosing = {},
                                    std::vector<double>* edgeSlipAccumM = nullptr,
                                    std::vector<MegathrustRupture>* outRuptures = nullptr);

void subductCrustInto(const SubductionContext& ctx, double dtYears, std::vector<ArcSupply>& arcSupply,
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
std::optional<MegathrustRupture> detectStepMegathrustRupture(const grid::IcoGrid* grid,
                                                             const rheology::LidState& lid,
                                                             double lithosphereM,
                                                             double ageYears,
                                                             bool magmaOceanClosed,
                                                             std::span<const double> edgeSlipM,
                                                             core::Workers* workers = nullptr);

void recordStepMegathrustQuake(const grid::IcoGrid* grid, const rheology::LidState& lid,
                               double lithosphereM, double ageYears, bool magmaOceanClosed,
                               std::span<const double> edgeSlipM,
                               core::Workers* workers = nullptr,
                               std::vector<MegathrustRupture>* outRuptures = nullptr);

} // namespace derivean::tectonics
