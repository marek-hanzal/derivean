#pragma once

#include "rheology/fn/Rheology.hpp"
#include "tectonics/fn/LidCooling.hpp"
#include "tectonics/fn/Subduction.hpp"
#include "tectonics/type/MegathrustRupture.hpp"
#include "tectonics/type/SubductionScratch.hpp"
#include "tectonics/type/TectonicsContext.hpp"
#include "tectonics/type/TectonicsState.hpp"

#include <cstddef>
#include <cstdint>
#include <vector>

namespace derivean::core { class Workers; }

namespace derivean::tectonics {

struct PlateFlow {
    rheology::LidFlow flow;
    std::vector<uint8_t> openedCells;
    std::vector<ColumnLoad> columnLoads;
};

// Caller-owned scratch buffers for stepTectonics (reused across advanceGeology steps,
// released automatically on exit without retaining thread_local memory).
struct TectonicsScratch {
    rheology::RheologyWorkspacePtr rheology;
    SubductionScratchPtr subduction;
    PlateFlow plate;
    std::vector<rheology::ColumnMechanics> mechanics;
    std::vector<double> cachedLid;
    std::vector<geometry::Vec3> basalTarget;
    std::vector<double> localMantleK;
    std::vector<geometry::Vec3> slabPull;
    std::vector<double> passiveDragScale;
    std::vector<double> triCompliance;
    std::vector<double> donorStressGuide;
    std::vector<ArcSupply> totalArc;
    std::vector<double> flux;
    std::vector<double> edgeClosing;
    std::vector<double> stepEdgeSlip;
    std::vector<geometry::Vec3> fabricAxis;
    std::vector<float> fabricAnisotropy;
};

double slabVolumeAt(const TectonicsState& tectonics, std::size_t cell);

void projectTectonicFeedbackToMantle(const MantleFeedbackInput& input, double boundaryM,
                                     std::vector<double>& conductance, std::vector<double>& slabCooling,
                                     std::vector<double>* plateVelEast = nullptr,
                                     std::vector<double>* plateVelNorth = nullptr,
                                     std::vector<double>* crustalHeatFlux = nullptr,
                                     core::Workers* workers = nullptr);

// Prepares lid thermal step, column mechanics, and slab forcing, then solves plate rheology.
void solvePlateRheology(const TectonicsContext& ctx, double dtYears, LidHeat lidHeat,
                        core::Workers* workers, TectonicsScratch& scratch);
PlateFlow solvePlateRheology(const TectonicsContext& ctx, double dtYears, LidHeat lidHeat = {},
                             core::Workers* workers = nullptr);

struct TectonicsStepStatus {
    bool ok{true};
    bool rheologyConverged{true};
    bool cflExhausted{false};
    bool nonFinite{false};
    double rheologyForceError{};
    double maxOutflowCfl{};
    int crustSubsteps{};
};

TectonicsStepStatus stepTectonics(const TectonicsContext& ctx, double dtYears, LidHeat lidHeat, core::Workers* workers,
                                  TectonicsScratch* scratch = nullptr,
                                  std::vector<MegathrustRupture>* outRuptures = nullptr);

} // namespace derivean::tectonics
