#pragma once

#include "rheology/fn/Rheology.hpp"
#include "tectonics/fn/LidCooling.hpp"
#include "tectonics/fn/Subduction.hpp"
#include "tectonics/type/MegathrustRupture.hpp"
#include "tectonics/type/SubductionScratch.hpp"
#include "tectonics/type/TectonicsState.hpp"

#include <cstddef>
#include <vector>

namespace derivean::planet {
struct Planet;
} // namespace derivean::planet

namespace derivean::core { class Workers; }

namespace derivean::tectonics {

// Caller-owned scratch buffers for stepTectonics (reused across advanceGeology steps,
// released automatically on exit without retaining thread_local memory).
struct TectonicsScratch {
    rheology::RheologyWorkspacePtr rheology;
    SubductionScratchPtr subduction;
    rheology::LidFlow flow;
    std::vector<ArcSupply> totalArc;
    std::vector<double> flux;
    std::vector<double> edgeClosing;
    std::vector<double> stepEdgeSlip;
};

double slabVolumeAt(const planet::Planet& planet, std::size_t cell);

void projectTectonicFeedbackToMantle(const planet::Planet& planet, double boundaryM,
                                     std::vector<double>& conductance, std::vector<double>& slabCooling,
                                     std::vector<double>* plateVelEast = nullptr,
                                     std::vector<double>* plateVelNorth = nullptr,
                                     std::vector<double>* crustalHeatFlux = nullptr,
                                     core::Workers* workers = nullptr);

void stepTectonics(planet::Planet& planet, double dtYears, LidHeat lidHeat, core::Workers* workers,
                   TectonicsScratch* scratch = nullptr,
                   std::vector<MegathrustRupture>* outRuptures = nullptr);

} // namespace derivean::tectonics
