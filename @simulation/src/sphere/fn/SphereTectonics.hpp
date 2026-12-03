#pragma once

#include "sphere/fn/SphereCrust.hpp"
#include "sphere/fn/SphereLid.hpp"
#include "sphere/fn/SphereRheology.hpp"
#include "sphere/type/SphereTectonics.hpp"

#include <cstddef>
#include <vector>

namespace derivean::core { class Workers; }

namespace derivean::sim {

struct SpherePlanet;

// Caller-owned scratch buffers for stepSphereTectonics (reused across advanceGeology steps,
// released automatically on exit without retaining thread_local memory).
struct SphereTectonicsScratch {
    SphereRheologyWorkspacePtr rheology;
    SphereSubductionScratchPtr subduction;
    LidFlow flow;
    std::vector<ArcSupply> totalArc;
    std::vector<double> flux;
    std::vector<double> edgeClosing;
    std::vector<double> stepEdgeSlip;
};

double slabVolumeAt(const SpherePlanet& planet, std::size_t cell);
void projectTectonicFeedbackToMantle(const SpherePlanet& planet, double boundaryM,
                                    std::vector<double>& conductance, std::vector<double>& slabCooling,
                                    std::vector<double>* plateVelEast = nullptr,
                                    std::vector<double>* plateVelNorth = nullptr,
                                    std::vector<double>* crustalHeatFlux = nullptr,
                                    core::Workers* workers = nullptr);
void stepSphereTectonics(SpherePlanet& planet, double dtYears, LidHeat lidHeat, core::Workers* workers,
                         SphereTectonicsScratch* scratch = nullptr);

} // namespace derivean::sim
