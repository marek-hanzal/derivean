#pragma once

#include <cstdint>
#include <span>
#include <vector>

namespace derivean::core { class Workers; }
namespace derivean::grid { struct IcoGrid; }

namespace derivean::glaciology {

struct ShallowIceScratch {
    std::vector<double> edgeRateM3Yr;
    std::vector<double> edgeConductanceM2Yr;
    std::vector<double> edgeVolM3;
    std::vector<double> cellRateYr;
    std::vector<double> cellScale;
    std::vector<double> calvedByCell;
};

struct ShallowIceStepResult {
    double calvedIceVolM3{}; // m^3 of glacier ice calved across dry-to-wet margins into ocean cells
};

// Advances grounded ice thickness `hIceM` by one conservative finite-volume Shallow Ice Approximation
// (SIA) step across the Voronoi dual mesh (Glen 1955; Cuffey & Paterson 2010 §8.10; Weertman 1957).
// Strictly bit-exact independent of worker thread count.
ShallowIceStepResult stepShallowIceFlow(const grid::IcoGrid& grid,
                                        std::span<const float> bedElevationM,
                                        std::span<const uint8_t> submergedMask,
                                        double seaLevelM,
                                        std::span<const double> iceSurfTempK,
                                        std::span<const double> geothermalWm2,
                                        std::span<double> hIceM,
                                        std::span<float> fluxIntegralM2,
                                        double dtYears,
                                        ShallowIceScratch& scratch,
                                        core::Workers* workers = nullptr,
                                        std::span<const double> basalWarmFactor = {});

} // namespace derivean::glaciology
