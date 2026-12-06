#pragma once

#include "geometry/type/Vec3.hpp"
#include "glaciology/fn/ShallowIceLake.hpp"

#include <cstdint>
#include <span>
#include <vector>

namespace derivean::core { class Workers; }
namespace derivean::grid { struct IcoGrid; }

namespace derivean::glaciology {

struct ShallowIceScratch {
    std::vector<double> edgeRateM3Yr;
    std::vector<double> edgeConductanceM2Yr;
    std::vector<double> edgeCalvingM2Yr;
    std::vector<double> edgeVolM3;
    std::vector<double> cellRateYr;
    std::vector<double> cellScale;
    std::vector<double> calvedByCell;
    // Implicit Backward-Euler + Picard midpoint solver scratch (zero per-step allocations):
    std::vector<double> hPrev;
    std::vector<double> hMid;
    std::vector<double> hTrial;
    std::vector<double> hWork;
    std::vector<float> fluxWork;
    std::vector<geometry::Vec3> flowWork;
    std::vector<double> calvedWork;
    std::vector<double> wsPrev;
    std::vector<double> wsMid;
    std::vector<double> wsTrial;
    std::vector<double> wsWork;
    std::vector<double> lakeCapM2;
    FreshwaterLakeScratch lake;
    std::vector<double> rhs;
    std::vector<double> sol;
    std::vector<double> res;
    std::vector<double> z;
    std::vector<double> p;
    std::vector<double> ap;
    std::vector<double> invDiag;
    std::vector<double> partial;
};

struct ShallowIceStepResult {
    double calvedIceVolM3{};     // m^3 of glacier ice calved across dry-to-wet margins into ocean cells
    int substepsUsed{};          // number of adaptive implicit substeps executed
    int totalCgIterations{};     // cumulative Jacobi-PCG iterations across substeps
    bool converged{true};        // true iff every predictor & corrector implicit PCG solve converged
    double maxRelativeResidual{}; // worst PCG relative residual across substeps
};

// Advances grounded ice thickness `hIceM` by one unconditionally stable, conservative,
// semi-implicit Backward-Euler + midpoint Picard finite-volume Shallow Ice Approximation (SIA)
// step across the Voronoi dual mesh (Glen 1955; Weertman 1957; Bueler et al. 2005;
// Cuffey & Paterson 2010 §8.10). Strictly bit-exact independent of worker thread count.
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
                                        std::span<const double> basalWarmFactor = {},
                                        std::span<geometry::Vec3> flowFluxVecM2 = {},
                                        int maxCgIters = 192,
                                        std::span<double> waterSurfaceM = {},
                                        std::span<double> calvedIceByCellM3 = {},
                                        std::span<const uint8_t> wetKind = {});

} // namespace derivean::glaciology
