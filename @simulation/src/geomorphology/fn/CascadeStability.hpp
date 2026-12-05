#pragma once

#include "geomorphology/fn/CascadeBuild.hpp"

#include <cstdint>
#include <numbers>

namespace derivean::geomorphology {

// Macro-scale rock-mass shear strength and talus repose properties derived from tile lithology
// (Culmann 1866; Carson & Kirkby 1972; Schmidt & Montgomery 1995; Burbank et al. 1996,
// docs/credits/landscape.md).
struct RockStrengthParams {
    double cohesionPa{};  // Pa effective hillslope rock-mass cohesion c
    double frictionRad{}; // rad internal friction angle phi
    double densityKgM3{}; // kg/m^3 rock mass bulk density rho
    double reposeTan{};   // tan(alpha_rep) loose scree/talus repose gradient (32..38 deg)
};

// Audit metrics returned by standalone mass-conserving Culmann rock-wall failure & scree relaxation.
struct CascadeStabilityAudit {
    double totalSolidBefore{};
    double totalSolidAfter{};
    double relMassError{};
    uint32_t failedRockNodes{};
    uint32_t failedSedimentNodes{};
};

// Maps the 4-channel conserved lithology simplex ([0] felsic/granite, [1] mafic/basalt,
// [2] sedimentary shale/regolith, [3] metamorphic/orogenic) to cohesive rock-mass parameters.
RockStrengthParams rockStrengthForLithology(const CascadeLithology& lith) noexcept;

// Culmann cohesive rock-wall critical height H_c(beta) (Schmidt & Montgomery 1995, Science 270):
//   H_c(beta) = (4 c / (rho g)) * sin(beta) * cos(phi) / (1 - cos(beta - phi))
// At vertical wall beta = pi/2 this reduces identically to 4 c cos(phi) / (rho g (1 - sin(phi))).
double culmannCriticalHeightM(const RockStrengthParams& rock,
                              double slopeRad = std::numbers::pi * 0.5) noexcept;

// Synchronous double-buffered 8-neighbor Culmann rock-wall failure and 32..38 deg scree/talus
// repose relaxation. Conserves total area-weighted solid volume (bedrock + sediment) to < 1e-14
// with bit-exact 1-vs-N thread determinism and strict zero flux across boundaryMask == 0 seams.
CascadeStabilityAudit applyCulmannStabilityAndScree(CascadeTile& tile,
                                                    const CascadeBuildScratch& scratch,
                                                    uint32_t iterations = 16u,
                                                    double rockToScreeFraction = 1.0,
                                                    core::Workers* workers = nullptr);

namespace detail {

void runCascadeStabilityPass(CascadeTile& tile, const CascadeBuildScratch& scratch,
                             const CascadeBuildOptions& options, core::Workers* workers);

} // namespace detail
} // namespace derivean::geomorphology
