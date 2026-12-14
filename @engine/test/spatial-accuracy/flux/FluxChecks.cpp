#include "FluxChecks.hpp"

#include "FluxGraphChecks.hpp"
#include "FluxKineticChecks.hpp"
#include "FluxSettlementChecks.hpp"
#include <cstdio>
#include <exception>

namespace derivean::engine::test::spatialAccuracy {
bool checkRefinementFlux() try {
    flux::checkFluxSettlements();
    flux::checkVariableDensityFluxEnergy();
    flux::checkFluxGraph();
    std::puts("S09e flux | 2, 4 and 2 m^2, 2/3/4 substeps over 4 s, forward and reverse, exact small lever, "
              "variable-density kinetic energy, no gap transfer, atomic reject/retry");
    return true;
} catch (const std::exception& failure) {
    std::fprintf(stderr, "S09e flux failed | %s\n", failure.what());
    return false;
}
} // namespace derivean::engine::test::spatialAccuracy
