#include "hydrostatic-spatial/SpatialChecks.hpp"

namespace derivean::simulation::test {
int runHydrostaticSpatialTests() {
    using namespace hydrostaticSpatial;
    int failures = 0;
    for (auto profile : {Profile::solidIron, Profile::liquidIron, Profile::layered}) {
        const auto input = hydrostaticReference::thermalInput(profile, 4);
        const auto body = assemble(input, 0);
        const auto measured = checkSpatial(failures, body, input, 0);
        if (currentTest.verbose) {
            std::printf("%s | maximum relative force residual %.9g, direction %.9g rad, column %.9g\n",
                        body.name.c_str(), measured.balance.maximumRelativeForceResidual,
                        measured.balance.maximumDirectionErrorRadians, measured.worstColumn);
        }
        if (profile == Profile::solidIron) {
            rejectLocalHeating(failures, body, input);
        }
    }
    return failures;
}
} // namespace derivean::simulation::test
