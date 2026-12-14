#include "hydrostatic-spatial/FieldChecks.hpp"
#include "hydrostatic-spatial/MaterialChecks.hpp"

namespace derivean::simulation::test {
int runHydrostaticSpatialTests() {
    using namespace hydrostaticSpatial;
    int failures = 0;
    for (auto profile : {Profile::solidIron, Profile::liquidIron, Profile::layered}) {
        const auto input = controlInput(profile, 4);
        const auto body = assemble(input, 0);
        checkTotals(failures, body, input);
        checkLayers(failures, body, 20);
        const auto field = checked(gravity::assembleGravityField(body.matter->fields), body.name);
        const auto differences = checkField(failures, body, 20, field);
        requireSimulationNear(failures, (body.name + " stored shape vs sphere").c_str(),
                              differences.shapeMetersPerSecondSquared, 0, 0.12, "m/s^2");
    }
    return failures;
}
} // namespace derivean::simulation::test
