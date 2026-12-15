#pragma once
#include "hydrostatic-spatial/FieldChecks.hpp"
#include "hydrostatic-spatial/ForceChecks.hpp"
#include "hydrostatic-spatial/MaterialChecks.hpp"

namespace derivean::simulation::test::hydrostaticSpatial {
struct SpatialMeasurements {
    hydrostatic::BalanceDiagnostics balance;
    FieldDifferences differences;
    double worstColumn;
    world::Vector3Double firstColumnWeightNewtons;
    double gravitationalEnergyJoules;
};

inline SpatialMeasurements checkSpatial(int& failures, const SpatialCase& body, const hydrostatic::RadialInput& input,
                                        unsigned refinement) {
    const auto projection = hydrostatic::binding::verifyProjection(*body.matter->fields, body.recovered,
                                                                   body.layerByPoint, input, body.radial);
    if (!projection) {
        throw std::runtime_error(body.name + " " + projection.error());
    }
    const auto faces = 20U << (2 * refinement);
    checkTotals(failures, body, input);
    checkLayers(failures, body, faces);
    const double limit = hydrostatic::coarseForceResidualLimit(refinement);
    const auto balance = assess(body, limit);
    const auto [column, weight] = checkForces(failures, body, balance, faces, limit);
    const auto differences = checkField(failures, body, faces, balance.mechanics.field);
    requireSimulationNear(failures, (body.name + " stored shape vs sphere").c_str(),
                          differences.shapeMetersPerSecondSquared, 0, refinement == 0 ? 0.25 : 0.08, "m/s^2");
    return {balance.diagnostics, differences, column, weight, balance.mechanics.potentialEnergyJoules};
}
} // namespace derivean::simulation::test::hydrostaticSpatial
