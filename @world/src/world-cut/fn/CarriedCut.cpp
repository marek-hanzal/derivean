#include "world-cut/fn/CarriedCut.hpp"
#include "world-cut/fn/SpherePolynomial.hpp"

namespace derivean::world {

CarriedCut sphericalCut(const MetricCube& source, double radiusMeters, bool inside) {
    return {localVector({source.centerMeters, source.axes}, source.centerMeters),
            evaluateSphere(source.centerMeters, radiusMeters, {}), inside};
}

CarriedCut positionedCut(CarriedCut local, const MaterialFrame& cubeFrame, Vector3Double probeCenterMeters) {
    const auto offset = subtractVectors(probeCenterMeters, cubeFrame.originMeters);
    const auto center = planetVector(cubeFrame, local.center);
    return {addVectors(center, offset), evaluateSphere(center, 0., offset, local.residual), local.inside};
}

bool acceptsPoint(const CarriedCut& cut, Vector3Double offset) {
    return (evaluateSphere(cut.center, 0., offset, cut.residual) <= 0.) == cut.inside;
}

} // namespace derivean::world
