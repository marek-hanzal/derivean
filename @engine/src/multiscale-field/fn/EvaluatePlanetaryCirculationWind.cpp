#include "multiscale-field/fn/EvaluatePlanetaryCirculationWind.hpp"

#include "fast-mathematics/fn/FastExponential.hpp"
#include "multiscale-field/constant/MultiscaleFieldConstants.hpp"
#include "multiscale-field/fn/InternalMultiscaleFieldMath.hpp"
#include "vector/fn/SphericalGeometry.hpp"
#include "vector/fn/Vector3DoubleOperations.hpp"

#include <algorithm>
#include <array>
#include <cmath>

namespace derivean::engine::multiscaleField {

// Planetary three-cell (Hadley / Ferrel / Polar) Coriolis wind bands with divergence-free Rossby wave deflection
// (Holton & Hakim 2013 Ch. 8 & 10; Vallis 2017 Ch. 14; docs/credits.md). Uses the global +Y spin axis matching
// core::computeLocalEastNorthTangents and evaluates smooth cos(latitude)-scaled tangent vectors directly so there is
// zero coordinate singularity or NaN across the poles.
PlanetaryCirculationWindSample evaluatePlanetaryCirculationWind(const core::Vector3Double& unitSphereDirection,
                                                                std::uint64_t planetSeed,
                                                                double planetaryRotationSign) noexcept {
    const core::Vector3Double unitNormal =
        detail::resolveSurfaceUnitNormal(unitSphereDirection, core::Vector3Double{0.0, 1.0, 0.0});
    const double rotationSign = (std::isfinite(planetaryRotationSign) && planetaryRotationSign < 0.0) ? -1.0 : 1.0;

    const double sineLatitude = std::clamp(unitNormal.coordinateY, -1.0, 1.0);
    const double sineLatitudeSquared = sineLatitude * sineLatitude;
    const double horizontalSquared =
        unitNormal.coordinateX * unitNormal.coordinateX + unitNormal.coordinateZ * unitNormal.coordinateZ;
    const double cosineLatitude = std::sqrt(std::max(0.0, horizontalSquared));

    // Exact even C-infinity three-cell sign polynomial: -(1/4 - sin^2(phi))(3/4 - sin^2(phi)) = -(cos(4 phi) + 1/2)/8.
    // Negative in Hadley (|phi| < 30 deg) and Polar (|phi| > 60 deg), positive in Ferrel (30 deg < |phi| < 60 deg).
    const double cellSignPolynomial = -(0.25 - sineLatitudeSquared) * (0.75 - sineLatitudeSquared);

    const double midlatitudeOffset = sineLatitudeSquared - regionalWindMidlatitudePeakSineSquared;
    const double polarOffset = sineLatitudeSquared - regionalWindPolarPeakSineSquared;
    const std::array<double, 4U> latitudeExponents{
        -sineLatitudeSquared / regionalWindEquatorialDampingVariance,
        -(midlatitudeOffset * midlatitudeOffset) / regionalWindMidlatitudeBandVariance,
        -(polarOffset * polarOffset) / regionalWindPolarBandVariance,
        -sineLatitudeSquared / regionalWindHadleyMeridionalVariance,
    };
    std::array<double, 4U> latitudeEnvelopes{};
    fastMathematics::evaluateFastExponentialBatch(latitudeExponents.data(), latitudeEnvelopes.data(),
                                                  latitudeExponents.size());
    const double equatorialDamping = 1.0 - regionalWindEquatorialDampingFraction * latitudeEnvelopes[0U];
    const double midlatitudeEnvelope = latitudeEnvelopes[1U];
    const double polarEnvelope = latitudeEnvelopes[2U];

    const double zonalBandScaleMetersPerSecond = regionalWindZonalBaseSpeedMetersPerSecond * equatorialDamping +
                                                 regionalWindMidlatitudeBoostMetersPerSecond * midlatitudeEnvelope +
                                                 regionalWindPolarBoostMetersPerSecond * polarEnvelope;
    const double meridionalCoupling =
        regionalWindMeridionalBaseCoupling + regionalWindHadleyMeridionalBoost * latitudeEnvelopes[3U];

    // Singularity-free tangent basis vectors carrying exact cos(latitude) attenuation toward the poles:
    // smoothEastTangent = (+Y) x unitNormal = cos(latitude) * eastUnit
    // smoothNorthTangent = unitNormal x smoothEastTangent = cos(latitude) * northUnit
    const core::Vector3Double smoothEastTangent{unitNormal.coordinateZ, 0.0, -unitNormal.coordinateX};
    const core::Vector3Double smoothNorthTangent{
        -unitNormal.coordinateX * unitNormal.coordinateY,
        horizontalSquared,
        -unitNormal.coordinateZ * unitNormal.coordinateY,
    };

    const double zonalCoefficient = rotationSign * zonalBandScaleMetersPerSecond * cellSignPolynomial;
    const double meridionalCoefficient =
        zonalBandScaleMetersPerSecond * meridionalCoupling * sineLatitude * cellSignPolynomial;
    const core::Vector3Double threeCellVelocity =
        core::addVectors(core::scaleVector(smoothEastTangent, zonalCoefficient),
                         core::scaleVector(smoothNorthTangent, meridionalCoefficient));

    // Bounded divergence-free planetary-scale Rossby streamfunction wave deflection (C^3 smooth across poles).
    const detail::RotatedPotentialSample rossbyPotential = detail::evaluateRotatedNonicPotential(
        unitNormal, unitNormal, regionalWindRossbyWavelengthUnitSphere, planetSeed, regionalWindRossbySalt);
    const core::Vector3Double dimensionlessGradient =
        core::scaleVector(rossbyPotential.worldTangentGradient, regionalWindRossbyWavelengthUnitSphere);
    const core::Vector3Double rossbyCurl = core::computeCrossProduct(unitNormal, dimensionlessGradient);
    const double curlLengthSquared = core::computeVectorLengthSquared(rossbyCurl);
    const double rossbyVelocityScale =
        regionalWindRossbyAmplitudeMetersPerSecond *
        (regionalWindRossbyPolarFloorFraction + (1.0 - regionalWindRossbyPolarFloorFraction) * cosineLatitude) /
        std::sqrt(1.0 + curlLengthSquared);
    const core::Vector3Double rossbyVelocity = core::scaleVector(rossbyCurl, rossbyVelocityScale);

    const core::Vector3Double rawTotalVelocity = core::addVectors(threeCellVelocity, rossbyVelocity);
    const core::Vector3Double totalTangentVelocity = core::subtractVectors(
        rawTotalVelocity, core::scaleVector(unitNormal, core::computeDotProduct(rawTotalVelocity, unitNormal)));
    const double windSpeedMetersPerSecond = core::computeVectorLength(totalTangentVelocity);

    core::Vector3Double eastTangent{};
    core::Vector3Double northTangent{};
    core::computeLocalEastNorthTangents(unitNormal, eastTangent, northTangent);

    core::Vector3Double prevailingWindTangent = eastTangent;
    double sanitizedSpeedMetersPerSecond = 0.0;
    if (std::isfinite(windSpeedMetersPerSecond) && windSpeedMetersPerSecond > 1.0e-9) {
        prevailingWindTangent = core::scaleVector(totalTangentVelocity, 1.0 / windSpeedMetersPerSecond);
        sanitizedSpeedMetersPerSecond = windSpeedMetersPerSecond;
    }

    return PlanetaryCirculationWindSample{
        .prevailingWindTangent = prevailingWindTangent,
        .prevailingWindEastComponent = core::computeDotProduct(prevailingWindTangent, eastTangent),
        .prevailingWindNorthComponent = core::computeDotProduct(prevailingWindTangent, northTangent),
        .prevailingWindSpeedMetersPerSecond = sanitizedSpeedMetersPerSecond,
    };
}

} // namespace derivean::engine::multiscaleField
