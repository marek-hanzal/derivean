#include "impact/fn/MergerEnergy.hpp"

#include "formation/constant/DuniteIsentropes.hpp"
#include "formation/fn/FittedBody.hpp"
#include "formation/fn/PrecursorMantle.hpp"
#include "impact/constant/MergerFits.hpp"
#include "magma/fn/ReferenceSilicate.hpp"
#include "math/fn/Vector3DoubleOperations.hpp"

#include <cmath>
#include <limits>
#include <numbers>
#include <numeric>

namespace derivean::simulation::impact {
namespace {

template <std::size_t count>
double legendreSeries(const std::array<double, count>& coefficients, double cosine) noexcept {
    // NIST DLMF 18.9.1. In particular P6(1) = 1.
    double previous = 1.0;
    double current = cosine;
    double result = coefficients[0] + current * coefficients[1];
    for (std::size_t index = 2; index < count; ++index) {
        const double degree = static_cast<double>(index);
        const double next = ((2.0 * degree - 1.0) * cosine * current - (degree - 1.0) * previous) / degree;
        result += coefficients[index] * next;
        previous = current;
        current = next;
    }
    return result;
}

// The two isentropes decompress to approximately 300 and 2000 K
// (Nakajima et al. §3.4). Project each onto the same potential enthalpy scale.
double inheritedEnthalpy(double entropy) noexcept {
    return magma::referenceEnthalpyJoulesPerKilogram(
        entropy == formation::coldMantleEntropyJoulesPerKilogramKelvin ? 300.0 : 2000.0);
}

} // namespace

std::optional<ImpactBudget> mergerEnergy(const formation::PreImpactState& contact) noexcept {
    const auto& target = contact.target;
    const auto& impactor = contact.impactor;
    const double mass = target.massKilograms + impactor.massKilograms;
    const double fraction = impactor.massKilograms / mass;
    constexpr double roundoff = 32.0 * std::numeric_limits<double>::epsilon();
    const double angle = contact.angleRadians;
    if (!(fraction >= 0.03 - roundoff && fraction <= 0.05 + roundoff && angle >= std::numbers::pi / 6 - roundoff &&
          angle <= std::numbers::pi / 3 + roundoff &&
          std::abs(math::computeVectorLengthSquared(contact.contactNormal) - 1.0) <= roundoff &&
          contact.kineticEnergyJoules > 0.0 &&
          std::abs(contact.kineticEnergyJoules + contact.mutualPotentialEnergyJoules) <=
              roundoff * contact.kineticEnergyJoules)) {
        return {};
    }
    // Equations 2–6. The contact mechanical energy already includes infall.
    const double radius = formation::fittedRadiusMeters(mass);
    const double released = contact.mechanicalEnergyJoules - formation::bindingEnergyJoules(mass, radius);
    const double cosine = std::cos(angle);
    const double internal = released * legendreSeries(internalEnergyConversion, cosine);
    const double mantle = internal * legendreSeries(mantlePartition, cosine);

    // Reassemble each inherited isentrope at the merged mass. The difference
    // from the original two compressed mantles estimates reversible work.
    const auto silicateMass = [](const formation::PrecursorBody& body) {
        return std::accumulate(body.silicateElements.begin(), body.silicateElements.end(), 0.0);
    };
    const double silicates = silicateMass(target) + silicateMass(impactor);
    const double share = silicateMass(impactor) / silicates;
    const double targetEntropy = target.mantleEntropyJoulesPerKilogramKelvin;
    const double impactorEntropy = impactor.mantleEntropyJoulesPerKilogramKelvin;
    const auto primary = formation::integratePrecursorMantle(mass, silicates, radius, targetEntropy);
    const auto secondary = targetEntropy == impactorEntropy
                               ? primary
                               : formation::integratePrecursorMantle(mass, silicates, radius, impactorEntropy);
    if (!primary || !secondary) {
        return {};
    }
    const double compression = std::lerp(primary->internalEnergyJoules, secondary->internalEnergyJoules, share) -
                               (target.mantle.internalEnergyJoules + impactor.mantle.internalEnergyJoules);
    const double inherited = std::lerp(inheritedEnthalpy(targetEntropy), inheritedEnthalpy(impactorEntropy), share);
    if (!(std::isfinite(released) && released >= internal && internal >= mantle && mantle > compression &&
          compression >= 0.0 && share > 0.0 && share < 1.0)) {
        return {};
    }
    return ImpactBudget{released, mantle, internal - mantle, released - internal, compression, mantle - compression,
                        inherited};
}

} // namespace derivean::simulation::impact
