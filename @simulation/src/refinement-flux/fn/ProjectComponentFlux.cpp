#include "refinement-flux/fn/ProjectComponentFlux.hpp"
#include "material-geometry/fn/ScaledInteger.hpp"
#include "matter-field/fn/ExactMaterialField.hpp"
#include "matter-field/schema/ExactMaterialFieldGeometry.hpp"
#include "matter-section/fn/ExactPlaneGeometry.hpp"
#include "refinement-flux/fn/ProjectContactFlux.hpp"
#include "refinement-flux/schema/ComponentFluxChange.hpp"
#include "refinement-flux/schema/ContactFluxProjection.hpp"
#include "refinement-flux/schema/RefinementFluxBasis.hpp"
#include "sample-time/schema/ExactSeconds.hpp"
#include "world-vector/schema/Vector3Double.hpp"
#include <array>
#include <cstddef>
#include <expected>
#include <string>

namespace derivean::simulation::transfer::detail {
void addComponentFlux(ComponentFluxChange& change, const RefinementFluxBasis& basis,
                      const ContactFluxProjection& projection, const world::ExactMaterialFieldNumber& rate,
                      const time::ExactSeconds& begin, const time::ExactSeconds& end) {
    addAffineFlux(change.affine, rate * world::ExactMaterialFieldNumber{end - begin}, projection);
    auto& arrival = change.cornerRateChanges[begin];
    auto& departure = change.cornerRateChanges[end];
    for (std::size_t corner = 0; corner < basis.cornerOffsets.size(); ++corner) {
        const world::ExactMaterialFieldNumber densityRate =
            rate * (1 / basis.geometry.volumeCubicMeters +
                    world::faceDotProduct(projection.densityGradient, basis.cornerOffsets[corner]));
        arrival[corner] += densityRate;
        departure[corner] -= densityRate;
    }
}

std::expected<void, std::string> checkComponentFlux(const ComponentFluxChange& change, const RefinementFluxBasis& basis,
                                                    double mass, world::Vector3Double gradient) {
    const auto exactGradient = world::exactMaterialFieldPosition(gradient);
    const world::ExactMaterialFieldNumber mean = world::rationalCoordinate(mass) / basis.geometry.volumeCubicMeters;
    std::array<world::ExactMaterialFieldNumber, 4> densities;
    std::array<world::ExactMaterialFieldNumber, 4> rates{};
    for (std::size_t corner = 0; corner < densities.size(); ++corner) {
        densities[corner] = mean + world::faceDotProduct(exactGradient, basis.cornerOffsets[corner]);
    }
    auto previous = change.cornerRateChanges.begin()->first;
    for (const auto& [instant, rateChanges] : change.cornerRateChanges) {
        const world::ExactMaterialFieldNumber duration{instant - previous};
        for (std::size_t corner = 0; corner < densities.size(); ++corner) {
            densities[corner] += rates[corner] * duration;
            if (densities[corner] < 0) {
                return std::unexpected("refinement flux overdraws a component between synchronization boundaries");
            }
            rates[corner] += rateChanges[corner];
        }
        previous = instant;
    }
    return {};
}
} // namespace derivean::simulation::transfer::detail
