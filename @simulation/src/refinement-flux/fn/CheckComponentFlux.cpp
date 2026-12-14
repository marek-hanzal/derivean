#include "refinement-flux/fn/CheckComponentFlux.hpp"
#include "material-geometry/fn/ScaledInteger.hpp"
#include "matter-field/fn/ExactMaterialField.hpp"
#include "matter-field/schema/ExactMaterialFieldGeometry.hpp"
#include "matter-section/fn/ExactPlaneGeometry.hpp"
#include "refinement-flux/schema/AffineFluxChange.hpp"
#include "refinement-flux/schema/RefinementFluxBasis.hpp"
#include "world-vector/schema/Vector3Double.hpp"
#include <expected>
#include <string>

namespace derivean::simulation::transfer::detail {
std::expected<void, std::string> checkComponentFlux(const AffineFluxChange& contribution,
                                                    const RefinementFluxBasis& basis, double mass,
                                                    world::Vector3Double gradient) {
    const auto initialGradient = world::exactMaterialFieldPosition(gradient);
    const world::ExactMaterialFieldNumber finalMean =
        (world::rationalCoordinate(mass) + contribution.amount) / basis.geometry.volumeCubicMeters;
    // The start is valid and the rates on this slice are constant. The exact final
    // corner densities enclose the entire affine field in space and time.
    for (const auto& corner : basis.cornerOffsets) {
        if (finalMean + world::faceDotProduct(initialGradient, corner) +
                world::faceDotProduct(contribution.gradient, corner) <
            0) {
            return std::unexpected("refinement flux overdraws a component between synchronization boundaries");
        }
    }
    return {};
}
} // namespace derivean::simulation::transfer::detail
