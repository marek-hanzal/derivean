#pragma once
#include "calculation-graph/schema/CalculationDecision.hpp"
#include "calculation-graph/schema/ChangeLocation.hpp"
#include "calculation-graph/schema/Measurement.hpp"
#include "gravity/schema/GravitySample.hpp"
#include "interval/schema/IntervalPosition.hpp"
#include "interval/schema/LocalCoordinate.hpp"
#include "matter/schema/ComponentMass.hpp"
#include "physical-transfer/schema/TransferSettlement.hpp"
#include "world-vector/schema/Vector3Double.hpp"
#include <cstddef>
#include <expected>
#include <memory>
#include <optional>
#include <stop_token>
#include <string>
#include <vector>

namespace derivean::world {
struct MaterialFields;
struct MatterSnapshot;
} // namespace derivean::world

namespace derivean::simulation::gravity {
struct GravityField;
struct GravityMechanics;
} // namespace derivean::simulation::gravity

namespace derivean::simulation::hydrostatic {
struct RadialIteration;
} // namespace derivean::simulation::hydrostatic

namespace derivean::simulation::motion {
struct MotionLimits;
struct MotionStage;
struct MotionTrial;
} // namespace derivean::simulation::motion

namespace derivean::simulation::thermodynamics {
struct ComponentLaw;
struct ThermodynamicState;
} // namespace derivean::simulation::thermodynamics

namespace derivean::simulation::refinement {
struct RefinementParameters;
struct RefinementPlan;
struct RefinementFluxBatch;
struct RefinementSettlement;
} // namespace derivean::simulation::refinement

namespace derivean::simulation::graph {
// Include CalculationContext.hpp when binding the physical clock. Other graphs need no clock arithmetic.
struct CalculationContext;

template <Quantity quantity> consteval auto measure() {
    if constexpr (quantity == Quantity::components) {
        return Measurement<std::vector<world::ComponentMass>>{"kg", Shape::mixture};
    } else if constexpr (quantity == Quantity::componentMass) {
        return Measurement<world::ComponentMass>{"kg", Shape::component};
    } else if constexpr (quantity == Quantity::internalEnergy || quantity == Quantity::gravitationalEnergy) {
        return Measurement<double>{"J", Shape::scalar};
    } else if constexpr (quantity == Quantity::momentum) {
        return Measurement<world::Vector3Double>{"kg m/s", Shape::vector};
    } else if constexpr (quantity == Quantity::requestedMass) {
        return Measurement<double>{"kg", Shape::scalar};
    } else if constexpr (quantity == Quantity::localCoordinate) {
        return Measurement<interval::LocalCoordinate>{"1", Shape::coordinate};
    } else if constexpr (quantity == Quantity::intervalPosition) {
        return Measurement<interval::IntervalPosition>{"1", Shape::position};
    } else if constexpr (quantity == Quantity::change) {
        return Measurement<ChangeLocation>{"1", Shape::location};
    } else if constexpr (quantity == Quantity::changes) {
        return Measurement<std::vector<ChangeLocation>>{"1", Shape::locations};
    } else if constexpr (quantity == Quantity::context) {
        return Measurement<CalculationContext>{"s", Shape::context};
    } else if constexpr (quantity == Quantity::decision) {
        return Measurement<CalculationDecision>{"1", Shape::decision};
    } else if constexpr (quantity == Quantity::transferStocks) {
        return Measurement<std::vector<transfer::TransferStock>>{"kg, J, kg m/s", Shape::stocks};
    } else if constexpr (quantity == Quantity::occupiedVolumes) {
        return Measurement<std::vector<double>>{"m^3", Shape::occupiedVolumes};
    } else if constexpr (quantity == Quantity::componentLaws) {
        return Measurement<std::vector<thermodynamics::ComponentLaw>>{"1", Shape::componentLaws};
    } else if constexpr (quantity == Quantity::thermodynamicStates) {
        using States = std::vector<thermodynamics::ThermodynamicState>;
        return Measurement<std::shared_ptr<const States>>{"Pa, K, kg/m^3, m^3, J, J/(kg K), kg",
                                                          Shape::thermodynamicStates};
    } else if constexpr (quantity == Quantity::force) {
        return Measurement<world::Vector3Double>{"N", Shape::vector};
    } else if constexpr (quantity == Quantity::spatialPosition) {
        return Measurement<world::Vector3Double>{"m", Shape::vector};
    } else if constexpr (quantity == Quantity::materialFields) {
        return Measurement<std::shared_ptr<const world::MaterialFields>>{"m, kg, J, kg m/s", Shape::materialFields};
    } else if constexpr (quantity == Quantity::gravityField) {
        return Measurement<std::shared_ptr<const gravity::GravityField>>{"m, kg", Shape::gravityField};
    } else if constexpr (quantity == Quantity::gravitySample) {
        return Measurement<std::optional<gravity::GravitySample>>{"J/kg, m/s^2", Shape::gravitySample};
    } else if constexpr (quantity == Quantity::gravityMechanics) {
        return Measurement<std::shared_ptr<const gravity::GravityMechanics>>{"m, m/s^2, N, N m, J",
                                                                             Shape::gravityMechanics};
    } else if constexpr (quantity == Quantity::radialIteration) {
        return Measurement<std::shared_ptr<const hydrostatic::RadialIteration>>{"kg, m, m^3, Pa, K, J",
                                                                                Shape::radialIteration};
    } else if constexpr (quantity == Quantity::matterView) {
        return Measurement<std::shared_ptr<const world::MatterSnapshot>>{"m, kg, J, kg m/s", Shape::matterView};
    } else if constexpr (quantity == Quantity::refinementParameters) {
        return Measurement<std::shared_ptr<const refinement::RefinementParameters>>{"1", Shape::refinementParameters};
    } else if constexpr (quantity == Quantity::refinementPlan) {
        using Result = std::expected<std::shared_ptr<const refinement::RefinementPlan>, std::string>;
        return Measurement<Result>{"1", Shape::refinementPlan};
    } else if constexpr (quantity == Quantity::refinementFluxBatch) {
        using Result = std::expected<std::shared_ptr<const refinement::RefinementFluxBatch>, std::string>;
        return Measurement<Result>{"kg/(m^2 s), J/(m^2 s), kg m/(m^2 s^2)", Shape::refinementFluxBatch};
    } else if constexpr (quantity == Quantity::refinementSettlement) {
        using Result = std::expected<std::shared_ptr<const refinement::RefinementSettlement>, std::string>;
        return Measurement<Result>{"kg, J, kg m/s", Shape::refinementSettlement};
    } else if constexpr (quantity == Quantity::layerAssignment) {
        return Measurement<std::shared_ptr<const std::vector<std::size_t>>>{"1", Shape::layerAssignment};
    } else if constexpr (quantity == Quantity::cancellation) {
        return Measurement<std::stop_token>{"1", Shape::cancellation};
    } else if constexpr (quantity == Quantity::motionLimits) {
        return Measurement<motion::MotionLimits>{"s, 1", Shape::motionLimits};
    } else if constexpr (quantity == Quantity::motionStage) {
        return Measurement<std::shared_ptr<const motion::MotionStage>>{"m, kg, J, kg m/s, Pa, K, N, m/s^2",
                                                                       Shape::motionStage};
    } else if constexpr (quantity == Quantity::motionTrial) {
        return Measurement<std::shared_ptr<const motion::MotionTrial>>{"s, m, kg, J, kg m/s, Pa, K, N, m/s^2",
                                                                       Shape::motionTrial};
    } else if constexpr (quantity == Quantity::settlement) {
        return Measurement<transfer::TransferSettlement>{"kg, J, kg m/s", Shape::settlement};
    }
}
} // namespace derivean::simulation::graph
